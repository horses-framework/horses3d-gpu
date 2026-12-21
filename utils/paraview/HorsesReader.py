"""
ParaView reader for HORSES3D solution files (*.hsol).

Usage inside ParaView
---------------------
    Tools > Manage Plugins > Load New... > HorsesReader.py   (tick "Auto Load" if wanted)
    File > Open > *.hsol  -> choose "HORSES3D Solution Reader (.hsol)"

An .hsol file only stores the solution at the interpolation nodes of every element;
the geometry lives in the mesh file (*.hmesh, written by the solver in ./MESH/).
If the "Mesh File" property is left empty the reader looks for it next to the solution
(<dir>/*.hmesh, <dir>/MESH/*.hmesh, <dir>/../MESH/*.hmesh), keeping the one that has the
same number of elements as the solution.

Several .hsol files opened together are treated as a time series (time = the value stored
in each file header).

Standalone use (no ParaView needed, only numpy + vtk)
-----------------------------------------------------
    python HorsesReader.py sol1.hsol sol2.hsol [-m mesh.hmesh] [-o outdir] [--dimensional]
writes one .vtu per solution plus a .pvd collection that ParaView opens as a time series.

File format (see Solver/src/libs/io/SolutionFile.f90)
-----------------------------------------------------
    header (204 bytes, stream access): name(128 chars) | type(i4) | nodeType(i4) | nElem(i4)
                                       | iter(i4) | time(RP) | 6 refs(RP) | 88(i4)
    per element (in global element order): rank(i4)=4 | nvars,Nx+1,Ny+1,Nz+1 (4*i4) | data(RP)
    followed, depending on the type, by gradients (3 arrays), the sensor (1 real) and LES
    viscosities (2 arrays); finally the end-of-file flag 99 (i4).
"""
import os
import struct
import sys

import numpy as np

# --------------------------------------------------------------------------------------
#  ParaView decorators (replaced by no-ops when running outside ParaView)
# --------------------------------------------------------------------------------------
try:
    from paraview.util.vtkAlgorithm import (VTKPythonAlgorithmBase, smdomain, smhint,
                                            smproperty, smproxy)
    from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
    from vtkmodules.vtkCommonCore import vtkDataArraySelection  # noqa: F401
    IN_PARAVIEW = True
except ImportError:  # plain VTK / no VTK at all
    IN_PARAVIEW = False
    try:
        from vtkmodules.util.vtkAlgorithm import VTKPythonAlgorithmBase
        from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
    except ImportError:  # core functions stay usable without VTK
        VTKPythonAlgorithmBase = object
        vtkUnstructuredGrid = None

    class _NoOp:
        def __getattr__(self, _name):
            return lambda *a, **k: (lambda f: f)

    smproxy = smproperty = smdomain = smhint = _NoOp()

# --------------------------------------------------------------------------------------
#  Constants (mirror SolutionFile.f90)
# --------------------------------------------------------------------------------------
HEADER_BYTES = 204            # header size for 8-byte reals (176 for 4-byte reals)
BEGINNING_DATA = 88
END_OF_FILE = 99
(MESH_FILE, SOLUTION_FILE, SOLUTION_AND_GRADIENTS_FILE, STATS_FILE, ZONE_MESH_FILE,
 ZONE_SOLUTION_FILE, ZONE_SOLUTION_AND_DOT_FILE, SOLUTION_AND_SENSOR_FILE,
 SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE) = range(1, 10)
GAUSS, GAUSS_LOBATTO = 1, 2

FILE_TYPE_NAMES = {1: "mesh", 2: "solution", 3: "solution+gradients", 4: "statistics",
                   5: "zone mesh", 6: "zone solution", 7: "zone solution+dot",
                   8: "solution+sensor", 9: "solution+gradients+sensor"}
NS_NAMES = ["rho", "rhou", "rhov", "rhow", "rhoe"]
VTK_VERTEX, VTK_LINE, VTK_QUAD, VTK_HEXAHEDRON = 1, 3, 9, 12


class HorsesFileError(RuntimeError):
    pass


# --------------------------------------------------------------------------------------
#  Low level reading
# --------------------------------------------------------------------------------------
def read_header(path):
    """Return the header of a HORSES file as a dict (cheap: reads only the first bytes)."""
    with open(path, "rb") as f:
        raw = f.read(HEADER_BYTES)
    if len(raw) < 176:
        raise HorsesFileError("%s: file too short to be a HORSES file" % path)
    # The header layout depends on the real precision RP of the build (8 or 4 bytes):
    # the 88 terminator sits right after the 6 reference values.
    for end in ("<", ">"):
        for rp_bytes in (8, 4):
            pos_term = 128 + 16 + rp_bytes + 6 * rp_bytes
            if len(raw) >= pos_term + 4 and struct.unpack_from(end + "i", raw, pos_term)[0] == BEGINNING_DATA:
                ftype, ntype, nel, it = struct.unpack_from(end + "4i", raw, 128)
                if 1 <= ftype <= 9 and nel > 0:
                    code = "f" if rp_bytes == 4 else "d"
                    time = struct.unpack_from(end + code, raw, 144)[0]
                    refs = struct.unpack_from(end + "6" + code, raw, 144 + rp_bytes)
                    name = raw[:128].split(b"\x00")[0].decode("ascii", "replace").strip()
                    return dict(path=path, endian=end, real=np.dtype(end + code), type=ftype,
                                nodeType=ntype, nElem=nel, iter=it, time=time,
                                refs=np.array(refs), name=name, dataStart=pos_term + 4)
    raise HorsesFileError("%s: not a HORSES3D file (header not recognised)" % path)


def _scan_elements(buf, hdr, les):
    """Walk the element records; returns [(dims(4), data_offset)] and the end position."""
    end, ft, rp = hdr["endian"], hdr["type"], hdr["real"]
    isz = rp.itemsize
    int_t = np.dtype(end + "i4")
    grad = ft in (SOLUTION_AND_GRADIENTS_FILE, SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE)
    sens = ft in (SOLUTION_AND_SENSOR_FILE, SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE)
    pos, recs = hdr["dataStart"], []
    for _ in range(hdr["nElem"]):
        if pos + 20 > len(buf):
            raise HorsesFileError("unexpected end of file")
        if int(np.frombuffer(buf, int_t, 1, pos)[0]) != 4:
            raise HorsesFileError("array rank is not 4")
        dims = np.frombuffer(buf, int_t, 4, pos + 4).astype(np.int64)
        if (dims <= 0).any() or int(dims.prod()) * isz > len(buf):
            raise HorsesFileError("corrupt element dimensions %s" % (dims,))
        nv, npts = int(dims[0]), int(dims[1] * dims[2] * dims[3])
        recs.append((dims, pos + 20))
        pos += 20 + isz * (nv * npts * (4 if grad else 1) + (1 if sens else 0)
                           + (2 * npts if les else 0))
    return recs, pos


def _layout(hdr, buf):
    """Decide whether the optional LES viscosity block is present (by total file size)."""
    for les in (False, True):
        try:
            recs, pos = _scan_elements(buf, hdr, les)
        except HorsesFileError:
            continue
        if pos == len(buf) or (pos + 4 == len(buf)):
            return les, recs
    raise HorsesFileError("%s: file size does not match its header (unsupported variant?)"
                          % hdr["path"])


def read_file(path):
    """
    Read a whole HORSES file.

    Returns (hdr, elems) where elems is a list, one per element, of dicts:
        N      : (Nx, Ny, Nz)   polynomial orders
        Q      : (npts, nvars)  data, point index = i + nx*(j + ny*k)
        grad   : (3, npts, nvars) or None
        sensor : float or None
        mu     : (2, npts) or None   (LES total / sgs viscosity)
    """
    hdr = read_header(path)
    if hdr["type"] in (ZONE_MESH_FILE, ZONE_SOLUTION_FILE, ZONE_SOLUTION_AND_DOT_FILE):
        raise HorsesFileError("%s: %s files (surface zones) are not supported"
                              % (path, FILE_TYPE_NAMES[hdr["type"]]))
    with open(path, "rb") as f:
        buf = f.read()
    les, recs = _layout(hdr, buf)
    rp = hdr["real"]
    ft = hdr["type"]
    has_grad = ft in (SOLUTION_AND_GRADIENTS_FILE, SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE)
    has_sens = ft in (SOLUTION_AND_SENSOR_FILE, SOLUTION_AND_GRADIENTS_AND_SENSOR_FILE)
    hdr["hasGradients"], hdr["hasSensor"], hdr["hasLES"] = has_grad, has_sens, les
    isz = rp.itemsize
    elems = []
    for dims, off in recs:
        nv, nx, ny, nz = (int(d) for d in dims)
        npts = nx * ny * nz
        e = dict(N=(nx - 1, ny - 1, nz - 1), grad=None, sensor=None, mu=None)
        e["Q"] = np.frombuffer(buf, rp, nv * npts, off).reshape(npts, nv)
        off += isz * nv * npts
        if has_grad:
            e["grad"] = np.frombuffer(buf, rp, 3 * nv * npts, off).reshape(3, npts, nv)
            off += isz * 3 * nv * npts
        if has_sens:
            e["sensor"] = float(np.frombuffer(buf, rp, 1, off)[0])
            off += isz
        if les:
            e["mu"] = np.frombuffer(buf, rp, 2 * npts, off).reshape(2, npts)
        elems.append(e)
    return hdr, elems


# --------------------------------------------------------------------------------------
#  Geometry
# --------------------------------------------------------------------------------------
def _nodes(n, node_type):
    """Reference nodes in [-1,1] for polynomial order n."""
    if n == 0:
        return np.zeros(1)
    if node_type == GAUSS:
        return np.polynomial.legendre.leggauss(n + 1)[0]
    # Gauss-Lobatto: +-1 and the roots of P_n'
    c = np.zeros(n + 1)
    c[n] = 1.0
    inner = np.polynomial.legendre.Legendre(c).deriv().roots()
    return np.concatenate(([-1.0], np.sort(np.real(inner)), [1.0]))


_interp_cache = {}


def _interp_matrix(n_from, nt_from, n_to, nt_to):
    key = (n_from, nt_from, n_to, nt_to)
    if key not in _interp_cache:
        xf, xt = _nodes(n_from, nt_from), _nodes(n_to, nt_to)
        L = np.ones((len(xt), len(xf)))
        for j in range(len(xf)):
            for m in range(len(xf)):
                if m != j:
                    L[:, j] *= (xt - xf[m]) / (xf[j] - xf[m])
        _interp_cache[key] = L
    return _interp_cache[key]


def _remap_coords(X, n_mesh, nt_mesh, n_sol, nt_sol):
    """Interpolate element coordinates X (npts,3) from the mesh nodes to the solution nodes."""
    if tuple(n_mesh) == tuple(n_sol) and nt_mesh == nt_sol:
        return X
    A = X.reshape(n_mesh[2] + 1, n_mesh[1] + 1, n_mesh[0] + 1, 3)
    if any(m == 0 and s != 0 for m, s in zip(n_mesh, n_sol)):
        raise HorsesFileError("cannot interpolate a collapsed mesh direction to N>0")
    Lx = _interp_matrix(n_mesh[0], nt_mesh, n_sol[0], nt_sol)
    Ly = _interp_matrix(n_mesh[1], nt_mesh, n_sol[1], nt_sol)
    Lz = _interp_matrix(n_mesh[2], nt_mesh, n_sol[2], nt_sol)
    A = np.einsum("ai,kjic->kjac", Lx, A)      # A[k, j, i, comp]
    A = np.einsum("bj,kjac->kbac", Ly, A)
    A = np.einsum("ck,kbad->cbad", Lz, A)
    return A.reshape(-1, 3)


_template_cache = {}


def _cell_template(n):
    """Connectivity of the sub-cells of an element with n=(nx,ny,nz) points, local numbering."""
    if n not in _template_cache:
        nx, ny, nz = n
        idx = np.arange(nx * ny * nz).reshape(nz, ny, nx)      # [k,j,i]
        sig = [d for d in range(3) if n[d] > 1]
        if len(sig) == 3:
            a = idx
            c = [a[:-1, :-1, :-1], a[:-1, :-1, 1:], a[:-1, 1:, 1:], a[:-1, 1:, :-1],
                 a[1:, :-1, :-1], a[1:, :-1, 1:], a[1:, 1:, 1:], a[1:, 1:, :-1]]
            t = VTK_HEXAHEDRON
        elif len(sig) == 2:
            a = idx.reshape([n[d] for d in sorted(sig, reverse=True)])  # slow -> fast
            c = [a[:-1, :-1], a[:-1, 1:], a[1:, 1:], a[1:, :-1]]
            t = VTK_QUAD
        elif len(sig) == 1:
            a = idx.reshape(-1)
            c = [a[:-1], a[1:]]
            t = VTK_LINE
        else:
            c = [idx.reshape(-1)]
            t = VTK_VERTEX
        conn = np.stack([x.reshape(-1) for x in c], axis=1)
        _template_cache[n] = (conn, t)
    return _template_cache[n]


def build_geometry(mesh_path, sol_hdr, sol_elems):
    """
    Build points / cells for the solution grid using the coordinates of the mesh file.
    Returns dict(points (Np,3), conn (Nc,k) grouped by cell type, ...) as flat arrays.
    """
    mh, melems = read_file(mesh_path)
    if mh["type"] != MESH_FILE:
        raise HorsesFileError("%s is not a HORSES mesh file (type %s)"
                              % (mesh_path, FILE_TYPE_NAMES.get(mh["type"], mh["type"])))
    if mh["nElem"] != sol_hdr["nElem"]:
        raise HorsesFileError("mesh has %d elements but the solution has %d"
                              % (mh["nElem"], sol_hdr["nElem"]))
    pts, conns, types, offs_pts = [], [], [], []
    ncells, npoints = [], []
    base = 0
    for me, se in zip(melems, sol_elems):
        X = _remap_coords(np.asarray(me["Q"], dtype=np.float64), me["N"], mh["nodeType"],
                          se["N"], sol_hdr["nodeType"])
        n = tuple(k + 1 for k in se["N"])
        conn, t = _cell_template(n)
        pts.append(X)
        conns.append(conn + base)
        types.append(np.full(len(conn), t, dtype=np.uint8))
        ncells.append(len(conn))
        npoints.append(len(X))
        base += len(X)
    return dict(points=np.concatenate(pts), conns=conns, types=np.concatenate(types),
                ncells=np.array(ncells), npoints=np.array(npoints))


def find_mesh(sol_path, nElem):
    """Look for a *.hmesh next to the solution with the right number of elements."""
    d = os.path.dirname(os.path.abspath(sol_path))
    seen, cands = set(), []
    for folder in (d, os.path.join(d, "MESH"), os.path.join(os.path.dirname(d), "MESH"),
                   os.path.join(os.path.dirname(d), "..", "MESH")):
        if os.path.isdir(folder):
            for fn in sorted(os.listdir(folder)):
                p = os.path.normpath(os.path.join(folder, fn))
                if fn.endswith(".hmesh") and p not in seen:
                    seen.add(p)
                    cands.append(p)
    for p in cands:
        try:
            h = read_header(p)
        except (HorsesFileError, OSError):
            continue
        if h["type"] == MESH_FILE and h["nElem"] == nElem:
            return p
    return None


# --------------------------------------------------------------------------------------
#  Variables
# --------------------------------------------------------------------------------------
def solution_arrays(hdr, elems, dimensional=False, derived=True):
    """Return dict name -> ndarray (Npoints, ncomp) for all points of the grid."""
    out = {}
    Q = np.concatenate([e["Q"] for e in elems]).astype(np.float64, copy=False)
    nv = Q.shape[1]
    gamma, Rgas, Vref, rhoref, Tref, Mach = hdr["refs"]
    ns = gamma > 0 and nv in (5, 6) and hdr["type"] != STATS_FILE
    if hdr["type"] == STATS_FILE:
        names = ["stat%d" % (i + 1) for i in range(nv)]
    elif ns:
        names = NS_NAMES + ["Q%d" % (i + 1) for i in range(5, nv)]
    else:
        names = ["Q%d" % (i + 1) for i in range(nv)]
    scale = np.ones(nv)
    if dimensional and ns:
        scale[0], scale[1:4], scale[4] = rhoref, rhoref * Vref, rhoref * Vref ** 2
    for i, nm in enumerate(names):
        out[nm] = Q[:, i] * scale[i]
    if ns and derived:
        with np.errstate(divide="ignore", invalid="ignore"):
            rho, rhou, rhov, rhow, rhoe = (Q[:, i] for i in range(5))
            vel = np.stack([rhou, rhov, rhow], axis=1) / rho[:, None]
            kin = 0.5 * (rhou ** 2 + rhov ** 2 + rhow ** 2) / rho
            p = (gamma - 1.0) * (rhoe - kin)
            T = (gamma - 1.0) * gamma * Mach ** 2 / rho * (rhoe - kin)
            M = np.sqrt((vel ** 2).sum(1) / (gamma * (gamma - 1.0) * (rhoe / rho - 0.5 * (vel ** 2).sum(1))))
        if dimensional:
            vel, p, T = vel * Vref, p * rhoref * Vref ** 2, T * Tref
        out.update(velocity=vel, pressure=p, temperature=T, Mach=M)
    if hdr["hasGradients"]:
        G = np.concatenate([e["grad"] for e in elems], axis=1).astype(np.float64, copy=False)
        for d, ax in enumerate("xyz"):
            out["grad_" + ax] = G[d]
    if hdr["hasSensor"]:
        out["sensor"] = np.concatenate([np.full(len(e["Q"]), e["sensor"]) for e in elems])
    if hdr["hasLES"]:
        mu = np.concatenate([e["mu"] for e in elems], axis=1)
        out["mu_total"], out["mu_sgs"] = mu[0], mu[1]
    return out


# --------------------------------------------------------------------------------------
#  VTK object assembly
# --------------------------------------------------------------------------------------
def fill_unstructured_grid(ug, geom, arrays, elems, hdr):
    from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkCommonDataModel import vtkCellArray

    ug.Initialize()
    pts = vtkPoints()
    pts.SetData(numpy_to_vtk(np.ascontiguousarray(geom["points"]), deep=True))
    ug.SetPoints(pts)

    conn = np.concatenate([c.reshape(-1) for c in geom["conns"]]).astype(np.int64)
    sizes = np.concatenate([np.full(len(c), c.shape[1], dtype=np.int64) for c in geom["conns"]])
    offsets = np.concatenate(([0], np.cumsum(sizes))).astype(np.int64)
    ca = vtkCellArray()
    ca.SetData(numpy_to_vtkIdTypeArray(offsets, deep=True), numpy_to_vtkIdTypeArray(conn, deep=True))
    ug.SetCells(numpy_to_vtk(geom["types"], deep=True, array_type=3), ca)  # 3 = VTK_UNSIGNED_CHAR

    pd = ug.GetPointData()
    for name, a in arrays.items():
        va = numpy_to_vtk(np.ascontiguousarray(a, dtype=np.float64), deep=True)
        va.SetName(name)
        pd.AddArray(va)
        if name == "velocity":
            pd.SetActiveVectors(name)
        elif name in ("rho", "Q1") and pd.GetScalars() is None:
            pd.SetActiveScalars(name)

    cd = ug.GetCellData()
    eid = numpy_to_vtk(np.repeat(np.arange(len(elems), dtype=np.int32), geom["ncells"]), deep=True)
    eid.SetName("ElementID")
    cd.AddArray(eid)
    order = np.repeat(np.array([e["N"] for e in elems], dtype=np.int32), geom["ncells"], axis=0)
    po = numpy_to_vtk(np.ascontiguousarray(order), deep=True)
    po.SetName("PolynomialOrder")
    cd.AddArray(po)
    return ug


class _Dataset:
    """Cached geometry for a (mesh file, solution layout) pair."""
    key = None
    geom = None


def load_grid(ug, sol_path, mesh_path=None, dimensional=False, derived=True, cache=None):
    """Read sol_path (+ mesh) into the vtkUnstructuredGrid ug. Returns the header."""
    hdr, elems = read_file(sol_path)
    if hdr["type"] == MESH_FILE:
        raise HorsesFileError("%s is a mesh file, not a solution file" % sol_path)
    mesh_path = mesh_path or find_mesh(sol_path, hdr["nElem"])
    if not mesh_path:
        raise HorsesFileError("could not find a .hmesh with %d elements near %s; "
                              "set the 'Mesh File' property" % (hdr["nElem"], sol_path))
    key = (os.path.abspath(mesh_path), os.path.getmtime(mesh_path), hdr["nodeType"],
           tuple(e["N"] for e in elems))
    if cache is not None and cache.key == key:
        geom = cache.geom
    else:
        geom = build_geometry(mesh_path, hdr, elems)
        if cache is not None:
            cache.key, cache.geom = key, geom
    arrays = solution_arrays(hdr, elems, dimensional, derived)
    fill_unstructured_grid(ug, geom, arrays, elems, hdr)
    hdr["meshPath"] = mesh_path
    return hdr


# --------------------------------------------------------------------------------------
#  ParaView / VTK algorithm
# --------------------------------------------------------------------------------------
@smproxy.reader(name="HorsesReader", label="HORSES3D Solution Reader (.hsol)",
                extensions="hsol", file_description="HORSES3D solution files")
class HorsesReader(VTKPythonAlgorithmBase):
    def __init__(self):
        VTKPythonAlgorithmBase.__init__(self, nInputPorts=0, nOutputPorts=1,
                                        outputType="vtkUnstructuredGrid")
        self._files = []
        self._mesh = ""
        self._dimensional = False
        self._derived = True
        self._times = []          # sorted times, aligned with self._sorted
        self._sorted = []
        self._cache = _Dataset()

    # ---- properties -------------------------------------------------------------
    @smproperty.stringvector(name="FileNames", label="File Names", command="AddFileName",
                             clean_command="ClearFileNames", repeat_command="1",
                             number_of_elements="1", panel_visibility="never")
    @smdomain.filelist()
    @smhint.filechooser(extensions="hsol", file_description="HORSES3D solution files")
    def AddFileName(self, name):
        if name and name not in self._files:
            self._files.append(name)
            self._refresh_times()
            self.Modified()

    def ClearFileNames(self):
        self._files = []
        self._refresh_times()
        self.Modified()

    @smproperty.stringvector(name="MeshFileName", label="Mesh File (.hmesh)", default_values="")
    @smdomain.filelist()
    @smhint.filechooser(extensions="hmesh", file_description="HORSES3D mesh files")
    def SetMeshFileName(self, name):
        name = name or ""
        if name != self._mesh:
            self._mesh = name
            self.Modified()

    @smproperty.intvector(name="Dimensional", label="Dimensional Output", default_values=0)
    @smdomain.xml('<BooleanDomain name="bool"/>')
    def SetDimensional(self, v):
        self._dimensional = bool(v)
        self.Modified()

    @smproperty.intvector(name="DerivedVariables", label="Compute Derived Variables",
                          default_values=1)
    @smdomain.xml('<BooleanDomain name="bool"/>')
    def SetDerived(self, v):
        self._derived = bool(v)
        self.Modified()

    @smproperty.doublevector(name="TimestepValues", information_only="1",
                             si_class="vtkSITimeStepsProperty")
    def GetTimestepValues(self):
        return list(self._times)

    # ---- helpers ---------------------------------------------------------------
    def _refresh_times(self):
        entries = []
        for f in self._files:
            try:
                entries.append((read_header(f)["time"], f))
            except (HorsesFileError, OSError):
                pass
        entries.sort(key=lambda x: x[0])
        self._times = [t for t, _ in entries]
        self._sorted = [f for _, f in entries]

    # ---- pipeline --------------------------------------------------------------
    def RequestInformation(self, request, inInfo, outInfo):
        info = outInfo.GetInformationObject(0)
        ex = self.GetExecutive()
        info.Remove(ex.TIME_STEPS())
        info.Remove(ex.TIME_RANGE())
        if self._times:
            for t in self._times:
                info.Append(ex.TIME_STEPS(), t)
            info.Append(ex.TIME_RANGE(), self._times[0])
            info.Append(ex.TIME_RANGE(), self._times[-1])
        return 1

    def RequestData(self, request, inInfo, outInfo):
        if not self._sorted:
            raise HorsesFileError("no HORSES solution file selected")
        info = outInfo.GetInformationObject(0)
        ex = self.GetExecutive()
        idx = 0
        if info.Has(ex.UPDATE_TIME_STEP()) and len(self._times) > 1:
            t = info.Get(ex.UPDATE_TIME_STEP())
            idx = max(0, int(np.searchsorted(self._times, t + 1e-12 * max(1.0, abs(t)),
                                             side="right")) - 1)
        out = vtkUnstructuredGrid.GetData(outInfo)
        hdr = load_grid(out, self._sorted[idx], self._mesh or None, self._dimensional,
                        self._derived, self._cache)
        out.GetInformation().Set(out.DATA_TIME_STEP(), hdr["time"])
        return 1


# --------------------------------------------------------------------------------------
#  Command line: convert .hsol -> .vtu (+ .pvd)
# --------------------------------------------------------------------------------------
def convert(sol_files, mesh=None, outdir=".", dimensional=False, derived=True):
    from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridWriter
    os.makedirs(outdir, exist_ok=True)
    cache, entries = _Dataset(), []
    for f in sol_files:
        ug = vtkUnstructuredGrid()
        hdr = load_grid(ug, f, mesh, dimensional, derived, cache)
        out = os.path.join(outdir, os.path.splitext(os.path.basename(f))[0] + ".vtu")
        w = vtkXMLUnstructuredGridWriter()
        w.SetFileName(out)
        w.SetInputData(ug)
        w.SetDataModeToBinary()
        w.Write()
        entries.append((hdr["time"], os.path.basename(out)))
        print("%s -> %s  (t=%g, %d points, %d cells, mesh %s)"
              % (f, out, hdr["time"], ug.GetNumberOfPoints(), ug.GetNumberOfCells(),
                 hdr["meshPath"]))
    if len(entries) > 1:
        entries.sort()
        pvd = os.path.join(outdir, "horses.pvd")
        with open(pvd, "w") as fh:
            fh.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n'
                     '<Collection>\n')
            for t, fn in entries:
                fh.write('  <DataSet timestep="%.17g" part="0" file="%s"/>\n' % (t, fn))
            fh.write('</Collection>\n</VTKFile>\n')
        print("time series:", pvd)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Convert HORSES3D .hsol files to VTK (.vtu/.pvd)")
    ap.add_argument("solutions", nargs="+", help=".hsol files")
    ap.add_argument("-m", "--mesh", help=".hmesh file (default: search near the solution)")
    ap.add_argument("-o", "--outdir", default=".", help="output folder")
    ap.add_argument("--dimensional", action="store_true", help="scale to dimensional units")
    ap.add_argument("--no-derived", action="store_true", help="skip u,p,T,Mach")
    a = ap.parse_args(argv)
    try:
        convert(a.solutions, a.mesh, a.outdir, a.dimensional, not a.no_derived)
    except HorsesFileError as e:
        sys.exit("error: %s" % e)


if __name__ == "__main__":
    main()
