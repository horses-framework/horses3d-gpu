"""
Tests for HorsesReader.py. Run with:  python -m pytest utils/paraview   (or plain python).
Needs numpy and vtk. Writes synthetic .hsol/.hmesh files with the same binary layout as
Solver/src/libs/io/SolutionFile.f90 and also uses the sample files shipped in the repo.
"""
import os
import struct
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import HorsesReader as H  # noqa: E402

SAMPLES = os.path.join(os.path.dirname(__file__), "..", "..", "Solver", "test", "AddOns",
                       "horsesConverter", "Files")


def write_file(path, ftype, ntype, elems, it=0, time=0.0, refs=(0.,) * 6, rp="d",
               grads=False, sensor=False, les=False):
    """elems: list of arrays Q(npts_k, nv) with shape info as (N, Q) tuples."""
    code = rp
    with open(path, "wb") as f:
        f.write(os.path.basename(path).encode().ljust(128, b"\0"))
        f.write(struct.pack("<4i", ftype, ntype, len(elems), it))
        f.write(struct.pack("<" + code, time))
        f.write(struct.pack("<6" + code, *refs))
        f.write(struct.pack("<i", 88))
        dt = np.dtype("<" + code)
        for N, Q in elems:                      # Q: (nv, nz, ny, nx) -> Fortran Q(nv,i,j,k)
            nv = Q.shape[0]
            f.write(struct.pack("<5i", 4, nv, N[0] + 1, N[1] + 1, N[2] + 1))
            # memory order of Fortran Q(nv,i,j,k): nv fastest, then i, j, k
            f.write(np.ascontiguousarray(np.moveaxis(Q, 0, -1)).astype(dt).tobytes())
            npts = (N[0] + 1) * (N[1] + 1) * (N[2] + 1)
            if grads:
                for _ in range(3):
                    f.write(np.full(nv * npts, 7.0, dt).tobytes())
            if sensor:
                f.write(np.array([0.5], dt).tobytes())
            if les:
                f.write(np.full(npts, 1.0, dt).tobytes())
                f.write(np.full(npts, 2.0, dt).tobytes())
        f.write(struct.pack("<i", 99))


def mesh_elems(N, nodes_type, lo, hi):
    """One element, geometry x = lo + (xi+1)/2*(hi-lo), returns (N, X(3,nz,ny,nx))."""
    xs = [H._nodes(n, nodes_type) for n in N]
    xi = [(x + 1) / 2 * (h - l) + l for x, l, h in zip(xs, lo, hi)]
    Z, Y, X = np.meshgrid(xi[2], xi[1], xi[0], indexing="ij")
    return N, np.stack([X, Y, Z])


def test_samples_from_repo():
    from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
    ug = vtkUnstructuredGrid()
    hdr = H.load_grid(ug, os.path.join(SAMPLES, "Nodes_3.hsol"), os.path.join(SAMPLES, "Nodes_3.hmesh"))
    assert hdr["type"] == H.SOLUTION_AND_GRADIENTS_FILE and hdr["hasGradients"]
    assert ug.GetNumberOfCells() == 3 and ug.GetNumberOfPoints() == 24
    pd = ug.GetPointData()
    assert pd.GetArray("grad_x").GetNumberOfComponents() == 5
    mach = np.array([pd.GetArray("Mach").GetValue(i) for i in range(24)])
    assert np.allclose(mach, hdr["refs"][5], atol=1e-2)       # uniform flow at the reference Mach
    assert H.find_mesh(os.path.join(SAMPLES, "Nodes_3.hsol"), 3).endswith("Nodes_3.hmesh")


def test_gauss_lobatto_2d_and_interpolated_mesh():
    from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
    from vtkmodules.util.numpy_support import vtk_to_numpy
    with tempfile.TemporaryDirectory() as d:
        # mesh stored with N=1 (linear geometry), solution with N=(4,3,0) -> 2D, interpolated
        for nt in (H.GAUSS, H.GAUSS_LOBATTO):
            Nm, Xm = mesh_elems((1, 1, 0), nt, (0, 0, 0), (2, 3, 1))
            Ns, Xs = mesh_elems((4, 3, 0), nt, (0, 0, 0), (2, 3, 1))
            write_file(d + "/m.hmesh", H.MESH_FILE, nt, [(Nm, Xm)])
            Q = np.zeros((5, 1, 4, 5))
            Q[0] = 1.0
            Q[4] = 2.5 + Xs[0]                                    # rhoe varies with x
            write_file(d + "/s.hsol", H.SOLUTION_FILE, nt, [(Ns, Q)], time=1.5,
                       refs=(1.4, 287., 10., 1.2, 288., 0.2))
            ug = vtkUnstructuredGrid()
            H.load_grid(ug, d + "/s.hsol", d + "/m.hmesh")
            pts = vtk_to_numpy(ug.GetPoints().GetData())
            assert pts.shape == (20, 3)
            exp = np.stack([Xs[0].ravel(), Xs[1].ravel(), Xs[2].ravel()], axis=1)
            assert np.allclose(pts, exp), "geometry interpolation / point ordering is wrong"
            assert ug.GetNumberOfCells() == 4 * 3                 # quads
            assert ug.GetCellType(0) == H.VTK_QUAD
            rhoe = vtk_to_numpy(ug.GetPointData().GetArray("rhoe"))
            assert np.allclose(rhoe, 2.5 + exp[:, 0])
            po = vtk_to_numpy(ug.GetCellData().GetArray("PolynomialOrder"))
            assert (po == [4, 3, 0]).all()


def test_variants_precision_sensor_les():
    from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
    with tempfile.TemporaryDirectory() as d:
        N, X = mesh_elems((2, 2, 2), H.GAUSS, (0, 0, 0), (1, 1, 1))
        Q = np.ones((5, 3, 3, 3))
        cases = [dict(rp="d"), dict(rp="f"), dict(rp="d", sensor=True), dict(rp="d", les=True),
                 dict(rp="f", grads=True, sensor=True, les=True)]
        for kw in cases:
            ft = {(False, False): 2, (True, False): 3, (False, True): 8, (True, True): 9}[
                (kw.get("grads", False), kw.get("sensor", False))]
            refs = (1.4, 287., 1., 1., 288., 0.2)
            write_file(d + "/m.hmesh", H.MESH_FILE, H.GAUSS, [(N, X)], rp=kw["rp"])
            write_file(d + "/s.hsol", ft, H.GAUSS, [(N, Q)],
                       refs=refs, **kw)
            ug = vtkUnstructuredGrid()
            hdr = H.load_grid(ug, d + "/s.hsol", d + "/m.hmesh")
            pd = ug.GetPointData()
            assert hdr["real"].itemsize == (8 if kw["rp"] == "d" else 4)
            assert (pd.GetArray("sensor") is not None) == kw.get("sensor", False)
            assert (pd.GetArray("mu_sgs") is not None) == kw.get("les", False)
            assert (pd.GetArray("grad_y") is not None) == kw.get("grads", False)
            if kw.get("les"):
                assert pd.GetArray("mu_sgs").GetValue(0) == 2.0
            if kw.get("grads"):
                assert pd.GetArray("grad_z").GetValue(0) == 7.0
            assert ug.GetNumberOfCells() == 8 and ug.GetCellType(0) == H.VTK_HEXAHEDRON


def test_element_mismatch_and_bad_files():
    with tempfile.TemporaryDirectory() as d:
        N, X = mesh_elems((1, 1, 1), H.GAUSS, (0, 0, 0), (1, 1, 1))
        write_file(d + "/m.hmesh", H.MESH_FILE, H.GAUSS, [(N, X)])
        write_file(d + "/s.hsol", H.SOLUTION_FILE, H.GAUSS, [(N, np.ones((5, 2, 2, 2)))] * 2)
        from vtkmodules.vtkCommonDataModel import vtkUnstructuredGrid
        try:
            H.load_grid(vtkUnstructuredGrid(), d + "/s.hsol", d + "/m.hmesh")
        except H.HorsesFileError as e:
            assert "elements" in str(e)
        else:
            raise AssertionError("expected an element-count error")
        open(d + "/junk.hsol", "wb").write(b"x" * 400)
        try:
            H.read_file(d + "/junk.hsol")
        except H.HorsesFileError:
            pass
        else:
            raise AssertionError("expected a format error")


def test_time_series_through_algorithm():
    """Exercise the pipeline class (works with plain VTK, decorators are no-ops there)."""
    with tempfile.TemporaryDirectory() as d:
        N, X = mesh_elems((1, 1, 1), H.GAUSS, (0, 0, 0), (1, 1, 1))
        write_file(d + "/m.hmesh", H.MESH_FILE, H.GAUSS, [(N, X)])
        for i, t in enumerate((0.2, 0.1, 0.3)):                  # deliberately unsorted
            Q = np.full((5, 2, 2, 2), float(i))
            write_file("%s/s%d.hsol" % (d, i), H.SOLUTION_FILE, H.GAUSS, [(N, Q)], time=t,
                       refs=(1.4, 287., 1., 1., 288., 0.2))
        r = H.HorsesReader()
        for i in range(3):
            r.AddFileName("%s/s%d.hsol" % (d, i))
        r.SetMeshFileName(d + "/m.hmesh")
        r.UpdateInformation()
        assert r.GetTimestepValues() == [0.1, 0.2, 0.3]
        for t, expected in ((0.1, 1.0), (0.2, 0.0), (0.3, 2.0), (0.25, 0.0)):
            r.UpdateTimeStep(t)
            out = r.GetOutputDataObject(0)
            assert out.GetPointData().GetArray("rho").GetValue(0) == expected, t
        r.SetDimensional(1)
        r.UpdateTimeStep(0.3)
        assert r.GetOutputDataObject(0).GetPointData().GetArray("rho").GetValue(0) == 2.0 * 1.0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
