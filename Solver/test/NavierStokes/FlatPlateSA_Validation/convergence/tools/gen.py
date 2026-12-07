# usage: gen.py out.control kind[:MeshName] key=value ...   (value 'DEL' removes a key)
#   kind = modeled (WallModel BC + wall function) | resolved (NoSlipWall)
#   the mesh file is MESH/FlatPlate<MeshName>.mesh (MeshName defaults to Modeled/Resolved)
import sys
out, spec = sys.argv[1], sys.argv[2]
mesh, _, meshname = spec.partition(':')
meshname = meshname or mesh.capitalize()
kv = {}
order = []
def put(k, v):
    if k not in kv: order.append(k)
    kv[k] = v
base = [
 ('Flow equations', '"NSSA"'),
 ('mesh file name', f'"MESH/FlatPlate{meshname}.mesh"'),
 ('polynomial order i', '4'), ('polynomial order j', '4'), ('polynomial order k', '1'),
 ('Number of time steps', '100000'), ('Output Interval', '10'),
 ('autosave mode', '"iteration"'), ('autosave interval', '100000'),
 ('Convergence tolerance', '1.d-10'),
 ('cfl', '0.9d0'), ('dcfl', '0.9d0'),
 ('mach number', '0.2d0'), ('Reynolds number', '5000000.0d0'), ('reference temperature (k)', '300.0d0'),
 ('discretization nodes', 'Gauss-Lobatto'),
 ('solution file name', '"RESULTS/run.hsol"'), ('save gradients with solution', '.true.'),
 ('restart', '.false.'), ('restart file name', '"RESULTS/start.hsol"'),
 ('Inviscid Discretization', 'standard'), ('riemann solver', '"lax-friedrichs"'),
 ('viscous discretization', '"BR1"'), ('simulation type', 'steady-state'),
 ('partitioning', 'SFC'),
]
if mesh == 'modeled':
    base += [('wall function', 'standard'), ('wall function boundaries', '"[NoSlipAdiabaticWall]"'),
             ('wall function use average', '.false.')]
for k, v in base: put(k, v)
for a in sys.argv[3:]:
    k, v = a.split('=', 1)
    put(k.strip(), v.strip())
wall = 'WallModel' if mesh == 'modeled' else 'NoSlipWall'
with open(out, 'w') as f:
    for k in order:
        if kv[k] != 'DEL' and k != 'inflow theta': f.write(f'{k} = {kv[k]}\n')
    f.write('\n#define jacobian\n   type = 2\n   print info = .FALSE.\n   preallocate = .TRUE.\n#end\n\n')
    for b, t in [('Front','FreeSlipWall'),('Back','FreeSlipWall'),('ReflectiveWall','FreeSlipWall'),
                 ('INLET','Inflow'),('OUTLET','Outflow'),('NoSlipAdiabaticWall',wall),('Top','Inflow')]:
        extra = ''
        if t == 'Inflow' and kv.get('inflow theta', 'DEL') != 'DEL':   # SA free-stream value / (3 nu_inf)
            extra = f"  Turbulence parameter theta = {kv['inflow theta']}\n"
        f.write(f'#define boundary {b}\n  type = {t}\n{extra}#end\n\n')
    f.write('#define surface monitor 1\nname = Drag\nmarker = NoSlipAdiabaticWall\nvariable = drag\n'
            'reference surface = 0.02d0\ndirection = [ 1.d0, 0.d0, 0.d0 ]\n#end\n')
