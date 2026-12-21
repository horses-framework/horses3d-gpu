# Lector ParaView para soluciones HORSES3D (`.hsol`)

`HorsesReader.py` es un plugin de Python para ParaView (≥ 5.10) que lee los ficheros de
solución `.hsol` de HORSES3D. Solo necesita `numpy`, que ya viene con ParaView.

## Uso en ParaView

1. `Tools ▸ Manage Plugins ▸ Load New…` y elige `HorsesReader.py`
   (marca *Auto Load* para que se cargue siempre).
2. `File ▸ Open` y selecciona uno o varios `.hsol`; elige **HORSES3D Solution Reader (.hsol)**.
   Varios ficheros se tratan como serie temporal (el tiempo sale de la cabecera de cada uno).
3. Un `.hsol` guarda solo la solución en los nodos de cada elemento; la geometría está en el
   `.hmesh` que escribe el solver en `./MESH/`. Si **Mesh File** se deja vacío, el lector lo
   busca en `<dir>/`, `<dir>/MESH/` y `<dir>/../MESH/` y usa el que tenga el mismo número de
   elementos. Si no lo encuentra, indícalo a mano.

Salida: `vtkUnstructuredGrid` con un hexaedro por cada celda entre nodos de interpolación
(quads si la solución es 2D), datos en los nodos y estos arrays:

| Array | Contenido |
|---|---|
| `rho, rhou, rhov, rhow, rhoe` | variables conservativas (Navier‑Stokes compresible; si no, `Q1…Qn`) |
| `velocity, pressure, temperature, Mach` | derivadas (opción *Compute Derived Variables*) |
| `grad_x, grad_y, grad_z` | gradientes, si el `.hsol` los incluye |
| `sensor`, `mu_total`, `mu_sgs` | si el fichero los incluye |
| `ElementID`, `PolynomialOrder` (celdas) | id del elemento y orden (Nx,Ny,Nz) |

*Dimensional Output* reescala con los valores de referencia de la cabecera (mismo criterio que
`horses2plt`). Si la solución tiene un orden polinomial distinto al de la malla (p‑adaptación),
las coordenadas se interpolan a los nodos de la solución.

Notas: con nodos Gauss los elementos no comparten nodos, así que hay huecos entre elementos
(igual que en la salida de `horses2plt`); para soluciones continuas conviene usar el filtro
*Clean to Grid*/*Merge Blocks* si se necesitan nodos fusionados. Los ficheros de zonas/superficies
(tipos 5–7) no están soportados.

## Sin ParaView (conversión a VTK)

```bash
python HorsesReader.py RESULTS/*.hsol -m MESH/caso.hmesh -o vtk_out   # requiere numpy y vtk
```
Genera un `.vtu` por solución y `horses.pvd` (serie temporal) que ParaView abre directamente.

## Tests

```bash
python -m pytest utils/paraview     # o: python utils/paraview/test_HorsesReader.py
```
