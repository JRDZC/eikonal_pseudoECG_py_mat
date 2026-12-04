# Modelo directo en Python (malla VTK)

Archivos (todos en la misma carpeta):

| Archivo | Que hace |
|---|---|
| `forward_jimena_vtk.py` | Script principal: equivale a `ForwardJimena.m` leyendo una malla tetraedrica VTK. |
| `mesh_tools.py` | Funciones que usa el script (superficie, aristas, fibras, Dijkstra, pECG). |
| `createLineMesh.py` | Tu script, mas rapido y con los mismos argumentos. |
| `fibers_to_lines.py` | Tu script con argumentos, los 3 vectores en una pasada y `triORTHO`. |
| `computeVolumeCenters.py` | Tu script con volumen en valor absoluto. |
| `raices_ejemplo.txt` | Ejemplo del archivo de raices (las 7 de ForwardJimena.m, en cm). |

## Instalar

    pip install numpy scipy pyvista meshio matplotlib

## Correr

    python forward_jimena_vtk.py --tet_mesh corazon.vtk --roots raices.txt --units cm

La malla debe tener en `point_data`:

- `PART`: etiqueta de region (endocardio = 2 y 3). Otro nombre: `--part_field`.
- `rbm_60_minus60_60_minus60_fiber`, `..._sheet_S`, `..._sheet_N`: los 3 vectores.
- `AT` (opcional): tiempos de referencia para comparar. Otro nombre: `--at_field`.

`python forward_jimena_vtk.py --help` muestra todas las opciones (velocidades, unidades,
electrodos desde un .txt, `--orthonormalize`, `--fiber_mode`, carpeta de salida, etc.).

## Salidas (en la carpeta de la malla o en `--out_dir`)

- `<malla>_pECG.mat`: `pECG` (instantes x 12), `T`, `pECGLabels`, raices y electrodos.
- `<malla>_forward.vtk`: la malla original con el campo `D` (tiempo de activacion, ms).
- `<malla>_lines.vtk`: malla de lineas W con `LENGTH0`, `PART`, `onENDO`, `T`,
  los 3 vectores y `ORTHO` (9 componentes; `ORTHO.reshape(-1,3,3)[:, :, k]` es el vector k).
- `<malla>_pECG.png`, `<malla>_AT_maps.png`, `<malla>_AT_hist.png`.

## Notas

- Unidades: las coordenadas (malla, raices y electrodos en archivo) se leen en `--units`
  y se pasan a cm; las velocidades van siempre en cm/ms, como en MATLAB.
- `triORTHO` usa la convencion de MATLAB: columnas = fibra, sheet, normal. Con esa
  convencion el grafo reproduce el bidominio de HeartDTI003_coarse con 1.8 % de error RMS.
- `--fiber_mode nearest` (por defecto) es tu metodo de `fibers_to_lines.py`. El centro de
  una arista casi siempre esta a la misma distancia de sus dos extremos, asi que el punto
  elegido lo decide el redondeo. `--fiber_mode mean` promedia los dos extremos y no
  depende de eso.
