'''Create mesh to use as input for the Dijkstra graph method. Transform to line elements.

Version mejorada (mismos argumentos y mismo archivo de salida que la original):
  * Aristas unicas con una clave entera por arista (np.unique 1D) en vez de np.unique(axis=0):
    mismo resultado y mismo orden, varias veces mas rapido y con menos memoria.
  * Sin imports que no se usaban (vtk, seaborn, matplotlib, pyvista, math, itertools).
  * Avisa si la malla trae celdas que no son tetraedros.
  * --out opcional para elegir el nombre de salida.

Ojo: igual que la original, la salida se escribe en mm (con --unit_mesh cm las coordenadas se
multiplican por 10). Si despues usas fibers_to_lines.py, la malla tetraedrica debe estar en las
mismas unidades que esta salida.
'''

import argparse
import os
import time

import meshio
import numpy as np

LOCAL_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
TO_MM = {"cm": 10.0, "mm": 1.0, "um": 1e-3}
TO_CM = {"cm": 1.0, "mm": 0.1, "um": 1e-4}



def unique_edges(cells, n_points):
    """Aristas unicas (a < b), en el mismo orden que np.unique(np.sort(edges, 1), axis=0)."""
    m = cells.shape[0]
    keys = np.empty(6 * m, dtype=np.int64)
    for k, (i, j) in enumerate(LOCAL_EDGES):
        a, b = cells[:, i].astype(np.int64), cells[:, j].astype(np.int64)
        keys[k * m:(k + 1) * m] = np.minimum(a, b) * n_points + np.maximum(a, b)
    keys = np.unique(keys)
    return np.column_stack(np.divmod(keys, n_points))


def main():
    parser = argparse.ArgumentParser(description="Options")
    parser.add_argument('--data_path', type=str, required=True, help='path to data')
    parser.add_argument('--unit_mesh', type=str, required=True, choices=list(TO_CM), help='units of the input mesh')
    parser.add_argument('--out', type=str, default=None,
                        help='output file (default: <mesh>_lines_mm.vtk next to the input)')
    args = parser.parse_args()

    head, tail = os.path.split(args.data_path)
    meshName = os.path.splitext(tail)[0]

    mesh = meshio.read(args.data_path)
    coords = mesh.points * TO_CM[args.unit_mesh]

    if 'tetra' not in mesh.cells_dict:
        raise ValueError(f"No tetrahedra in {args.data_path}: {list(mesh.cells_dict)}")
    others = [c for c in mesh.cells_dict if c != 'tetra']
    if others:
        print(f"Warning: ignoring non-tetra cells {others}")
    cells = mesh.cells_dict['tetra']

    edges = unique_edges(cells, coords.shape[0])
    lengths = np.linalg.norm(coords[edges[:, 1]] - coords[edges[:, 0]], axis=1)

    mesh_w = meshio.Mesh(points=coords, cells=[("line", edges)], cell_data={"LENGTH0": [lengths]})
    out = args.out or os.path.join(head, f"{meshName}_lines_cm.vtk")
    mesh_w.write(out)

    print(f"{edges.shape[0]:,} edges. Length: mean {lengths.mean():.4g}, min {lengths.min():.4g}, "
          f"max {lengths.max():.4g} mm")
    print(f"Mesh written successfully with meshio: {out}")


if __name__ == '__main__':
    start = time.time()
    main()
    print("Total time was {} s".format(time.time() - start))
