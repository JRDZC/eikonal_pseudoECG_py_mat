"""
fibers_to_lines.py - Asigna a cada elemento linea los vectores de fibra del punto mas cercano
de la malla tetraedrica (point_data -> cell_data).

Version mejorada:
  * Argumentos por linea de comandos (los valores por defecto son los de la version original).
  * Los 3 vectores (fibra, sheet, normal) en UNA sola pasada: un solo k-d tree y una sola
    busqueda, en paralelo (--workers). Ademas los une en 'triORTHO' (9 componentes).
  * Revisa que los 3 vectores sean ortonormales e imprime un aviso si no lo son.
  * Funciona con la salida de createLineMesh.py (UnstructuredGrid): la original fallaba
    porque usaba line_mesh.lines, que solo existe en PolyData.
  * Revisa que la malla de lineas y la tetraedrica esten en las mismas unidades.

triORTHO.reshape(-1, 3, 3)[:, :, k] es el vector k (0 fibra, 1 sheet, 2 normal), la misma
convencion que W.triORTHO en MATLAB.

Ejemplo:
  python fibers_to_lines.py --tet_file malla_tetra.vtk --line_file malla_tetra_lines_mm.vtk
"""

import argparse
import time

import numpy as np
import pyvista as pv
from scipy.spatial import KDTree

DEFAULT_ARRAYS = ["rbm_60_minus60_60_minus60_fiber",
                  "rbm_60_minus60_60_minus60_sheet_S",
                  "rbm_60_minus60_60_minus60_sheet_N"]

TO_CM = {"cm": 1.0, "mm": 0.1, "um": 1e-4}


def line_connectivity(line_mesh):
    """Conectividad (n_lineas, 2) para PolyData o UnstructuredGrid."""
    if isinstance(line_mesh, pv.PolyData):
        return line_mesh.lines.reshape(-1, 3)[:, 1:]
    cells = line_mesh.cells_dict
    if int(pv.CellType.LINE) not in cells:
        raise ValueError(f"La malla de lineas no tiene elementos linea: {sorted(cells)}")
    return cells[int(pv.CellType.LINE)]


def check_orthonormal(f, s, n, tol):
    norms = np.column_stack([np.linalg.norm(v, axis=1) for v in (f, s, n)])
    dots = np.column_stack([np.einsum("ij,ij->i", f, s), np.einsum("ij,ij->i", f, n),
                            np.einsum("ij,ij->i", s, n)])
    dn, dd = np.abs(norms - 1).max(axis=1), np.abs(dots).max(axis=1)
    bad = (dn > tol) | (dd > tol)
    if bad.any():
        print(f"ATENCION: los 3 vectores NO son ortonormales en {bad.sum():,} de {len(bad):,} puntos "
              f"(max |norma-1| = {dn.max():.3e}, max |producto punto| = {dd.max():.3e}, tolerancia {tol:g}).")
        zero = (norms < 1e-12).any(axis=1)
        if zero.any():
            print(f"    {zero.sum():,} puntos tienen algun vector nulo.")
    else:
        print(f"Los 3 vectores son ortonormales en los {len(bad):,} puntos "
              f"(max |norma-1| = {dn.max():.1e}, max |producto punto| = {dd.max():.1e}).")
    return bad


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tet_file", default="malla_tetra.vtu", help="malla tetraedrica con los point_data")
    p.add_argument("--line_file", default=None,
                   help="malla de lineas existente (p. ej. salida de createLineMesh.py). "
                        "Si no se da, se generan las aristas de la malla tetraedrica")
    p.add_argument("--out_file", default=None, help="salida (default: <line_file o tet_file>_fibers.vtk)")
    p.add_argument("--arrays", nargs="+", default=DEFAULT_ARRAYS,
                   help="point_data a pasar a las lineas. Si son 3, se unen en triORTHO "
                        "(orden: fibra sheet normal)")
    p.add_argument("--ortho_name", default="triORTHO", help="nombre del cell_data con los 3 vectores unidos")
    p.add_argument("--tol", type=float, default=1e-3, help="tolerancia de ortonormalidad (default: 1e-3)")
    p.add_argument("--workers", type=int, default=-1, help="hilos para la busqueda (-1 = todos)")
    p.add_argument('--unit_tetmesh', type=str, required=True, choices=list(TO_CM), help='units of the input mesh')
    args = p.parse_args()

    tet_mesh = pv.read(args.tet_file)
    missing = [a for a in args.arrays if a not in tet_mesh.point_data]
    if missing:
        raise KeyError(f"{missing} no estan en point_data. Disponibles: {list(tet_mesh.point_data.keys())}")
    vecs = [np.asarray(tet_mesh.point_data[a]) for a in args.arrays]

    tet_mesh.points = tet_mesh.points * TO_CM[args.unit_tetmesh]

    if args.line_file is not None:
        line_mesh = pv.read(args.line_file)
    else:
        line_mesh = tet_mesh.extract_all_edges()
    conn = line_connectivity(line_mesh) #get elements

    # Misma escala: si la malla de lineas esta en mm y la tetraedrica en cm, los puntos no coinciden
    ext_t, ext_l = np.ptp(tet_mesh.points, axis=0), np.ptp(line_mesh.points, axis=0)
    ratio = ext_l.max() / ext_t.max()
    if not 0.9 < ratio < 1.1:
        raise ValueError(f"La malla de lineas mide {ratio:.3g} veces la tetraedrica: parecen estar en "
                         f"unidades distintas (createLineMesh.py escribe en mm).")

    centros = line_mesh.points[conn].mean(axis=1)
    distancias, idx = KDTree(tet_mesh.points).query(centros, workers=args.workers)#distance from elements centers in line mesh to closes points it tet mesh

    for name, v in zip(args.arrays, vecs):
        line_mesh.cell_data[name] = v[idx]
    if len(vecs) == 3 and all(v.ndim == 2 and v.shape[1] == 3 for v in vecs):
        check_orthonormal(*vecs, args.tol)
        line_mesh.cell_data[args.ortho_name] = np.stack([v[idx] for v in vecs], axis=2).reshape(-1, 9)

    print(f"Elementos linea: {line_mesh.n_cells:,}")
    print(f"Distancia media centro -> punto mas cercano: {distancias.mean():.4g}")
    print(f"Distancia maxima: {distancias.max():.4g}")

    out = args.out_file or (args.line_file or args.tet_file).rsplit(".", 1)[0] + "_fibers.vtk"
    line_mesh.save(out)
    print(f"Guardado en {out}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"Tiempo total {time.time() - t0:.1f} s")
