"""
forward_jimena_vtk.py - Modelo directo (ForwardJimena.m) a partir de una malla tetraedrica VTK.

Pasos:
  1. Lee la malla tetraedrica (VTK/VTU) con sus point_data: etiqueta de region (PART),
     los tres vectores de fibra y, opcionalmente, los tiempos de activacion de referencia (AT).
  2. Superficie, centros y volumenes de los tetraedros.
  3. Malla de lineas W (aristas unicas) con su longitud (LENGTH0) y su etiqueta (PART).
  4. Fibras por arista: el centro de cada arista toma los vectores del punto mas cercano y
     se unen en triORTHO = [fibra sheet normal] (revisando que sean ortonormales).
  5. Tiempo de recorrido de cada arista y tiempos de activacion (Dijkstra desde las raices).
  6. Pseudo-ECG de 12 derivaciones para el voltaje escalon -87/30 mV.
  7. Guarda VTK (malla con D, malla de lineas), el pECG en .mat y las figuras.

Ejemplo:
  python forward_jimena_vtk.py --tet_mesh corazon.vtk --roots raices.txt --units cm

Unidades: las coordenadas de la malla, de las raices y de los electrodos (si das un archivo)
se interpretan en --units y se pasan a cm; las velocidades siempre van en cm/ms.
"""

import argparse
import os
import sys

import numpy as np

import mesh_tools as mt

FIBER = "rbm_60_minus60_60_minus60_fiber"
SHEET = "rbm_60_minus60_60_minus60_sheet_S"
NORMAL = "rbm_60_minus60_60_minus60_sheet_N"


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_argument_group("entradas")
    g.add_argument("--tet_mesh", required=True, help="malla tetraedrica (.vtk, .vtu)")
    g.add_argument("--line_mesh", required=True, help="malla tetraedrica (.vtk, .vtu)")
    g.add_argument("--roots", required=True, help=".txt con las raices (una fila x y z por raiz)")
    g.add_argument("--units", choices=["cm", "mm", "um"], default="cm",
                   help="unidades de la malla, raices y electrodos (default: cm)")
    g.add_argument("--electrodes", default=None,
                   help=".txt con 10 filas x y z en orden LA RA LL RL V1..V6 "
                        "(default: los de ForwardJimena.m, en cm)")

    g = p.add_argument_group("campos de la malla (point_data)")
    g.add_argument("--part_field", default="PART", help="etiqueta de region (xyzPART) (default: PART)")
    g.add_argument("--endo_labels", type=float, nargs="+", default=[2, 3],
                   help="etiquetas del endocardio (default: 2 3)")
    g.add_argument("--fiber_field", default=FIBER, help=f"vector longitudinal (default: {FIBER})")
    g.add_argument("--sheet_field", default=SHEET, help=f"vector transversal/sheet (default: {SHEET})")
    g.add_argument("--normal_field", default=NORMAL, help=f"vector normal (default: {NORMAL})")
    g.add_argument("--at_field", default="AT",
                   help="tiempos de activacion de referencia, opcional (default: AT; si no existe se omite)")
    g.add_argument("--at_offset", type=float, default=1.0,
                   help="se compara D con AT - at_offset, como xyzAT-1 en MATLAB (default: 1)")

    g = p.add_argument_group("modelo")
    g.add_argument("--vel_endo", type=float, default=0.179, help="velocidad en el endocardio, cm/ms (default: 0.179)")
    g.add_argument("--vel2", type=float, nargs=3, default=[0.004, 0.001, 0.0005], metavar=("F", "S", "N"),
                   help="diagonal de VEL (fibra sheet normal). La velocidad efectiva es sqrt(valor) cm/ms "
                        "(default: 0.004 0.001 0.0005)")
    g.add_argument("--n_times", type=int, default=50, help="instantes del pECG (default: 50)")
    g.add_argument("--v_rest", type=float, default=-87.0, help="voltaje en reposo, mV (default: -87)")
    g.add_argument("--v_active", type=float, default=30.0, help="voltaje activado, mV (default: 30)")
    g.add_argument("--orthonormal_tol", type=float, default=1e-3,
                   help="tolerancia para revisar la ortonormalidad (default: 1e-3)")
    g.add_argument("--orthonormalize", action="store_true",
                   help="corregir las fibras con Gram-Schmidt si no son ortonormales")
    g.add_argument("--fiber_mode", choices=["nearest", "mean"], default="nearest",
                   help="nearest: punto mas cercano al centro de la arista (fibers_to_lines.py). "
                        "mean: promedio de los dos extremos, no depende del redondeo (default: nearest)")

    g = p.add_argument_group("ejecucion y salidas")
    g.add_argument("--n_workers", type=int, default=mt.default_n_workers(),
                   help="hilos para k-d tree y campo de derivacion (default: nucleos, max 8)")
    g.add_argument("--out_dir", default=None, help="carpeta de salida (default: la de la malla)")
    g.add_argument("--prefix", default=None, help="prefijo de los archivos (default: nombre de la malla)")
    g.add_argument("--out_ext", choices=[".vtk", ".vtu"], default=".vtk", help="formato de las mallas (default: .vtk)")
    g.add_argument("--no_save_mesh", action="store_true", help="no guardar la malla tetraedrica con D")
    g.add_argument("--no_save_lines", action="store_true", help="no guardar la malla de lineas W")
    g.add_argument("--no_plots", action="store_true", help="no generar figuras")
    g.add_argument("--show", action="store_true", help="ademas de guardarlas, mostrar las figuras")
    return p.parse_args(argv)


def check_inputs(a):
    missing = [f for f in (a.tet_mesh, a.roots, a.electrodes) if f and not os.path.isfile(f)]
    if missing:
        for f in missing:
            print(f"No encontre: {f}")
        sys.exit(1)


def make_plots(a, out, T, pECG, xyz, faces, D, AT, show):
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # pECG: mismas 8 derivaciones que ForwardJimena.m
    fig, axes = plt.subplots(1, 8, figsize=(20, 3))
    for ax, col in zip(axes, [0, 1, 6, 7, 8, 9, 10, 11]):
        ax.plot(T, pECG[:, col])
        ax.set_title(mt.PECG_LABELS[col])
        ax.set_xlabel("t (ms)")
    fig.tight_layout()
    fig.savefig(out + "_pECG.png", dpi=200)

    if AT is not None:
        fig = plt.figure()
        plt.hist(D[np.isfinite(D)] - (AT - a.at_offset)[np.isfinite(D)], 50)
        plt.title(f"D - (AT - {a.at_offset:g})")
        plt.xlabel("ms")
        fig.savefig(out + "_AT_hist.png", dpi=200)

    # Mapas de activacion sobre la superficie (pyvista, sin ventana)
    try:
        import pyvista as pv
        surf = mt.surface_polydata(xyz, faces)
        maps = [("AT map graph model", D)]
        if AT is not None:
            maps.insert(0, ("AT map", AT - a.at_offset))
        finite = np.isfinite(D)
        clim = [0.0, float(np.nanmax(np.where(finite, D, np.nan)))]
        pl = pv.Plotter(shape=(1, len(maps)), off_screen=not show, window_size=(700 * len(maps), 650))
        for i, (title, val) in enumerate(maps):
            pl.subplot(0, i)
            s = surf.copy()
            s.point_data["t"] = np.where(np.isfinite(val), val, np.nan)
            pl.add_mesh(s, scalars="t", clim=clim, cmap="viridis", show_scalar_bar=True,
                        scalar_bar_args={"title": "ms"})
            pl.add_text(title, font_size=12)
        pl.link_views()
        if show:
            pl.show(screenshot=out + "_AT_maps.png")
        else:
            pl.screenshot(out + "_AT_maps.png")
            pl.close()
    except Exception as e:                                         # sin OpenGL, etc.
        print(f"Aviso: no se pudieron dibujar los mapas de activacion ({e}). "
              f"Abre la malla de salida en Paraview (campo D).")

    if show:
        plt.show()
    plt.close("all")


def main(argv=None):
    a = parse_args(argv)
    check_inputs(a)
    tic = mt.Timer()
    scale = mt.UNIT_TO_CM[a.units]

    out_dir = a.out_dir or os.path.dirname(os.path.abspath(a.tet_mesh))
    os.makedirs(out_dir, exist_ok=True)
    prefix = a.prefix or os.path.splitext(os.path.basename(a.tet_mesh))[0]
    out = os.path.join(out_dir, prefix)

    # ---- 1. Malla tetraedrica ------------------------------------------------
    grid, xyz_in, tri = mt.read_tet_mesh(a.tet_mesh)
    xyz = xyz_in * scale
    n_nodes = xyz.shape[0]
    tic(f"Malla: {n_nodes:,} nodos, {tri.shape[0]:,} tetraedros")

    part = mt.get_point_array(grid, a.part_field)
    if part.ndim > 1:
        part = part[:, 0]
    f = mt.get_point_array(grid, a.fiber_field, 3)
    s = mt.get_point_array(grid, a.sheet_field, 3)
    n = mt.get_point_array(grid, a.normal_field, 3)
    AT = None
    if a.at_field and a.at_field in grid.point_data:
        AT = np.asarray(grid.point_data[a.at_field], dtype=np.float64).ravel()
    else:
        print(f"Sin tiempos de referencia ('{a.at_field}' no esta en point_data): se omite la comparacion.")

    endo_nodes = np.flatnonzero(np.isin(part, a.endo_labels))     # H.onENDOids
    if endo_nodes.size == 0:
        print(f"No hay nodos con etiqueta {a.endo_labels} en '{a.part_field}'. "
              f"Etiquetas presentes: {np.unique(part)}")
        sys.exit(1)

    # ---- 2. Superficie, centros y volumenes ---------------------------------
    grid, xyz_in, tri = mt.read_tet_mesh(a.line_mesh)
    faces = mt.boundary_faces(tri, n_nodes)                       # H.face
    centers, vols = mt.tet_centers_volumes(xyz, tri)              # H.triCENTER, H.triVOL
    tic(f"Superficie: {faces.shape[0]:,} triangulos; volumen total {vols.sum():.3f} cm^3")

    # ---- 3. Malla de lineas W -------------------------------------------------
    #Read line mesh
    edges = mt.unique_edges(tri, n_nodes)                         # W.tri
    lengths = mt.edge_lengths(xyz, edges)                         # W.triLENGTH0
    epart = mt.edge_part(part, edges)                             # W.triPART
    on_endo = np.isin(epart, a.endo_labels)                       # W.trionENDO
    tic(f"Malla de lineas: {edges.shape[0]:,} aristas ({on_endo.sum():,} en el endocardio)")

    # ---- 4. Fibras --------------------------------------------------------------
    bad = mt.check_orthonormal(f, s, n, a.orthonormal_tol)
    if bad.any() and a.orthonormalize:
        f, s, n = mt.orthonormalize(f, s, n)
        print("Fibras corregidas con Gram-Schmidt. Nueva revision:")
        mt.check_orthonormal(f, s, n, a.orthonormal_tol)
    # (con nearest se busca en las coordenadas originales del archivo, con su mismo tipo de dato,
    #  para desempatar exactamente igual que fibers_to_lines.py)
    fe, se, ne, dist = mt.fibers_to_edges(np.asarray(grid.points), edges, f, s, n, a.fiber_mode, a.n_workers)
    del f, s, n
    if dist is not None:
        tic(f"Fibras asignadas a las aristas (distancia centro -> punto: media {dist.mean():.4g}, "
            f"max {dist.max():.4g} {a.units})")
        del dist
    else:
        tic("Fibras asignadas a las aristas (promedio de los extremos)")

    # ---- 5. Tiempos de activacion ---------------------------------------------
    T_edge = mt.edge_travel_times(xyz, edges, lengths, on_endo, fe, se, ne, a.vel_endo, a.vel2)

    roots_xyz = mt.read_points_txt(a.roots) * scale
    pos, dr = mt.closest_nodes(xyz[endo_nodes], roots_xyz, a.n_workers)
    roots = endo_nodes[pos]                                        # ROOTSid
    for k, (r, d) in enumerate(zip(roots, dr)):
        print(f"  raiz {k + 1}: nodo {r} a {d / scale:.4g} {a.units} del punto dado")
    if np.max(dr) > 1.0:
        print("  Aviso: alguna raiz queda a mas de 1 cm del endocardio; revisa --units y el archivo de raices.")

    D = mt.distance_to_roots(edges, T_edge, roots, n_nodes)       # H.xyzD
    n_inf = int(np.isinf(D).sum())
    if n_inf:
        print(f"Aviso: {n_inf:,} nodos no estan conectados a ninguna raiz (D = inf).")
    tic(f"Tiempos de activacion: max {np.nanmax(D[np.isfinite(D)]):.2f} ms")

    if AT is not None:
        ref = AT - a.at_offset
        ok = np.isfinite(D)
        diff = D[ok] - ref[ok]
        rng = np.ptp(ref[ok]) or 1.0
        print(f"  Comparacion con '{a.at_field}': mediana {np.median(diff):.2f} ms, "
              f"media |dif| {np.abs(diff).mean():.2f} ms, RMS relativo {100 * np.sqrt(np.mean(diff ** 2)) / rng:.1f} %")

    # ---- 6. Pseudo-ECG --------------------------------------------------------
    E = mt.read_points_txt(a.electrodes) * scale if a.electrodes else mt.DEFAULT_ELECTRODES_CM
    if E.shape[0] != 10:
        print(f"El archivo de electrodos debe tener 10 filas ({' '.join(mt.ELECTRODE_ORDER)}).")
        sys.exit(1)
    L = mt.lead_field(xyz, tri, E, a.n_workers)
    T = np.linspace(0, np.max(D[np.isfinite(D)]), a.n_times)
    pECG = mt.step_pecg(L, D, T, a.v_rest, a.v_active)
    tic(f"Pseudo-ECG: {a.n_times} instantes")

    # ---- 7. Salidas -------------------------------------------------------------
    import scipy.io as sio
    sio.savemat(out + "_pECG.mat", {"pECG": pECG, "T": T[None, :],
                                    "pECGLabels": np.array(mt.PECG_LABELS, dtype=object),
                                    "ROOTSid": roots[None, :] + 1, "ROOTSxyz": roots_xyz / scale,
                                    "ELECTRODES": E / scale})
    saved = [out + "_pECG.mat"]

    if not a.no_save_mesh:
        grid.point_data["D"] = D
        grid.save(out + "_forward" + a.out_ext)
        saved.append(out + "_forward" + a.out_ext)

    if not a.no_save_lines:
        ortho = mt.build_tri_ortho(fe, se, ne)
        W = mt.lines_grid(xyz_in, edges, {
            "LENGTH0": lengths / scale,
            "PART": epart,
            "onENDO": on_endo.astype(np.uint8),
            "T": T_edge,
            # triORTHO en 9 componentes: ORTHO.reshape(-1, 3, 3)[:, :, k] = vector k (fibra, sheet, normal)
            "ORTHO": ortho.reshape(-1, 9).astype(np.float32),
            a.fiber_field: fe.astype(np.float32),
            a.sheet_field: se.astype(np.float32),
            a.normal_field: ne.astype(np.float32),
        })
        del ortho
        W.save(out + "_lines" + a.out_ext)
        saved.append(out + "_lines" + a.out_ext)
    tic("Archivos guardados")

    if not a.no_plots:
        make_plots(a, out, T, pECG, xyz, faces, D, AT, a.show)
        saved += [out + "_pECG.png"] + ([out + "_AT_hist.png"] if AT is not None else []) + [out + "_AT_maps.png"]
        tic("Figuras guardadas")

    print("\nSalidas:")
    for f_ in saved:
        if os.path.exists(f_):
            print("  ", f_)
    return {"D": D, "pECG": pECG, "T": T, "roots": roots, "edges": edges, "T_edge": T_edge}


if __name__ == "__main__":
    main()
