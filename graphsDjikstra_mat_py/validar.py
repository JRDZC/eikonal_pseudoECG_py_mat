"""
validar.py - Genera datos dummy y valida la traduccion MATLAB -> Python.

Uso:
    python validar.py
        Genera ./dummy_data/, corre todas las pruebas y guarda figuras PNG.

    python validar.py --comparar resultado_python.mat resultado_matlab.mat
        Compara el pECG de Python contra el de MATLAB (mismos datos de entrada).

Requiere en la misma carpeta: pecg.py, mesh_graph.py, vtk_io.py, forward_jimena.py
Dependencias: numpy, scipy, h5py, matplotlib  (meshio es opcional)
"""

import argparse
import os
import sys
import warnings

import numpy as np
import scipy.io as sio
import matplotlib
matplotlib.use("Agg")                     # sin ventanas: todo se guarda como PNG
import matplotlib.pyplot as plt
from scipy.spatial import Delaunay

import pecg
import mesh_graph
import vtk_io

OUT = "dummy_data"
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok)))
    print(f"  [{'OK   ' if ok else 'FALLA'}] {name}  {detail}")


# =============================================================================
# Generacion de mallas dummy
# =============================================================================
def _fibonacci_sphere(n, r):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    theta = np.pi * (1 + 5 ** 0.5) * k
    return r * np.column_stack([np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)])


def _reindex(xyz, tri):
    used = np.unique(tri)
    new = np.full(xyz.shape[0], -1)
    new[used] = np.arange(used.size)
    return xyz[used], new[tri]


def make_shell_mesh(center, r_in, r_out, h, seed=0):
    """'Corazon' dummy: cascara esferica tetraedrica. Devuelve xyz, tri (base 0), caras de borde."""
    rng = np.random.default_rng(seed)
    g = np.arange(-r_out, r_out + h, h)
    X = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    X += rng.uniform(-0.2 * h, 0.2 * h, X.shape)
    rad = np.linalg.norm(X, axis=1)
    X = X[(rad > r_in + 0.3 * h) & (rad < r_out - 0.3 * h)]
    area = lambda r: 4 * np.pi * r ** 2
    X = np.vstack([X, _fibonacci_sphere(int(area(r_in) / h ** 2 * 1.2), r_in),
                   _fibonacci_sphere(int(area(r_out) / h ** 2 * 1.2), r_out)])

    tri = Delaunay(X).simplices
    rc = np.linalg.norm(X[tri].mean(axis=1), axis=1)
    tri = tri[(rc > r_in) & (rc < r_out)]
    vol = pecg.mesh_volume(X, tri)
    tri = tri[vol > 1e-4 * h ** 3]                         # fuera astillas degeneradas
    xyz, tri = _reindex(X, tri)
    xyz = xyz + center

    # caras de borde = caras que pertenecen a un solo tetraedro
    faces = np.sort(np.vstack([tri[:, [0, 1, 2]], tri[:, [0, 1, 3]], tri[:, [0, 2, 3]], tri[:, [1, 2, 3]]]), axis=1)
    uniq, counts = np.unique(faces, axis=0, return_counts=True)
    return xyz, tri, uniq[counts == 1]


def save_mat_v73_like(path, H):
    """Guarda un struct H con el formato HDF5 de MATLAB -v7.3 (para probar ese lector)."""
    import h5py
    with h5py.File(path, "w") as f:
        g = f.create_group("H")
        g.attrs["MATLAB_class"] = np.bytes_("struct")
        for k, v in H.items():
            d = g.create_dataset(k, data=np.asarray(v, dtype=np.float64).T)
            d.attrs["MATLAB_class"] = np.bytes_("double")


def action_potential(t, at, apd=200.0):
    """Potencial de accion simplificado: subida rapida en 'at', meseta y repolarizacion."""
    up = 1 / (1 + np.exp(-(t - at) / 0.8))
    down = 1 / (1 + np.exp((t - at - apd) / 10.0))
    return -85 + 105 * up * down


# =============================================================================
# Pruebas
# =============================================================================
def test_geometria():
    print("\n1) Geometria de la malla (gradiente y volumen)")
    center = np.zeros(3)
    xyz, tri, _ = make_shell_mesh(center, 3.0, 4.5, 0.6)
    g = np.array([1.5, -2.0, 0.7])
    G = pecg.mesh_gradient(xyz, tri)
    err = np.abs(pecg.apply_gradient(G, xyz @ g + 3, tri.shape[0]) - g).max()
    check("Gradiente exacto en campo lineal", err < 1e-9, f"(error max {err:.1e})")

    vol = pecg.mesh_volume(xyz, tri).sum()
    exact = 4 / 3 * np.pi * (4.5 ** 3 - 3.0 ** 3)
    check("Volumen total ~ volumen de la cascara", abs(vol / exact - 1) < 0.05,
          f"({vol:.1f} vs {exact:.1f}, la malla es poliedrica)")


def test_dipolo():
    print("\n2) Limite de dipolo lejano (fisica del pseudo-ECG)")
    rng = np.random.default_rng(1)
    xyz = rng.random((300, 3)) - 0.5
    tri = Delaunay(xyz).simplices
    g = np.array([0.3, -1.0, 0.5])
    triG = np.tile(g, (tri.shape[0], 1))
    C, vol = pecg.mesh_faces_center(xyz, tri), pecg.mesh_volume(xyz, tri)
    E = rng.normal(size=(10, 3))
    E = 200 * E / np.linalg.norm(E, axis=1, keepdims=True)
    P = pecg.compute_pecg(C, vol, triG, E)[0]

    p = vol.sum() * g                                      # momento dipolar
    c = (C * vol[:, None]).sum(0) / vol.sum()
    phi = lambda e: p @ (c - e) / np.linalg.norm(c - e) ** 3
    lead_I = phi(E[0]) - phi(E[1])
    rel = abs(P[0] - lead_I) / abs(lead_I)
    check("Derivacion I = dipolo analitico", rel < 1e-2, f"(error relativo {rel:.1e})")


def test_grafo():
    print("\n3) Tiempos de activacion por grafo (Dijkstra)")
    n = 12
    idx = np.arange(n * n).reshape(n, n)
    e = np.vstack([np.column_stack([idx[:, :-1].ravel(), idx[:, 1:].ravel()]),
                   np.column_stack([idx[:-1, :].ravel(), idx[1:, :].ravel()])])
    d = mesh_graph.distance_to_roots((e, np.ones(len(e))), [0])
    ii, jj = np.divmod(np.arange(n * n), n)
    check("Rejilla con pesos 1 = distancia Manhattan", np.array_equal(d, ii + jj))

    d2 = mesh_graph.distance_to_roots((e, np.ones(len(e))), [0, idx[-1, -1]])
    check("Varias raices = minimo sobre raices", np.array_equal(d2, np.minimum(ii + jj, 2 * (n - 1) - ii - jj)))

    e_dup = np.vstack([e, e[:5][:, ::-1]])
    w_dup = np.concatenate([np.ones(len(e)), np.full(5, 0.25)])
    d3 = mesh_graph.distance_to_roots((e_dup, w_dup), [0])
    check("Aristas duplicadas: gana la mas barata", d3[1] == 0.25)


def test_vtk():
    print("\n4) Lectura/escritura VTK")
    rng = np.random.default_rng(2)
    xyz = rng.random((60, 3))
    tri = Delaunay(xyz).simplices
    M = {"xyz": xyz, "tri": tri, "celltype": 10, "xyzAT": rng.random(60),
         "triVOL": rng.random(len(tri)), "triG": rng.random((len(tri), 3))}
    for ab, comp in [("ascii", False), ("binary", False), ("binary", True)]:
        fn = os.path.join(OUT, f"roundtrip_{ab}{'_comp' if comp else ''}.vtk")
        vtk_io.write_vtk(M, fn, ab, comp)
        R = vtk_io.read_vtk(fn)
        ok = all(np.allclose(np.asarray(R[k], float), np.asarray(M[k], float), atol=1e-6)
                 for k in ("xyz", "tri", "xyzAT", "triVOL", "triG"))
        check(f"Ida y vuelta {ab}{' comprimido' if comp else ''}", ok)
    try:
        import meshio
        m = meshio.read(os.path.join(OUT, "roundtrip_binary.vtk"))
        check("meshio (lector externo) abre el VTK", np.allclose(m.points, xyz) and m.cells[0].type == "tetra")
    except ImportError:
        print("  (meshio no instalado: se omite la validacion externa; pip install meshio)")


def test_pecg_flujo(xyz, tri, faces):
    print("\n5) Flujo compPECG completo (malla v7.3 + electrodos + archivos vm_step_*.txt)")
    from forward_jimena import ELECTRODES
    exp = os.path.join(OUT, "experimento") + os.sep
    os.makedirs(exp, exist_ok=True)

    mesh_v73 = os.path.join(OUT, "malla_v73.mat")
    mesh_v5 = os.path.join(OUT, "malla_v5.mat")
    for p in (mesh_v73, mesh_v5, os.path.splitext(mesh_v73)[0] + "_Gop.npz",
              os.path.splitext(mesh_v5)[0] + "_Gop.npz"):
        if os.path.exists(p):
            os.remove(p)

    save_mat_v73_like(mesh_v73, {"xyz": xyz, "tri": tri + 1})
    elec = os.path.join(OUT, "electrodos.mat")
    sio.savemat(elec, {name: ELECTRODES[i][None, :] for i, name in enumerate(pecg.ELECTRODE_ORDER)})

    # Activacion desde un punto del endocardio a 0.06 cm/ms, potencial de accion en cada nodo
    start = xyz[np.argmin(np.linalg.norm(xyz - xyz.mean(0), axis=1))]
    at = np.linalg.norm(xyz - start, axis=1) / 0.06
    t_ms = np.arange(0, 151)
    V = np.stack([action_potential(t, at) for t in t_ms], axis=1)       # (nodos, tiempos)
    for k in range(t_ms.size):
        np.savetxt(os.path.join(exp, f"vm_step_{k}.txt"), V[:, k], fmt="%.6f")
    sio.savemat(mesh_v5, {"H": {"xyz": xyz, "tri": tri + 1.0, "v": V}})

    run = lambda mesh, slow, name: pecg.comp_pecg_function_txt(
        mesh, elec, exp, slow, 3, 0, 150, 1, 1, name, plot=True)
    P_txt, time = run(mesh_v73, True, "pECG_modo_txt")
    P_v, _ = run(mesh_v5, True, "pECG_modo_v")
    P_fast, _ = run(mesh_v5, False, "pECG_modo_rapido")

    scale = np.abs(P_txt).max()
    check("Modo .txt = modo con H.v (lento)", np.abs(P_txt - P_v).max() < 1e-6 * scale)
    check("Modo lento = modo rapido", np.abs(P_v - P_fast).max() < 1e-9 * scale)
    check("Cache de Gop creada", os.path.exists(os.path.splitext(mesh_v73)[0] + "_Gop.npz"))
    einth = np.abs(P_txt[:, 1] - P_txt[:, 0] - P_txt[:, 2]).max()
    check("Ley de Einthoven: II = I + III", einth < 1e-9 * scale)
    gold = np.abs(P_txt[:, 3] + P_txt[:, 4] + P_txt[:, 5]).max()
    check("aVR + aVL + aVF = 0", gold < 1e-9 * scale)
    check("pECG sin NaN/Inf", np.isfinite(P_txt).all())
    print(f"  Figura del ECG dummy: {exp}pECG_modo_txt.png")


def test_forward(xyz, tri, faces):
    print("\n6) Flujo ForwardJimena completo")
    plt.close("all")                       # cierra las figuras del pseudo-ECG de la prueba 5
    import forward_jimena as fj
    rng = np.random.default_rng(4)
    r = np.linalg.norm(xyz - xyz.mean(0), axis=1)
    part = np.where(r < r.min() + 0.2, 2.0, 1.0)                        # endocardio = cara interna

    edges = np.unique(np.sort(np.vstack([tri[:, [a, b]] for a in range(4) for b in range(a + 1, 4)]), axis=1), axis=0)
    L0 = np.linalg.norm(xyz[edges[:, 1]] - xyz[edges[:, 0]], axis=1)
    on_endo = (part[edges[:, 0]] == 2) & (part[edges[:, 1]] == 2)

    # Fibras circunferenciales: columnas de D = [fibra, radial, normal]
    mid = xyz[edges].mean(1) - xyz.mean(0)
    s = mid / np.linalg.norm(mid, axis=1, keepdims=True)
    f = np.cross([0, 0, 1.0], s)
    f[np.linalg.norm(f, axis=1) < 1e-6] = [1.0, 0, 0]
    f /= np.linalg.norm(f, axis=1, keepdims=True)
    ortho = np.stack([f, s, np.cross(f, s)], axis=2)

    # "Bidominio" dummy: el mismo modelo con velocidades perturbadas 5 % (solo para tener que comparar)
    W_tmp = {"xyz": xyz, "tri": edges, "triLENGTH0": L0 * rng.uniform(0.95, 1.05, L0.size),
             "trionENDO": on_endo, "triORTHO": ortho}
    endo_ids = np.flatnonzero(part == 2)
    roots = endo_ids[mesh_graph.closest_element({"xyz": xyz[endo_ids]}, fj.ROOTS_XYZ)[0]]
    at_ref = mesh_graph.distance_to_roots((edges, fj.edge_travel_times(W_tmp)), roots, n_nodes=len(xyz)) + 1

    H = {"xyz": xyz, "tri": tri + 1.0, "face": faces + 1.0, "xyzPART": part[:, None], "xyzAT": at_ref[:, None]}
    W = {"xyz": xyz, "tri": edges + 1.0, "triLENGTH0": L0[:, None], "trionENDO": on_endo[:, None], "triORTHO": ortho}
    fj.MESH_FILE = os.path.join(OUT, "HeartDummy_coarse.mat")
    fj.REF_ECG_FILE = os.path.join(OUT, "V03_dummy.mat")
    fj.VTK_OUT = os.path.join(OUT, "HeartDummy_forward.vtk")
    sio.savemat(fj.MESH_FILE, {"H": H, "W": W})
    tt = np.linspace(0, 1, 50)
    bump = lambda c, w, a: (a * np.exp(-((tt - c) / w) ** 2) + 0.05)[:, None]
    sio.savemat(fj.REF_ECG_FILE, {"I": bump(.3, .08, 1), "II": bump(.35, .08, 1.2), "V1": bump(.3, .06, -1),
                                  "V2": bump(.3, .06, .8), "V3": bump(.32, .06, 1), "V4": bump(.35, .06, 1.2),
                                  "V5": bump(.37, .06, 1), "V6": bump(.4, .06, .7)})

    import builtins, contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):                    # silencia el contador 1..50
        Hp, Wp, P, T = fj.main()
    for i, num in enumerate(plt.get_fignums()):
        plt.figure(num).savefig(os.path.join(OUT, f"forward_fig{i + 1}.png"), dpi=120)
    plt.close("all")

    check("Tiempos de activacion finitos", np.isfinite(Hp["xyzD"]).all())
    root_ids = Hp["onENDOids"][mesh_graph.closest_element({"xyz": Hp["onENDO"]}, fj.ROOTS_XYZ)[0]]
    check("Activacion = 0 en los nodos raiz", np.all(Hp["xyzD"][root_ids] == 0))
    diff = Hp["xyzD"] - (Hp["xyzAT"] - 1)
    check("Diferencia con 'bidominio' dummy pequena", np.abs(np.median(diff)) < 0.1 * Hp["xyzD"].max(),
          f"(mediana {np.median(diff):.2f}, max AT {Hp['xyzD'].max():.1f})")
    check("pECG finito y con Einthoven", np.isfinite(P).all() and
          np.abs(P[:, 1] - P[:, 0] - P[:, 2]).max() < 1e-9 * np.abs(P).max())
    R = vtk_io.read_vtk(fj.VTK_OUT)
    check("VTK final se relee con AT", np.allclose(R["xyzD"], Hp["xyzD"]))
    print(f"  Figuras: {OUT}/forward_fig*.png  |  VTK para Paraview: {fj.VTK_OUT}")


# =============================================================================
# Comparacion contra MATLAB
# =============================================================================
def comparar(py_path, ml_path):
    a = np.asarray(pecg.load_mat(py_path)["pECG"], dtype=float)
    b = np.asarray(pecg.load_mat(ml_path)["pECG"], dtype=float)
    if a.shape != b.shape:
        print(f"Formas distintas: Python {a.shape} vs MATLAB {b.shape}")
        return 1
    print(f"{'Deriv.':<6} {'err. rel. max':>14} {'correlacion':>12}")
    peor = 0.0
    for i, name in enumerate(pecg.PECG_LABELS):
        rel = np.abs(a[:, i] - b[:, i]).max() / max(np.abs(b[:, i]).max(), 1e-300)
        corr = np.corrcoef(a[:, i], b[:, i])[0, 1] if np.std(b[:, i]) > 0 else np.nan
        peor = max(peor, rel)
        print(f"{name:<6} {rel:>14.2e} {corr:>12.6f}")
    ok = peor < 1e-6
    print(f"\n{'COINCIDEN' if ok else 'DIFIEREN'} (peor error relativo {peor:.2e}; "
          f"esperado < 1e-6, suele ser ~1e-12)")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--comparar", nargs=2, metavar=("PYTHON_MAT", "MATLAB_MAT"))
    args = ap.parse_args()
    if args.comparar:
        sys.exit(comparar(*args.comparar))

    os.makedirs(OUT, exist_ok=True)
    warnings.simplefilter("ignore", UserWarning)
    print(f"Datos dummy y resultados en ./{OUT}/")

    test_geometria()
    test_dipolo()
    test_grafo()
    test_vtk()

    from forward_jimena import ROOTS_XYZ
    xyz, tri, faces = make_shell_mesh(ROOTS_XYZ.mean(0), 3.0, 4.5, 0.6)
    print(f"\nMalla dummy del 'corazon': {len(xyz)} nodos, {len(tri)} tetraedros")
    test_pecg_flujo(xyz, tri, faces)
    test_forward(xyz, tri, faces)

    n_ok = sum(ok for _, ok in RESULTS)
    print(f"\nResumen: {n_ok}/{len(RESULTS)} pruebas OK")
    sys.exit(0 if n_ok == len(RESULTS) else 1)


if __name__ == "__main__":
    main()
