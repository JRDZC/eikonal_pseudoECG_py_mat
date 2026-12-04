"""
pecg.py - Calculo de pseudo-ECG (12 derivaciones) a partir de una malla tetraedrica.

Traduccion a Python de:
    compPECG_function_txt.m, computePECG.m, meshFacesCenter.m,
    meshGradient.m, meshVolume.m

Dependencias: numpy, scipy, h5py (para .mat v7.3), matplotlib (solo si plot=True)

Notas importantes respecto al original en MATLAB:
  * Los indices de H.tri vienen en base 1 (MATLAB); aqui se convierten a base 0 al cargar.
  * El operador de gradiente (Gop) NO se reescribe dentro del .mat de la malla: se guarda
    en un archivo aparte "<malla>_Gop.npz" junto a la malla y se reutiliza en siguientes
    ejecuciones. Si el .mat ya trae H.Gop (calculado por MATLAB), se usa ese.
"""

import os
import time as _time
import warnings

import numpy as np
import scipy.io as sio
import scipy.sparse as sp

ELECTRODE_ORDER = ["LA", "RA", "LL", "RL", "V1", "V2", "V3", "V4", "V5", "V6"]
PECG_LABELS = ["I", "II", "III", "aVR", "aVL", "aVF",
               "V1", "V2", "V3", "V4", "V5", "V6"]


# =============================================================================
# Lectura de archivos .mat (v5/v7 con scipy, v7.3 con h5py)
# =============================================================================
def _is_hdf5(path):
    try:
        import h5py
    except ImportError:
        return False
    return h5py.is_hdf5(path)


def _h5_to_py(obj, f):
    """Convierte un objeto HDF5 guardado por MATLAB (-v7.3) a tipos de Python."""
    import h5py

    if isinstance(obj, h5py.Group):
        # Matriz dispersa de MATLAB (formato CSC)
        if "MATLAB_sparse" in obj.attrs:
            nrows = int(obj.attrs["MATLAB_sparse"])
            jc = obj["jc"][()].astype(np.int64)
            ir = obj["ir"][()].astype(np.int64) if "ir" in obj else np.zeros(0, np.int64)
            data = obj["data"][()] if "data" in obj else np.zeros(0)
            return sp.csc_matrix((data, ir, jc), shape=(nrows, jc.size - 1))
        # Struct -> dict
        return {k: _h5_to_py(obj[k], f) for k in obj.keys() if not k.startswith("#")}

    # Dataset
    if obj.attrs.get("MATLAB_empty", 0):
        return np.zeros((0, 0))
    arr = obj[()]
    cls = obj.attrs.get("MATLAB_class", b"")
    if isinstance(cls, bytes):
        cls = cls.decode()

    if arr.dtype.kind == "O":  # cell arrays (referencias)
        out = np.empty(arr.shape, dtype=object)
        for idx, ref in np.ndenumerate(arr):
            out[idx] = _h5_to_py(f[ref], f)
        return out.T
    if cls == "char":
        return "".join(chr(c) for c in np.asarray(arr).T.ravel())
    # HDF5 guarda las matrices de MATLAB transpuestas
    return arr.T if arr.ndim >= 2 else arr


def load_mat(path, variables=None):
    """Equivalente a load(path) / load(path, 'var'). Devuelve un dict {nombre: valor}."""
    if _is_hdf5(path):
        import h5py
        with h5py.File(path, "r") as f:
            keys = variables or [k for k in f.keys() if not k.startswith("#")]
            return {k: _h5_to_py(f[k], f) for k in keys}
    d = sio.loadmat(path, simplify_cells=True, variable_names=variables)
    return {k: v for k, v in d.items() if not k.startswith("__")}


def _as_nx(arr, ncols):
    """Asegura forma (n, ncols); transpone si viene al reves."""
    arr = np.asarray(arr)
    if arr.ndim == 2 and arr.shape[1] != ncols and arr.shape[0] == ncols:
        arr = arr.T
    return arr


def load_mesh(mesh_path):
    """Equivalente a load(mesh_path, 'H'). Devuelve un dict con xyz, tri (base 0) y opcionales v, Gop."""

    if mesh_path.endswith('.mp3'):
        ...
    elif mesh_path.endswith('.flac'):
        ...

    H = load_mat(mesh_path, ["H"])["H"]
    mesh = {
        "xyz": _as_nx(H["xyz"], 3).astype(np.float64),
        "tri": _as_nx(H["tri"], 4).astype(np.int64) - 1,  # base 1 -> base 0
    }
    if "v" in H:
        v = np.asarray(H["v"], dtype=np.float64)
        if v.ndim == 1:
            v = v[:, None]
        mesh["v"] = v  # (n_nodos, n_tiempos)
    if "Gop" in H and sp.issparse(H["Gop"]):
        mesh["Gop"] = sp.csr_matrix(H["Gop"])
    return mesh


def load_electrodes(electrodes_path):
    """Equivalente a electrodes_positions = load(eletrodesPath) + armado de la matriz E (10x3)."""
    ep = load_mat(electrodes_path)
    return np.vstack([np.asarray(ep[name], dtype=np.float64).ravel()[:3]
                      for name in ELECTRODE_ORDER])


# =============================================================================
# Geometria de la malla
# =============================================================================
def mesh_faces_center(xyz, tri):
    """meshFacesCenter.m: centro (baricentro) de cada tetraedro -> (nT, 3)."""
    return xyz[tri].mean(axis=1)


def mesh_volume(xyz, tri):
    """meshVolume.m (opcion 'volume' para tetraedros): |det| / 6 -> (nT,)."""
    P1, P2, P3, P4 = (xyz[tri[:, i]] for i in range(4))
    triple = np.einsum("ij,ij->i", np.cross(P2 - P1, P3 - P1), P4 - P1)
    return np.abs(triple) / 6.0


def _batched_inv3(MAT):
    """Inversa de un lote de matrices 3x3 (nT,3,3). Los tetraedros degenerados quedan en 0."""
    det = np.linalg.det(MAT)
    scale = np.abs(MAT).max(axis=(1, 2)) ** 3
    bad = ~np.isfinite(det) | (np.abs(det) <= 1e-12 * scale)
    iMAT = np.zeros_like(MAT)
    ok = ~bad
    if ok.any():
        iMAT[ok] = np.linalg.inv(MAT[ok])
    if bad.any():
        warnings.warn(f"{bad.sum()} tetraedros degenerados (volumen ~0): su gradiente se fija en 0.")
    return iMAT


def mesh_gradient(xyz, tri, V=None):
    """
    meshGradient.m (celltype 10, tetraedros).

    Sin V: devuelve el operador disperso G de tamano (3*nT, nV) tal que
           (G @ v).reshape(3, nT).T  es el gradiente (nT, 3) del campo nodal v.
           (mismo orden de filas que la version de MATLAB: [gx; gy; gz]).
    Con V: devuelve directamente el gradiente (nT, 3) del campo V.
    """
    nV = xyz.shape[0]
    nT = tri.shape[0]

    P1 = xyz[tri[:, 0]]
    # Fila a de MAT[k] = arista (P_{a+2} - P1) del tetraedro k
    MAT = np.stack([xyz[tri[:, 1]] - P1,
                    xyz[tri[:, 2]] - P1,
                    xyz[tri[:, 3]] - P1], axis=1)
    iMAT = _batched_inv3(MAT)

    if V is not None:
        V = np.asarray(V, dtype=np.float64).ravel()
        if V.size != nV:
            raise ValueError("Number of nodes and number of scalar values must coincide.")
        dV = V[tri[:, 1:]] - V[tri[:, [0]]]              # (nT, 3)
        return np.einsum("kca,ka->kc", iMAT, dV)          # (nT, 3)

    rows, cols, vals = [], [], []
    tet = np.arange(nT)
    for c in range(3):                     # componente x, y, z
        r = c * nT + tet
        for a in range(3):                 # nodos 2, 3, 4
            rows.append(r); cols.append(tri[:, a + 1]); vals.append(iMAT[:, c, a])
        rows.append(r); cols.append(tri[:, 0]); vals.append(-iMAT[:, c, :].sum(axis=1))

    return sp.csr_matrix((np.concatenate(vals),
                          (np.concatenate(rows), np.concatenate(cols))),
                         shape=(3 * nT, nV))


def apply_gradient(Gop, v, nT):
    """reshape(Gop * v, [], 3) de MATLAB -> (nT, 3) o (nT, 3, nt) si v es 2D."""
    g = Gop @ v
    if g.ndim == 1:
        return g.reshape(3, nT).T
    return g.reshape(3, nT, -1).transpose(1, 0, 2)


# =============================================================================
# Pseudo-ECG
# =============================================================================
def compute_pecg(tri_center, tri_vol, triG, E):
    """
    computePECG.m
    triG: (nT, 3) o (nT, 3, nt).  E: (10, 3) en el orden LA RA LL RL V1..V6.
    Devuelve pECG (nt, 12): [I, II, III, aVR, aVL, aVF, V1..V6]
    """
    if triG.ndim == 2:
        triG = triG[:, :, None]
    nt = triG.shape[2]

    BSP = np.full((nt, E.shape[0]), np.nan)
    for e in range(E.shape[0]):
        if e == 3:  # RL (pierna derecha, tierra) no se usa
            continue
        r = tri_center - E[e]
        r2 = np.einsum("ij,ij->i", r, r)
        d1_r = r * (r2 ** -1.5)[:, None] * tri_vol[:, None]
        BSP[:, e] = np.tensordot(d1_r, triG, axes=([0, 1], [0, 1]))

    I = BSP[:, 0] - BSP[:, 1]
    II = BSP[:, 2] - BSP[:, 1]
    III = BSP[:, 2] - BSP[:, 0]

    # Referencia a la terminal central de Wilson (media de LA, RA, LL)
    BSP = BSP - BSP[:, [0, 1, 2]].mean(axis=1, keepdims=True)

    aVR = BSP[:, 1] * 3 / 2
    aVL = BSP[:, 0] * 3 / 2
    aVF = BSP[:, 2] * 3 / 2

    return np.column_stack([I, II, III, aVR, aVL, aVF,
                            BSP[:, 4], BSP[:, 5], BSP[:, 6],
                            BSP[:, 7], BSP[:, 8], BSP[:, 9]])


def _make_samples(start_time_ms, end_time_ms, dt, step):
    """Equivalente a startTime_ms/dt : step : endTime_ms/dt (incluye el extremo)."""
    a, b = start_time_ms / dt, end_time_ms / dt
    n = int(np.floor((b - a) / step + 1e-10)) + 1
    return a + step * np.arange(max(n, 0))


def plot_pecg(time, pECG, png_path=None):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 4, figsize=(16, 9))
    for i, ax in enumerate(axes.flat):
        ax.plot(time, pECG[:, i], linewidth=2)
        ax.set_title(PECG_LABELS[i]); ax.set_xlabel("t(ms)"); ax.set_ylabel("Norm V")
    fig.tight_layout()
    if png_path:
        fig.savefig(png_path, dpi=400)
    return fig


def comp_pecg_function_txt(mesh_path, electrodes_path, experiment_path, slow, n_digits,
                           start_time_ms, end_time_ms, dt, step, out_name, plot=False):
    """
    compPECG_function_txt.m

    n_digits se conserva por compatibilidad (solo lo usaba la lectura .ens, comentada en el original).
    plot=True reproduce la figura 3x4 que estaba comentada en MATLAB y la guarda como PNG.
    """
    H = load_mesh(mesh_path)
    E = load_electrodes(electrodes_path)
    out_path = experiment_path                 # Donde se guardan resultados
    ens_path = experiment_path + "vm_step"     # Ruta + nombre base de la simulacion

    samples = _make_samples(start_time_ms, end_time_ms, dt, step)
    n_samples = samples.size
    xyz, tri = H["xyz"], H["tri"]
    nT = tri.shape[0]

    tri_center = mesh_faces_center(xyz, tri)
    tri_vol = mesh_volume(xyz, tri)

    # Operador de gradiente: se reutiliza si ya existe (en el .mat o en la cache .npz)
    gop_cache = os.path.splitext(mesh_path)[0] + "_Gop.npz"
    if "Gop" in H:
        Gop = H["Gop"]
    elif os.path.isfile(gop_cache):
        print(f"Cargando Gop desde {gop_cache}")
        Gop = sp.load_npz(gop_cache).tocsr()
    else:
        print("Calculando operador de gradiente (Gop)...")
        Gop = mesh_gradient(xyz, tri)
        sp.save_npz(gop_cache, Gop)
        print(f"Gop guardado en {gop_cache}")

    t0 = _time.perf_counter()
    if slow and "v" in H:
        # CASO 1
        print("Compute ECG in slow mode (step by step) with Voltages per node on H matrix")
        pECG = np.zeros((n_samples, 12))
        for t in range(n_samples):
            print(f"Step {t + 1}/{n_samples}")
            triG = apply_gradient(Gop, H["v"][:, t], nT)
            pECG[t, :] = compute_pecg(tri_center, tri_vol, triG, E)[0]

    elif slow:
        # CASO 2
        print("Compute ECG in slow mode (step by step) with reading Voltages per step")
        pECG = np.zeros((n_samples, 12))
        for t in range(n_samples):
            name = f"{ens_path}_{t}.txt"       # como el original: indice t-1 en base 1
            print(f"Step {t}/{n_samples}: {name}")
            voltage = np.loadtxt(name, dtype=np.float64)
            triG = apply_gradient(Gop, voltage.ravel(order="F"), nT)
            pECG[t, :] = compute_pecg(tri_center, tri_vol, triG, E)[0]

    else:
        # CASO 3
        print("Compute ECG in fast mode but with an increase RAM requirement")
        if "v" not in H:
            raise KeyError("El modo rapido (slow=False) necesita que la malla H incluya el campo 'v'.")
        triG = apply_gradient(Gop, H["v"][:, :n_samples], nT)   # (nT, 3, n_samples)
        pECG = compute_pecg(tri_center, tri_vol, triG, E)
    print(f"Elapsed time is {_time.perf_counter() - t0:.6f} seconds.")

    # ---- Guardar (y graficar opcionalmente) ----
    time = samples * dt
    if plot:
        plot_pecg(time, pECG, out_path + out_name + ".png")
    sio.savemat(out_path + out_name + ".mat",
                {"pECG": pECG,
                 "time": time[None, :],
                 "pECGLabels": np.array(PECG_LABELS, dtype=object)})
    return pECG, time
