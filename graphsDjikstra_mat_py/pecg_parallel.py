"""
pecg_parallel.py - Version paralela de comp_pecg_function_txt (pecg.py) / compPECG_function_txt.m

En el CASO 2 (slow=True y la malla sin H.v) cada instante de tiempo
(leer el archivo de voltajes + calcular triG + calcular pECG) se reparte entre
varios trabajadores. Los casos 1 y 3 se delegan a la version original de pecg.py.

Necesita pecg.py en la misma carpeta.

Argumentos nuevos de comp_pecg_function_parallel:
    n_workers   : numero de trabajadores (por defecto, nucleos - 1).
    file_format : "txt" (por defecto) o "ens".
                    txt -> <experimento>vm_step_<t>.txt
                    ens -> <experimento>vm_step<NNN>.ens   (NNN con n_digits digitos)
    backend     : "process" (por defecto) o "thread".
                    process: un proceso por trabajador; cada uno carga su propia copia
                             de Gop y de los centros/volumenes -> usa mas RAM.
                    thread : comparten memoria (una sola copia); util con mallas enormes,
                             aunque acelera menos.
    chunk_size  : instantes que procesa cada trabajador de un jalon (por defecto 1).
                  Subirlo (2-8) acelera mallas chicas; con mallas de millones de
                  celdas dejalo en 1 por la RAM.

IMPORTANTE (Windows): el script que llame a esta funcion debe tener el bloque
    if __name__ == "__main__":
como run_pecg.py; si no, el backend "process" se cicla.
"""

import os
import time as _time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
import scipy.io as sio
import scipy.sparse as sp

import pecg

ENS_HEADER_BYTES = 80 + 80 + 4 + 80     # descripcion, "part", numero de parte, "coordinates"


# =============================================================================
# Lectura de archivos de voltaje
# =============================================================================
def read_ens_binary(name, n_nodes):
    """
    Lee un archivo EnSight Gold binario de una variable escalar por nodo
    (equivalente supuesto a readEnsBinaryElectra.m):
        80 bytes descripcion | 80 "part" | int32 numero de parte | 80 "coordinates" | n_nodes float32
    Tambien acepta un archivo con solo los n_nodes float32, sin encabezado.
    """
    size = os.path.getsize(name)
    if size == ENS_HEADER_BYTES + 4 * n_nodes:
        offset = ENS_HEADER_BYTES
    elif size == 4 * n_nodes:
        offset = 0
    else:
        raise ValueError(
            f"{name}: tamano {size} bytes no corresponde a {n_nodes} nodos en EnSight Gold binario "
            f"(se esperaban {ENS_HEADER_BYTES + 4 * n_nodes}). Revisa el formato del .ens "
            f"o usa file_format='txt'.")
    v = np.fromfile(name, dtype="<f4", count=n_nodes, offset=offset)
    # Si los valores son absurdos probablemente el archivo es big-endian
    if not np.isfinite(v).all() or np.abs(v).max() > 1e6:
        v_be = v.byteswap().view(">f4")
        if np.isfinite(v_be).all() and np.abs(v_be).max() <= 1e6:
            v = v_be
    return v.astype(np.float64)


def read_voltage(name, n_nodes, file_format):
    if file_format == "ens":
        return read_ens_binary(name, n_nodes)
    v = np.loadtxt(name, dtype=np.float64).ravel(order="F")
    if v.size != n_nodes:
        raise ValueError(f"{name}: tiene {v.size} valores pero la malla tiene {n_nodes} nodos.")
    return v


def voltage_file_names(ens_path, samples, n_digits, file_format):
    """Mismos nombres que la version MATLAB."""
    if file_format == "ens":
        return [f"{ens_path}{int(round(s)):0{n_digits}d}.ens" for s in samples]
    return [f"{ens_path}_{t}.txt" for t in range(len(samples))]


# =============================================================================
# Trabajadores
# =============================================================================
_W = {}     # estado de cada trabajador (en procesos: uno por proceso; en hilos: compartido)


def _init_worker(gop, tri_center, tri_vol, E, n_nodes, file_format):
    """Se ejecuta una vez por trabajador. gop puede ser la matriz o la ruta del .npz."""
    if isinstance(gop, str):
        gop = sp.load_npz(gop).tocsr()
    _W.update(Gop=gop, center=tri_center, vol=tri_vol, E=E,
              n_nodes=n_nodes, file_format=file_format, nT=tri_vol.size)


def _process_chunk(chunk):
    """chunk: lista de (indice, nombre). Lee los archivos, calcula triG y pECG."""
    idx = [i for i, _ in chunk]
    V = np.column_stack([read_voltage(n, _W["n_nodes"], _W["file_format"]) for _, n in chunk])
    triG = pecg.apply_gradient(_W["Gop"], V, _W["nT"])              # (nT, 3, k)
    P = pecg.compute_pecg(_W["center"], _W["vol"], triG, _W["E"])   # (k, 12)
    return idx, P, [n for _, n in chunk]


# =============================================================================
# Funcion principal
# =============================================================================
def comp_pecg_function_txt_parallel(mesh_path, electrodes_path, experiment_path, slow, n_digits,
                                start_time_ms, end_time_ms, dt, step, out_name, plot=False,
                                n_workers=None, file_format="txt", backend="process", chunk_size=1):
    file_format = file_format.lower()
    if file_format not in ("ens", "txt"):
        raise ValueError("file_format debe ser 'ens' o 'txt'.")
    if backend not in ("process", "thread"):
        raise ValueError("backend debe ser 'process' o 'thread'.")
    if n_workers is None:
        n_workers = max(1, (os.cpu_count() or 2) - 1)

    H = pecg.load_mesh(mesh_path)

    # Casos 1 y 3: igual que la version original
    if not (slow and "v" not in H):
        del H
        return pecg.comp_pecg_function_txt(mesh_path, electrodes_path, experiment_path, slow,
                                           n_digits, start_time_ms, end_time_ms, dt, step,
                                           out_name, plot=plot)

    E = pecg.load_electrodes(electrodes_path)
    out_path = experiment_path
    ens_path = experiment_path + "vm_step"
    samples = pecg._make_samples(start_time_ms, end_time_ms, dt, step)
    n_samples = samples.size
    xyz, tri = H["xyz"], H["tri"]
    n_nodes = xyz.shape[0]

    tri_center = pecg.mesh_faces_center(xyz, tri)
    tri_vol = pecg.mesh_volume(xyz, tri)

    # Operador gradiente (misma cache que pecg.py). Siempre se deja en disco para que
    # los procesos lo carguen por su cuenta en vez de copiarlo por la tuberia.
    gop_cache = os.path.splitext(mesh_path)[0] + "_Gop.npz"
    if "Gop" in H:
        Gop = H["Gop"]
        if not os.path.isfile(gop_cache):
            sp.save_npz(gop_cache, Gop)
    elif os.path.isfile(gop_cache):
        print(f"Cargando Gop desde {gop_cache}")
        Gop = sp.load_npz(gop_cache).tocsr()
    else:
        print("Calculando operador de gradiente (Gop)...")
        Gop = pecg.mesh_gradient(xyz, tri)
        sp.save_npz(gop_cache, Gop)
        print(f"Gop guardado en {gop_cache}")
    del H, xyz, tri

    names = voltage_file_names(ens_path, samples, n_digits, file_format)
    missing = [n for n in names if not os.path.isfile(n)]
    if missing:
        raise FileNotFoundError(f"Faltan {len(missing)} archivos de voltaje. Primero: {missing[0]}")

    chunks = [list(zip(range(i, min(i + chunk_size, n_samples)), names[i:i + chunk_size]))
              for i in range(0, n_samples, chunk_size)]

    print(f"Compute ECG reading Voltages per step IN PARALLEL "
          f"({n_workers} trabajadores, backend={backend}, formato={file_format})")
    t0 = _time.perf_counter()
    pECG = np.zeros((n_samples, 12))

    if backend == "process":
        del Gop                                   # cada proceso lo carga del .npz
        executor = ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker,
                                       initargs=(gop_cache, tri_center, tri_vol, E,
                                                 n_nodes, file_format))
    else:
        _init_worker(Gop, tri_center, tri_vol, E, n_nodes, file_format)
        executor = ThreadPoolExecutor(max_workers=n_workers)

    done = 0
    with executor:
        for idx, P, chunk_names in executor.map(_process_chunk, chunks):
            pECG[idx] = P
            for i, n in zip(idx, chunk_names):
                done += 1
                print(f"Step {i}/{n_samples}: {n}  ({done}/{n_samples})")
    _W.clear()
    print(f"Elapsed time is {_time.perf_counter() - t0:.6f} seconds.")

    # ---- Guardar (y graficar opcionalmente) ----
    time = samples * dt
    if plot:
        pecg.plot_pecg(time, pECG, out_path + out_name + ".png")
    sio.savemat(out_path + out_name + ".mat",
                {"pECG": pECG,
                 "time": time[None, :],
                 "pECGLabels": np.array(pecg.PECG_LABELS, dtype=object)})
    return pECG, time


# Alias con el nombre anterior
comp_pecg_function_parallel = comp_pecg_function_txt_parallel
