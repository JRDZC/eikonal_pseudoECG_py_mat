"""
forward_jimena.py - Traduccion de ForwardJimena.m

Modelo directo: tiempos de activacion por grafo (Dijkstra desde nodos raiz) ->
potencial transmembrana tipo escalon -> pseudo-ECG de 12 derivaciones.

Necesita en la misma carpeta: pecg.py, mesh_graph.py, vtk_io.py
"""

import os
import sys

import numpy as np
import scipy.sparse as sp
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from pecg import (load_mat, mesh_faces_center, mesh_volume, mesh_gradient,
                  apply_gradient, compute_pecg, plot_pecg)
from mesh_graph import closest_element, distance_to_roots
from vtk_io import write_vtk

# Carpeta donde estan las mallas (cambia solo esta linea si se mueve)
CARPETA = r"C:\Users\fco_m\OneDrive\Documentos\Matlab_cambio\Mallas_cardiacas"

MESH_FILE = os.path.join(CARPETA, "HeartDTI003_coarse.mat")
REF_ECG_FILE = os.path.join(CARPETA, "V03_in_V03.mat")     # opcional: pseudo-ECG del bidominio
VTK_OUT = os.path.join(CARPETA, "OriginalMesh_HeartDTI003_coarse.vtk")

# Nodos raiz en la malla tetraedrica gruesa (cm): 4 del VI y 3 del VD
ROOTS_XYZ = np.array([[5.9937, -4.4453, -1.9672],
                      [5.8995, -5.4886, -8.3225],
                      [3.6029, -5.4119, -8.1615],
                      [4.0905, -9.5697, -5.1719],
                      [0.8769, -11.1474, -4.6612],
                      [-2.4628, -10.0638, -7.9278],
                      [2.8824, -9.4293, -6.7404]])

VEL_ON_ENDO = 0.179                        # velocidad en el endocardio
VEL = np.diag(np.array([4, 1, 0.5]) / 1000)  # velocidades (fibra, lamina, normal) en el resto

# Electrodos: LA RA LL RL V1..V6
ELECTRODES = np.array([
    [14.41309000, -3.80047600, 13.59785000],    # LA
    [-15.74411000, -4.34325800, 14.09159000],   # RA
    [12.14477000, -9.14008000, -25.43759000],   # LL
    [-11.02025000, -12.03128000, -24.49993000], # RL
    [-1.78257000, -14.36168000, -2.99636400],   # V1
    [0.83096220, -14.26329000, -3.32246100],    # V2
    [4.47476800, -14.48092000, -5.08418200],    # V3
    [7.88471500, -13.67258000, -7.50228200],    # V4
    [13.47446000, -8.68600900, -6.12646600],    # V5
    [15.52410000, -0.24334610, -3.30821600],    # V6
])

N_TIMES = 50
V_REST, V_ACTIVE = -87.0, 30.0


def load_heart(path):
    """load HeartDTI003_coarse.mat -> (H, W) como dicts, con indices en base 0."""
    data = load_mat(path)
    H, W = dict(data["H"]), dict(data["W"])

    H["xyz"] = np.asarray(H["xyz"], dtype=np.float64)
    for key in ("tri", "face"):
        if key in H:
            H[key] = np.asarray(H[key]).astype(np.int64) - 1
    for key in ("xyzPART", "xyzAT"):
        if key in H:
            H[key] = np.asarray(H[key], dtype=np.float64).ravel()
    if "Gop" in H and sp.issparse(H["Gop"]):
        H["Gop"] = sp.csr_matrix(H["Gop"])

    W["xyz"] = np.asarray(W["xyz"], dtype=np.float64)
    W["tri"] = np.asarray(W["tri"]).astype(np.int64) - 1
    W["triLENGTH0"] = np.asarray(W["triLENGTH0"], dtype=np.float64).ravel()
    W["trionENDO"] = np.asarray(W["trionENDO"]).ravel().astype(bool)
    W["triORTHO"] = np.asarray(W["triORTHO"], dtype=np.float64)   # (nAristas, 3, 3)
    return H, W


def edge_travel_times(W):
    """Tiempo de recorrido de cada arista del grafo W (W.triT en MATLAB)."""
    triT = np.full(W["triLENGTH0"].shape, np.nan)
    endo = W["trionENDO"]
    triT[endo] = W["triLENGTH0"][endo] / VEL_ON_ENDO

    # Resto del miocardio: sqrt( v' * D * inv(VEL) * D' * v ), vectorizado
    iVEL = np.linalg.inv(VEL)
    idx = np.flatnonzero(np.isnan(triT))
    v = W["xyz"][W["tri"][idx, 1]] - W["xyz"][W["tri"][idx, 0]]
    Dtv = np.einsum("kba,kb->ka", W["triORTHO"][idx], v)          # D' * v
    triT[idx] = np.sqrt(np.einsum("ka,ab,kb->k", Dtv, iVEL, Dtv))
    return triT


def plot_surface(ax, xyz, faces, values, title):
    """Equivalente aproximado a patch(... 'facecolor','interp') de MATLAB."""
    face_vals = values[faces].mean(axis=1)
    norm = plt.Normalize(np.nanmin(face_vals), np.nanmax(face_vals))
    poly = Poly3DCollection(xyz[faces], facecolors=plt.cm.viridis(norm(face_vals)), edgecolor="none")
    ax.add_collection3d(poly)
    ax.set_xlim(xyz[:, 0].min(), xyz[:, 0].max())
    ax.set_ylim(xyz[:, 1].min(), xyz[:, 1].max())
    ax.set_zlim(xyz[:, 2].min(), xyz[:, 2].max())
    ax.set_box_aspect(np.ptp(xyz, axis=0))                          # axis equal
    ax.set_title(title)
    plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="viridis"), ax=ax, shrink=0.6)


def _revisar_rutas():
    if not os.path.isfile(MESH_FILE):
        print("No encontre:")
        print("   ", MESH_FILE)
        carpeta = os.path.dirname(MESH_FILE)
        if os.path.isdir(carpeta):
            print(f"\nContenido de {carpeta}:")
            for f in sorted(os.listdir(carpeta)):
                print("   ", f)
        else:
            print(f"\nLa carpeta {carpeta} no existe.")
        sys.exit(1)
    if not os.path.isfile(REF_ECG_FILE):
        print(f"Aviso: no encontre {REF_ECG_FILE}; se omite la comparacion de ECG.")


def main(show_electrodes=False):
    _revisar_rutas()

    # %% Cargar mallas
    H, W = load_heart(MESH_FILE)

    part = H["xyzPART"]
    on_endo = (part == 2) | (part == 3)
    H["onENDO"] = H["xyz"][on_endo]
    H["onENDOids"] = np.flatnonzero(on_endo)

    # %% Nodos raiz sobre el endocardio
    roots_id = H["onENDOids"][closest_element({"xyz": H["onENDO"]}, ROOTS_XYZ)[0]]

    # %% Tiempos por arista y tiempos de activacion
    W["triT"] = edge_travel_times(W)
    H["xyzD"] = distance_to_roots((W["tri"], W["triT"]), roots_id)

    # %% Comparacion con datos del bidominio (solo si el .mat trae xyzAT)
    has_ref_at = "xyzAT" in H
    if has_ref_at:
        plt.figure()
        plt.hist(H["xyzD"] - (H["xyzAT"] - 1), 50)
        plt.title("xyzD - (xyzAT - 1)")
    else:
        print("Aviso: H no trae xyzAT; se omite la comparacion de tiempos de activacion.")

    # %% Mapas de AT
    if "face" in H:
        if has_ref_at:
            fig = plt.figure(figsize=(12, 5))
            plot_surface(fig.add_subplot(121, projection="3d"), H["xyz"], H["face"], H["xyzAT"] - 1, "AT map")
            plot_surface(fig.add_subplot(122, projection="3d"), H["xyz"], H["face"], H["xyzD"], "AT map graph model")
        else:
            fig = plt.figure(figsize=(6, 5))
            plot_surface(fig.add_subplot(111, projection="3d"), H["xyz"], H["face"], H["xyzD"], "AT map graph model")

    if show_electrodes:
        fig = plt.figure()
        ax = fig.add_subplot(projection="3d")
        ax.add_collection3d(Poly3DCollection(H["xyz"][H["face"]], facecolors="r", edgecolor="none"))
        ax.scatter(*ELECTRODES.T, c="k", s=30)
        ax.set_box_aspect(np.ptp(np.vstack([H["xyz"], ELECTRODES]), axis=0))

    # H.Gop: operador gradiente, H.triCENTER: centros, H.triVOL: volumenes
    # (se calculan si no vienen en el .mat)
    if "Gop" not in H:
        H["Gop"] = mesh_gradient(H["xyz"], H["tri"])
    if "triCENTER" not in H:
        H["triCENTER"] = mesh_faces_center(H["xyz"], H["tri"])
    if "triVOL" not in H:
        H["triVOL"] = mesh_volume(H["xyz"], H["tri"])
    tri_center = np.asarray(H["triCENTER"], dtype=np.float64).reshape(-1, 3)
    tri_vol = np.asarray(H["triVOL"], dtype=np.float64).ravel()
    nT = H["tri"].shape[0]

    # %% Funcion escalon por nodo que se enciende en el tiempo H.xyzD
    T = np.linspace(0, H["xyzD"].max(), N_TIMES)
    pECG = np.zeros((T.size, 12))
    for t, Tt in enumerate(T):
        print(t + 1)
        H["xyzV"] = np.full(H["xyz"].shape[0], V_REST)
        H["xyzV"][H["xyzD"] < Tt] = V_ACTIVE
        H["triG"] = apply_gradient(H["Gop"], H["xyzV"], nT)
        pECG[t] = compute_pecg(tri_center, tri_vol, H["triG"], ELECTRODES)[0]

    # %% Comparacion con el pseudo-ECG del bidominio (si existe el archivo)
    if os.path.isfile(REF_ECG_FILE):
        ref = {k: np.asarray(v, dtype=np.float64).ravel() for k, v in load_mat(REF_ECG_FILE).items()
               if isinstance(v, np.ndarray)}
        # (columna de pECG, derivacion de referencia, normalizar con max o min)
        panels = [(0, "I", np.max), (1, "II", np.max), (6, "V1", np.min), (7, "V2", np.max),
                  (8, "V3", np.max), (9, "V4", np.max), (10, "V5", np.max), (11, "V6", np.max)]
        fig, axes = plt.subplots(1, 8, figsize=(20, 3))
        for ax, (col, name, f) in zip(axes, panels):
            r = ref[name]
            ax.plot(T, pECG[:, col])
            # Igual que el original: la referencia se grafica contra su indice de muestra (1..N)
            ax.plot(np.arange(1, r.size + 1), r / f(r) * f(pECG[:, col]), "r")
            ax.set_title(name)
        fig.tight_layout()
    else:
        # Sin referencia: se grafican las 12 derivaciones del modelo
        plot_pecg(T, pECG)

    # %% Para visualizar H en Paraview
    H.setdefault("celltype", 10)   # tetraedros (write_VTK lo exige para UNSTRUCTURED_GRID)
    write_vtk(H, VTK_OUT, "binary")

    plt.show()
    return H, W, pECG, T


if __name__ == "__main__":
    main()
