"""
mesh_tools.py - Funciones del modelo directo (ForwardJimena.m) para mallas en VTK.

Equivalencias con MATLAB:
    MeshBoundary + MeshTidy      -> boundary_faces
    MeshWireframe / meshEdges     -> unique_edges            (createLineMesh.py, mas rapido)
    meshQuality(W,'length')       -> edge_lengths
    meshFacesCenter, meshQuality  -> tet_centers_volumes     (= computeVolumeCenters.py)
    meshV2F(W, xyzPART, ...)      -> edge_part
    W.triORTHO = W1.triORTHO      -> fibers_to_edges + build_tri_ortho (fibers_to_lines.py, los 3 vectores juntos)
    ciclo de W.triT               -> edge_travel_times       (vectorizado)
    closestPoint                  -> closest_nodes           (k-d tree en paralelo)
    distanceToRoots               -> distance_to_roots       (Dijkstra multi-fuente, una sola pasada)
    meshGradient + computePECG    -> lead_field + step_pecg  (sin construir H.Gop)

Convenciones:
    * Indices en base 0. Coordenadas internas en cm y tiempos en ms (como en MATLAB).
    * triORTHO tiene forma (n_aristas, 3, 3) y triORTHO[i, :, k] es el vector k:
      k = 0 fibra, 1 sheet, 2 normal (verificado contra el bidominio de HeartDTI003_coarse).
"""

import os
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

UNIT_TO_CM = {"cm": 1.0, "mm": 0.1, "um": 1e-4}
ELECTRODE_ORDER = ["LA", "RA", "LL", "RL", "V1", "V2", "V3", "V4", "V5", "V6"]
PECG_LABELS = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]

# Electrodos de ForwardJimena.m (cm), orden LA RA LL RL V1..V6
DEFAULT_ELECTRODES_CM = np.array([
    [14.41309000, -3.80047600, 13.59785000],
    [-15.74411000, -4.34325800, 14.09159000],
    [12.14477000, -9.14008000, -25.43759000],
    [-11.02025000, -12.03128000, -24.49993000],
    [-1.78257000, -14.36168000, -2.99636400],
    [0.83096220, -14.26329000, -3.32246100],
    [4.47476800, -14.48092000, -5.08418200],
    [7.88471500, -13.67258000, -7.50228200],
    [13.47446000, -8.68600900, -6.12646600],
    [15.52410000, -0.24334610, -3.30821600],
])

# Aristas locales de un tetraedro y caras con la orientacion de MeshBoundary.m
_TET_EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
_TET_FACES = np.array([[1, 2, 3], [3, 2, 0], [0, 1, 3], [0, 2, 1]])


class Timer:
    """Imprime cuanto tarda cada paso."""

    def __init__(self, verbose=True):
        self.verbose = verbose
        self.t0 = time.perf_counter()

    def __call__(self, msg):
        if self.verbose:
            print(f"[{time.perf_counter() - self.t0:8.1f} s] {msg}", flush=True)


# =============================================================================
# Lectura
# =============================================================================
def read_tet_mesh(path):
    """Lee una malla VTK/VTU con pyvista. Devuelve (grid, xyz, tri) solo con los tetraedros."""
    import pyvista as pv

    grid = pv.read(path)
    if not isinstance(grid, pv.UnstructuredGrid):
        grid = grid.cast_to_unstructured_grid()
    cells = grid.cells_dict
    tet_key = int(pv.CellType.TETRA)
    if tet_key not in cells:
        raise ValueError(f"{path} no tiene tetraedros (tipos de celda: {sorted(cells)}).")
    if len(cells) > 1:
        print(f"Aviso: la malla tiene otros tipos de celda {sorted(set(cells) - {tet_key})}; solo se usan los tetraedros.")
    tri = np.ascontiguousarray(cells[tet_key], dtype=np.int64)
    xyz = np.asarray(grid.points, dtype=np.float64)
    return grid, xyz, tri


def get_point_array(grid, name, n_comp=None):
    if name not in grid.point_data:
        raise KeyError(f"No existe el point_data '{name}'. Disponibles: {list(grid.point_data.keys())}")
    a = np.asarray(grid.point_data[name], dtype=np.float64)
    if n_comp is not None and (a.ndim != 2 or a.shape[1] != n_comp):
        raise ValueError(f"'{name}' deberia tener {n_comp} componentes y tiene forma {a.shape}.")
    return a


def read_points_txt(path, n_cols=3):
    """Lee un .txt de puntos (una fila por punto). Acepta espacios, tabs, comas o ';' y comentarios '#'."""
    rows = []
    with open(path, encoding="utf-8-sig") as f:
        for line in f:
            line = line.split("#")[0].replace(",", " ").replace(";", " ").strip()
            if not line:
                continue
            try:
                vals = [float(x) for x in line.split()]
            except ValueError:
                continue                                    # encabezados de texto
            if len(vals) != n_cols:
                raise ValueError(f"{path}: se esperaban {n_cols} columnas y hay {len(vals)}: '{line}'")
            rows.append(vals)
    if not rows:
        raise ValueError(f"{path} no tiene puntos.")
    return np.array(rows, dtype=np.float64)


# =============================================================================
# Geometria
# =============================================================================
def unique_edges(tri, n_nodes):
    """Aristas unicas (a < b), ordenadas como unique(sort(E,2),'rows') de MATLAB."""
    keys = np.empty(6 * tri.shape[0], dtype=np.int64)
    m = tri.shape[0]
    for k, (i, j) in enumerate(_TET_EDGES):
        a, b = tri[:, i], tri[:, j]
        keys[k * m:(k + 1) * m] = np.minimum(a, b) * n_nodes + np.maximum(a, b)
    keys = np.unique(keys)
    return np.column_stack(np.divmod(keys, n_nodes))


def edge_lengths(xyz, edges):
    return np.linalg.norm(xyz[edges[:, 1]] - xyz[edges[:, 0]], axis=1)


def boundary_faces(tri, n_nodes):
    """
    Triangulos de la superficie (caras que pertenecen a un solo tetraedro), con la
    orientacion de MeshBoundary.m. Los indices se refieren a los nodos de la malla
    completa (a diferencia de MeshTidy, que los renumera).
    """
    F = np.concatenate([tri[:, f] for f in _TET_FACES])
    S = np.sort(F, axis=1)
    k1 = S[:, 0] * n_nodes + S[:, 1]
    k2 = S[:, 2]
    del S
    order = np.lexsort((k2, k1))
    k1, k2 = k1[order], k2[order]
    same = (k1[1:] == k1[:-1]) & (k2[1:] == k2[:-1])
    dup = np.zeros(order.size, dtype=bool)
    dup[1:] |= same
    dup[:-1] |= same
    return F[np.sort(order[~dup])]


def tet_centers_volumes(xyz, tri, chunk=2_000_000):
    """Centros (media de los 4 nodos) y volumenes |det|/6, como computeVolumeCenters.py."""
    n = tri.shape[0]
    centers = np.empty((n, 3))
    vols = np.empty(n)
    for s in range(0, n, chunk):
        P = xyz[tri[s:s + chunk]]
        centers[s:s + chunk] = P.mean(axis=1)
        vols[s:s + chunk] = np.abs(np.linalg.det(P[:, 1:] - P[:, :1])) / 6.0
    return centers, vols


def edge_part(part, edges):
    """meshV2F(W, W.xyzPART, @(v) all(v == v(1))*v(1)): la etiqueta si ambos nodos coinciden, si no 0."""
    p0, p1 = part[edges[:, 0]], part[edges[:, 1]]
    return np.where(p0 == p1, p0, 0)


# =============================================================================
# Fibras
# =============================================================================
def check_orthonormal(f, s, n, tol=1e-3, where="puntos"):
    """Revisa que (f, s, n) sean ortonormales en cada punto. Imprime un resumen y devuelve la mascara de fallas."""
    nf, ns, nn = (np.linalg.norm(v, axis=1) for v in (f, s, n))
    zero = (nf < 1e-12) | (ns < 1e-12) | (nn < 1e-12)
    dev_norm = np.max(np.abs(np.column_stack([nf, ns, nn]) - 1), axis=1)
    dots = np.column_stack([np.einsum("ij,ij->i", f, s), np.einsum("ij,ij->i", f, n),
                            np.einsum("ij,ij->i", s, n)])
    dev_dot = np.max(np.abs(dots), axis=1)
    bad = (dev_norm > tol) | (dev_dot > tol) | zero
    total = f.shape[0]
    if not bad.any():
        print(f"Fibras OK: los 3 vectores son ortonormales en los {total:,} {where} "
              f"(max |norma-1| = {dev_norm.max():.1e}, max |producto punto| = {dev_dot.max():.1e}).")
    else:
        print(f"ATENCION: los vectores de fibra NO son ortonormales en {bad.sum():,} de {total:,} {where} "
              f"({100 * bad.mean():.2f} %).")
        print(f"    max |norma - 1| = {dev_norm.max():.3e}   max |producto punto| = {dev_dot.max():.3e}   "
              f"(tolerancia {tol:g})")
        if zero.any():
            print(f"    {zero.sum():,} {where} tienen algun vector nulo: sus aristas tendrian tiempo 0 "
                  f"(conduccion instantanea).")
        print("    Usa --orthonormalize para corregirlos con Gram-Schmidt.")
    return bad


def orthonormalize(f, s, n):
    """Gram-Schmidt: f se normaliza, s se hace perpendicular a f, n = f x s (con el signo del n original)."""
    def unit(v):
        nv = np.linalg.norm(v, axis=1, keepdims=True)
        return np.divide(v, nv, out=np.zeros_like(v), where=nv > 1e-12)
    f = unit(f)
    s = unit(s - np.einsum("ij,ij->i", s, f)[:, None] * f)
    nn = np.cross(f, s)
    flip = np.einsum("ij,ij->i", nn, n) < 0
    nn[flip] *= -1
    return f, s, nn


def fibers_to_edges(xyz, edges, f, s, n, mode="nearest", n_workers=-1):
    """
    Vectores de fibra por arista. Devuelve (fe, se, ne, dist).

    mode="nearest" : fibers_to_lines.py para los 3 vectores a la vez. El centro de cada arista
                     toma los vectores del punto mas cercano (k-d tree consultado en paralelo).
                     Usa xyz en las unidades ORIGINALES del archivo para dar el mismo resultado
                     que fibers_to_lines.py: el centro suele estar a la misma distancia de los dos
                     extremos y el desempate depende del redondeo.
    mode="mean"    : promedio de los vectores de los dos extremos (alineando el signo, porque una
                     fibra y su opuesta son la misma direccion) y Gram-Schmidt. No depende del
                     redondeo. dist es None.
    """
    a, b = edges[:, 0], edges[:, 1]
    if mode == "nearest":
        centers = 0.5 * (xyz[a] + xyz[b])
        dist, idx = cKDTree(xyz).query(centers, workers=n_workers)
        return f[idx], s[idx], n[idx], dist
    if mode != "mean":
        raise ValueError("mode debe ser 'nearest' o 'mean'")

    def avg(v):
        sign = np.sign(np.einsum("ij,ij->i", v[a], v[b]))
        sign[sign == 0] = 1
        return v[a] + sign[:, None] * v[b]
    fe, se, ne = orthonormalize(avg(f), avg(s), avg(n))
    return fe, se, ne, None


def build_tri_ortho(fe, se, ne):
    """triORTHO[i, :, k] = vector k (0 fibra, 1 sheet, 2 normal) de la arista i."""
    return np.stack([fe, se, ne], axis=2)


def edge_travel_times(xyz, edges, lengths, on_endo, fe, se, ne, vel_endo, vel2, chunk=5_000_000):
    """
    Tiempo de cada arista (W.triT):
        endocardio : longitud / vel_endo
        resto      : sqrt( v' D inv(VEL) D' v ),  D = [fibra sheet normal] en columnas, VEL = diag(vel2)
    Vectorizado por bloques (equivale al ciclo for de ForwardJimena.m).
    """
    inv_vel2 = 1.0 / np.asarray(vel2, dtype=np.float64)
    T = np.empty(edges.shape[0])
    for a in range(0, edges.shape[0], chunk):
        sl = slice(a, a + chunk)
        e = edges[sl]
        v = xyz[e[:, 1]] - xyz[e[:, 0]]
        proj = np.column_stack([np.einsum("ij,ij->i", vec[sl], v) for vec in (fe, se, ne)])   # D' v
        T[sl] = np.sqrt((proj ** 2) @ inv_vel2)
    T[on_endo] = lengths[on_endo] / vel_endo
    return T


# =============================================================================
# Grafo
# =============================================================================
def closest_nodes(points_xyz, queries, n_workers=-1):
    d, i = cKDTree(points_xyz).query(np.atleast_2d(queries), workers=n_workers)
    return i, d


def distance_to_roots(edges, weights, roots, n_nodes):
    """Dijkstra no dirigido desde todas las raices a la vez (minimo sobre raices)."""
    G = sp.csr_matrix((weights, (edges[:, 1], edges[:, 0])), shape=(n_nodes, n_nodes))
    return dijkstra(G, directed=False, indices=np.asarray(roots), min_only=True)


# =============================================================================
# Pseudo-ECG
# =============================================================================
def _lead_field_worker(xyz, tri, chunks, E, n_nodes):
    """Acumula L (n_nodos x n_electrodos) para un grupo de bloques de tetraedros."""
    nE = E.shape[0]
    L = np.zeros((n_nodes, nE))
    n_bad = 0
    for s, t in chunks:
        T4 = tri[s:t]
        P = xyz[T4]
        M = P[:, 1:] - P[:, :1]                                   # filas: P2-P1, P3-P1, P4-P1
        det = np.linalg.det(M)
        scale = np.abs(M).max(axis=(1, 2)) ** 3
        ok = np.abs(det) > 1e-12 * scale
        iM = np.zeros_like(M)
        iM[ok] = np.linalg.inv(M[ok])                             # gradiente = iM @ [V2-V1, V3-V1, V4-V1]
        n_bad += int((~ok).sum())
        center = P.mean(axis=1)
        vol = np.abs(det) / 6.0
        for e in range(nE):
            if e == 3:                                            # RL no se usa
                continue
            r = center - E[e]
            K = r * (vol / np.einsum("ij,ij->i", r, r) ** 1.5)[:, None]
            w = np.einsum("mc,mca->ma", K, iM)                    # peso de V2-V1, V3-V1, V4-V1
            nodes = np.concatenate([T4[:, 1], T4[:, 2], T4[:, 3], T4[:, 0]])
            vals = np.concatenate([w[:, 0], w[:, 1], w[:, 2], -w.sum(axis=1)])
            L[:, e] += np.bincount(nodes, weights=vals, minlength=n_nodes)
    return L, n_bad


def lead_field(xyz, tri, E, n_workers=4, chunk=500_000):
    """
    Campo de derivacion: BSP(t, e) = V(t) . L[:, e] para cualquier voltaje nodal V.
    Es exactamente computePECG(H.Gop * V) pero sin formar H.Gop, y en paralelo por bloques
    de tetraedros (un acumulador por hilo).
    """
    n_nodes = xyz.shape[0]
    blocks = [(s, min(s + chunk, tri.shape[0])) for s in range(0, tri.shape[0], chunk)]
    n_workers = max(1, min(n_workers, len(blocks)))
    groups = [blocks[i::n_workers] for i in range(n_workers)]
    with ThreadPoolExecutor(max_workers=n_workers) as ex:
        results = list(ex.map(lambda g: _lead_field_worker(xyz, tri, g, E, n_nodes), groups))
    L = sum(r[0] for r in results)
    n_bad = sum(r[1] for r in results)
    if n_bad:
        print(f"Aviso: {n_bad} tetraedros degenerados (volumen ~0); su gradiente se toma como 0.")
    return L


def bsp_to_pecg(BSP):
    """Parte final de computePECG: de potenciales de electrodo (nt x 10) a 12 derivaciones."""
    BSP = np.array(BSP, dtype=np.float64)
    BSP[:, 3] = np.nan
    I = BSP[:, 0] - BSP[:, 1]
    II = BSP[:, 2] - BSP[:, 1]
    III = BSP[:, 2] - BSP[:, 0]
    BSP = BSP - BSP[:, :3].mean(axis=1, keepdims=True)           # terminal central de Wilson
    return np.column_stack([I, II, III, 1.5 * BSP[:, 1], 1.5 * BSP[:, 0], 1.5 * BSP[:, 2],
                            BSP[:, 4], BSP[:, 5], BSP[:, 6], BSP[:, 7], BSP[:, 8], BSP[:, 9]])


def step_pecg(L, D, T, v_rest=-87.0, v_active=30.0):
    """
    pECG para el voltaje escalon de ForwardJimena: V = v_active donde D < T, v_rest en el resto.
    Como BSP es lineal en V, se calcula para todos los tiempos con una suma acumulada:
    O(n_nodos log n_nodos) en total, en lugar de un producto por cada instante.
    """
    finite = np.isfinite(D)
    Df, Lf = D[finite], L[finite]
    order = np.argsort(Df, kind="stable")
    Ds = Df[order]
    cumL = np.vstack([np.zeros((1, L.shape[1])), np.cumsum(Lf[order], axis=0)])
    count = np.searchsorted(Ds, T, side="left")                  # numero de nodos con D < T
    BSP = v_rest * L.sum(axis=0) + (v_active - v_rest) * cumL[count]
    return bsp_to_pecg(BSP)


# =============================================================================
# Salidas
# =============================================================================
def lines_grid(xyz_out, edges, cell_data):
    import pyvista as pv
    g = pv.UnstructuredGrid({pv.CellType.LINE: edges}, xyz_out)
    for k, v in cell_data.items():
        g.cell_data[k] = v
    return g


def surface_polydata(xyz, faces):
    import pyvista as pv
    return pv.PolyData.from_regular_faces(xyz, faces)


def default_n_workers():
    return max(1, min(8, os.cpu_count() or 1))
