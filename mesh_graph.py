"""
mesh_graph.py - Traduccion de ClosestElement.m y distanceToRoots*.m

Convenciones: todos los indices de nodos son base 0 (en MATLAB eran base 1).
"""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree


def vec(x):
    """vec.m: x(:) de MATLAB (orden por columnas)."""
    return np.asarray(x).ravel(order="F")


# =============================================================================
# ClosestElement.m
# =============================================================================
def closest_element(M, P, distance=False):
    """
    Para cada punto de P (n x 3) busca el nodo mas cercano de la malla M.

    Devuelve (eid, xyz, d): indice del nodo mas cercano (base 0), sus coordenadas
    y la distancia. Si distance=True devuelve solo d (como DISTANCE=true en MATLAB).

    Solo esta implementado el caso de nube de puntos (M sin 'tri' o con 'tri' de 1 columna),
    que es el que usa ForwardJimena. Los casos de triangulos y segmentos dependian de
    vtkClosestElement / ClosestSegment, que no venian en los archivos.
    """
    P = np.atleast_2d(np.asarray(P, dtype=np.float64))

    if isinstance(M, dict) and "xyz" in M:
        tri = M.get("tri")
        if tri is None or np.asarray(tri).shape[1] == 1:
            xyz = np.asarray(M["xyz"], dtype=np.float64)
            d, eid = cKDTree(xyz).query(P, k=1)
            if distance:
                return d
            return eid, xyz[eid], d
        ncols = np.asarray(tri).shape[1]
        if ncols == 3:
            raise NotImplementedError("Caso de triangulos: requiere vtkClosestElement (no proporcionado).")
        if ncols == 2:
            raise NotImplementedError("Caso de segmentos: requiere ClosestSegment.m (no proporcionado).")
    raise NotImplementedError("Tipo de entrada no soportado (polilinea: requiere ClosestSegment.m).")


# =============================================================================
# distanceToRoots.m / distanceToRoots_JRC.m / distanceToRoots_JRC_b.m
# =============================================================================
def _undirected_graph(edges, weights, n):
    """
    Grafo no dirigido equivalente a graph(e(:,1), e(:,2), el) de MATLAB.
    Si hay aristas repetidas entre el mismo par de nodos, se queda la de menor peso
    (que es lo que usa el camino mas corto en un multigrafo).
    """
    edges = np.asarray(edges, dtype=np.int64)
    w = np.asarray(weights, dtype=np.float64).ravel()
    if np.isnan(w).any():
        raise ValueError("Hay pesos NaN en las aristas (revisa triT).")
    if (w < 0).any():
        raise ValueError("Dijkstra no admite pesos negativos.")

    i = np.minimum(edges[:, 0], edges[:, 1])
    j = np.maximum(edges[:, 0], edges[:, 1])
    no_loop = i != j
    i, j, w = i[no_loop], j[no_loop], w[no_loop]

    order = np.lexsort((w, j, i))           # por (i, j) y, dentro, por peso ascendente
    i, j, w = i[order], j[order], w[order]
    keep = np.ones(i.size, dtype=bool)
    keep[1:] = (i[1:] != i[:-1]) | (j[1:] != j[:-1])

    # Ojo: SciPy trata los ceros explicitos como aristas de peso 0 (igual que MATLAB)
    return sp.csr_matrix((w[keep], (i[keep], j[keep])), shape=(n, n))


def distance_to_roots(WA, roots, n_nodes=None):
    """
    Distancia (tiempo de activacion) minima de cada nodo a cualquiera de las raices.

    WA puede ser:
      * una tupla/lista (edges, weights): edges (nE x 2, base 0) y weights (nE),
        equivalente a { W.tri , W.triT } en MATLAB;
      * una matriz dispersa de adyacencia (se usa su triangulo inferior, como hacia
        graphshortestpath con 'Directed', false).

    n_nodes: numero de nodos; por defecto max(edges)+1, como en MATLAB (max(e(:))).
    Nodos inalcanzables quedan en inf.
    """
    roots = np.atleast_1d(np.asarray(roots, dtype=np.int64)).ravel()

    if isinstance(WA, (tuple, list)):
        edges, weights = WA
        edges = np.asarray(edges, dtype=np.int64)
        n = int(edges.max()) + 1 if n_nodes is None else int(n_nodes)
        G = _undirected_graph(edges, weights, n)
    elif sp.issparse(WA):
        G = sp.tril(WA, k=-1).tocsr()
    elif isinstance(WA, dict):
        raise NotImplementedError("Entrada tipo malla: requiere meshEdges.m (no proporcionado).")
    else:
        raise ValueError("invalid input")

    # Dijkstra multi-fuente: equivale a d = min(d, dist_desde_cada_raiz)
    return dijkstra(G, directed=False, indices=roots, min_only=True)


# Las tres versiones de MATLAB calculan lo mismo; se dejan como alias.
distance_to_roots_jrc = distance_to_roots
distance_to_roots_jrc_b = distance_to_roots
