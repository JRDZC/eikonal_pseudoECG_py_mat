''''Create mesh to use as input for the Dijsktra graph method. Transform to line elements
'''



import os  
import argparse
import numpy as np
import vtk
from vtk.util import numpy_support  # type: ignore
import time
import matplotlib.pyplot as plt
import seaborn as sns
import pyvista as pv
import math
import meshio
import itertools


def main():

    parser = argparse.ArgumentParser(description="Options")
    parser.add_argument('--data_path',  type=str, required=True, help='path to data')
    parser.add_argument('--unit_mesh',    type=str, required=True)
    # parser.add_argument('--save',action='store_true',  help='save histogram with edgelengths')
    args = parser.parse_args()

    ht=os.path.split(args.data_path)
    meshName=ht[1].split(".vtk")[0]

    mesh = meshio.read(args.data_path)

    if args.unit_mesh=="cm":
        mesh.points = mesh.points * 10
    elif args.unit_mesh=="mm":
        pass
    elif args.unit_mesh=="um":
        mesh.points = mesh.points / 1000
    else: raise ValueError("Only units in cm, mm or um are supported")
    
    cells=mesh.cells_dict['tetra']
    coords=mesh.points

    num_pts=np.arange(np.shape(cells)[1])

    comb_pos=np.array(list(itertools.combinations(num_pts, 2)))
    
    local_edges = np.array(
        [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]], dtype=int
    )

    # 5. Expand local combinations to all tetrahedra -> shape (N_tets * 6, 2)
    all_edges = cells[:, local_edges].reshape(-1, 2)

    # 6. Sort point indices per edge so (A, B) and (B, A) are identified as the same edge
    all_edges.sort(axis=1)

    # 7. Extract unique edges (referencing original point IDs)
    original_edges = np.unique(all_edges, axis=0)  # Shape: (N_unique_edges, 2)

    
    all_edges=None

    # 8. Compute Euclidean lengths directly from original coordinates
    p0_coords = coords[original_edges[:, 0]]  # Start point 3D coords
    p1_coords = coords[original_edges[:, 1]]  # End point 3D coords

    lengths = np.linalg.norm(p1_coords - p0_coords, axis=1)  # Shape: (N_unique_edges,)

    # 1. Define cell connectivity as a tuple list: [("cell_type", connectivity_array)]
    cells = [("line", original_edges)]

    # 2. Define cell data mapping key -> list of 1D arrays aligned with cell blocks
    cell_data = {"LENGTH0": [lengths]}

    # 3. Create Mesh object
    mesh_w = meshio.Mesh(
        points=coords,
        cells=cells,
        cell_data=cell_data,
    )

    mesh_w.write(os.path.join(ht[0], "{}_lines_mm.vtk".format(meshName)))

    print("Mesh written successfully with meshio!")


if __name__ == '__main__':
    start = time.time()
    main()
    print("Total time was {} s".format(time.time() - start))