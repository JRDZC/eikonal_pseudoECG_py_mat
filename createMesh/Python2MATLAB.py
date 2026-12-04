'''
Transform meshes from vtk to use in matlab
'''
import meshio
import argparse
import os
import numpy as np
# import djutils as ut
import time
import matplotlib.pyplot as plt



from tqdm import tqdm
# import h5py
import hdf5storage
import copy
import scipy.io as sio


import numpy as np
import pyvista as pv

TO_MM = {"cm": 10.0, "mm": 1.0, "um": 1e-3}
TO_CM = {"cm": 1.0, "mm": 0.1, "um": 1e-4}

def main():
    parser = argparse.ArgumentParser(description="Options")
    parser.add_argument('--file_path_layers',        type=str, required=True)
    parser.add_argument('--file_path_lineElements',        type=str, required=True)
    parser.add_argument('--unit_mesh_fibers',            type=str, required=True)
    parser.add_argument('--unit_mesh_lines',            type=str, required=True)

    parser.add_argument('--cellType',        type=str, default="tetra")
    parser.add_argument('--outFolder',       type=str, required=True)
    parser.add_argument('--outAddName',       type=str, required=True)
    parser.add_argument('--elemData',       type=str, required=False, help="Filed where the labels to be added to the elems are")
    
    #you can add the fec layer but if your are reading the label from point data, there are some labels with the fec already. 
    
    args = parser.parse_args()

    # --file_path_layers         #Complete path to the mesh with the fibers and pacing sites
    # --unit_mesh_fibers              #Units of the mesh.  cm, mm or um
    # --cellType          #Cell type. Default value is tetra 
    # --stimPointData     #Name of the field with the Points where the stimuli will start. Right now only add 1 stimulus
    # --fibersPointData   #Point data for fiber orientation
    # --outFolder         #Path for results
    #--elemData           #Data in points to be included as element tags in the .elem file

    
    

    #Open mesh with fibers, mesh in mm
    mesh = meshio.read(args.file_path_layers)
    if not os.path.isdir(args.outFolder): os.mkdir(args.outFolder)


    mesh.points = mesh.points * TO_CM[args.unit_mesh_fibers]


    #Open mesh with line elements, the fibers and labels will be added here
    # meshLine = meshio.read(args.file_path_lineElements)
    meshLine = pv.read(args.file_path_lineElements)


    ht=os.path.split(args.file_path_lineElements)
    fileName2Use=str(ht[1]).split(".vtk")[0]
    meshName=ht[1].split(".")[0]


    meshLine.points = meshLine.points * TO_CM[args.unit_mesh_lines]


    if args.unit_mesh_lines=="cm":
        newNameMesh=os.path.join(ht[0],fileName2Use)
    else: 
        newNameMesh=os.path.join(ht[0],fileName2Use)
    
    #
    fieldsPointsLine = list(meshLine.point_data.keys())
    fieldsCellsLine = list(meshLine.cell_data.keys())

    fieldsPointsTet = list(mesh.point_data.keys())
    fieldsCellsTet = list(mesh.cell_data.keys())


    H = { 'xyz': mesh.points, 'tri': mesh.cells_dict["tetra"]+1, 'celltype': np.int64(10)}

    W = { 'xyz': np.asarray(meshLine.points), 'tri': np.asarray(meshLine.cells_dict[3]+1), 'celltype': np.int64(3)}

    
    # H["xyzPART"] = mesh.point_data[args.elemData]
    H["triPART"] = np.transpose(np.asarray(mesh.cell_data["layers_scar_apex_FEClast"]))


    W["xyzPART"] = np.asarray(meshLine.point_data[args.elemData]).reshape(-1, 1)
    W["triPART"] = np.asarray(meshLine.cell_data[args.elemData]).reshape(-1, 1)
    W["triORTHO"] = np.asarray(meshLine.cell_data["triORTHO"])

    
    # It seems matlab altered the h5 format with some specific metadata so we are using the following package
    # for writing the data
    # https://github.com/frejanordsiek/hdf5storage (ATTENTION new numpy versions might have issues with this package see https://github.com/lino202/simOmPP/issues/4
    
    matlabname=os.path.join(args.outFolder,meshName+args.outAddName+"_cm_tet.mat")
    hdf5storage.savemat(matlabname, {'H': H}, format=7.3, matlab_compatible=True, compress=False)

    matlabname=os.path.join(args.outFolder,meshName+args.outAddName+"_cm_line.mat")
    hdf5storage.savemat(matlabname, {'W': W}, format=7.3, matlab_compatible=True, compress=False)



 

if __name__ == '__main__':
    start = time.time()
    main()
    print("Total time was {} s".format(time.time() - start))









# def as_matlab(x, dtype=None):
#     """np.ndarray normal y contiguo (no pyvista_ndarray), que hdf5storage si sabe escribir.
#     Los vectores se guardan como columna (N x 1), como los usa el codigo de MATLAB."""
#     a = np.ascontiguousarray(np.asarray(x), dtype=dtype)
#     if type(a) is not np.ndarray:
#         a = a.view(np.ndarray)
#     if a.ndim == 1:
#         a = a[:, None]
#     return a
 
 
# def meshio_cell_field(mesh, name, cell_type):
#     """Campo de cell_data de meshio para un tipo de celda (meshio guarda una lista por bloque)."""
#     if name not in mesh.cell_data:
#         raise KeyError(f"'{name}' no esta en cell_data de la malla tetraedrica. "
#                        f"Disponibles: {list(mesh.cell_data.keys())}")
#     blocks = [data for block, data in zip(mesh.cells, mesh.cell_data[name]) if block.type == cell_type]
#     if not blocks:
#         raise ValueError(f"No hay celdas '{cell_type}' con el campo '{name}'.")
#     return np.concatenate(blocks)
 
 
# def main():
#     parser = argparse.ArgumentParser(description="Options")
#     parser.add_argument('--file_path_layers', type=str, required=True,
#                         help='malla tetraedrica con fibras y etiquetas')
#     parser.add_argument('--file_path_lineElements', type=str, required=True,
#                         help='malla de lineas (p. ej. salida de createLineMesh.py)')
#     parser.add_argument('--unit_mesh_fibers', type=str, required=True, choices=list(TO_CM),
#                         help='unidades de la malla tetraedrica')
#     parser.add_argument('--unit_mesh_lines', type=str, required=True, choices=list(TO_CM),
#                         help='unidades de la malla de lineas')
#     parser.add_argument('--cellType', type=str, default="tetra")
#     parser.add_argument('--outFolder', type=str, required=True)
#     parser.add_argument('--elemData', type=str, required=True,
#                         help='point_data de la malla de lineas con las etiquetas (W.xyzPART)')
#     parser.add_argument('--cellLabels', type=str, default="layers_scar_apex_FEClast",
#                         help='cell_data de la malla tetraedrica con las etiquetas (H.triPART)')
#     args = parser.parse_args()
 
#     os.makedirs(args.outFolder, exist_ok=True)
 
#     # Malla tetraedrica (meshio), coordenadas a cm
#     mesh = meshio.read(args.file_path_layers)
#     if args.cellType not in mesh.cells_dict:
#         raise ValueError(f"No hay celdas '{args.cellType}'. Tipos: {list(mesh.cells_dict)}")
#     xyz_tet = as_matlab(mesh.points, np.float64) * TO_CM[args.unit_mesh_fibers]
 
#     # Malla de lineas (pyvista), coordenadas a cm
#     meshLine = pv.read(args.file_path_lineElements)
#     xyz_line = as_matlab(meshLine.points, np.float64) * TO_CM[args.unit_mesh_lines]
#     if isinstance(meshLine, pv.PolyData):
#         lines = meshLine.lines.reshape(-1, 3)[:, 1:]
#     else:
#         lines = meshLine.cells_dict[int(pv.CellType.LINE)]
 
#     meshName = os.path.splitext(os.path.basename(args.file_path_lineElements))[0]
 
#     # Indices +1 (MATLAB empieza en 1)
#     H = {'xyz': xyz_tet,
#          'tri': as_matlab(mesh.cells_dict[args.cellType], np.float64) + 1,
#          'celltype': np.int64(10)}
#     W = {'xyz': xyz_line,
#          'tri': as_matlab(lines, np.float64) + 1,
#          'celltype': np.int64(3)}
 
#     H["triPART"] = as_matlab(meshio_cell_field(mesh, args.cellLabels, args.cellType))
 
#     if args.elemData not in meshLine.point_data:
#         raise KeyError(f"'{args.elemData}' no esta en point_data de la malla de lineas. "
#                        f"Disponibles: {list(meshLine.point_data.keys())}")
#     W["xyzPART"] = as_matlab(meshLine.point_data[args.elemData])
 
#     # It seems matlab altered the h5 format with some specific metadata so we are using the following package
#     # for writing the data
#     # https://github.com/frejanordsiek/hdf5storage (ATTENTION new numpy versions might have issues with this package see https://github.com/lino202/simOmPP/issues/4
#     matlabname = os.path.join(args.outFolder, meshName + "_tet.mat")
#     hdf5storage.savemat(matlabname, {'H': H}, format=7.3, matlab_compatible=True, compress=False)
#     print(f"H: {H['xyz'].shape[0]:,} nodos, {H['tri'].shape[0]:,} tetraedros -> {matlabname}")
 
#     matlabname = os.path.join(args.outFolder, meshName + "_line.mat")
#     hdf5storage.savemat(matlabname, {'W': W}, format=7.3, matlab_compatible=True, compress=False)
#     print(f"W: {W['xyz'].shape[0]:,} nodos, {W['tri'].shape[0]:,} aristas -> {matlabname}")
 
 
# if __name__ == '__main__':
#     start = time.time()
#     main()
#     print("Total time was {} s".format(time.time() - start))

