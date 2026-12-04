'''
Add labels to the elements of a mesh with line elements
Mesh needs to be in milimiters for djisktra to work properly. 
'''
import meshio
import argparse
import os
import numpy as np
import cMutils as ut
import time
import matplotlib.pyplot as plt
import seaborn as sns
# import nanomesh
from scipy.spatial import KDTree 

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
    parser.add_argument('--unit_mesh_surfaces',            type=str, required=True)
    parser.add_argument('--cellType',        type=str, default="tetra")
    parser.add_argument('--outFolder',       type=str, required=True)
    parser.add_argument('--elemData',       type=str, required=False, help="Filed where the labels to be added to the elems are")
    parser.add_argument('--mesh_name_surfaces',     type=str,  help='name of the mesh of the endo surfaces to compute the FEC')
    parser.add_argument('--mesh_path_surfaces',     type=str,  help='name of the mesh of the endo surfaces to compute the FEC')
    parser.add_argument('--add_FEC', type=str, help='if especified, the FEC layer for only surface (surf) or the first element touching the surface(elem)') 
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
    # ht=os.path.split(args.file_path_layers)
    # fileName2Use = args.file_path_layers.split(".")[0].split("/")[-1]
    # fileName2Use=str(ht[1]).split(".")[0]
    # fileName2Use = ht[1](".")[0].split("/")[-1]

    # if args.unit_mesh_fibers=="cm":
    #     mesh.points = mesh.points * 10
    # elif args.unit_mesh_fibers=="mm":
    #     pass
    # elif args.unit_mesh_fibers=="um":
    #     mesh.points = mesh.points / 1000
    # else: raise ValueError("Only units in cm, mm or um are supported")

    mesh.points = mesh.points * TO_CM[args.unit_mesh_fibers]


    #Open mesh with line elements, the fibers and labels will be added here
    # meshLine = meshio.read(args.file_path_lineElements)
    meshLine = pv.read(args.file_path_lineElements)

    # points = meshLine.points
    # point_array = mesh.point_data["array_name"]
    # cell_array = meshLine.cell_data["array_name"]

    # # 3. Access coordinates and cell definitions directly
    # points = meshLine.points         # N x 3 NumPy array of point coordinates
    
    linescells = meshLine.cells_dict[3]

    ht=os.path.split(args.file_path_lineElements)
    fileName2Use=str(ht[1]).split(".vtk")[0]
    meshName=ht[1].split(".vtk")[0]
    
    #Switch to mm as opencarp only seems to support that
    # if args.unit_mesh_lines=="cm":
    #     meshLine.points = mesh.points * 10
    # elif args.unit_mesh_lines=="mm":
    #     pass
    # elif args.unit_mesh_lines=="um":
    #     meshLine.points = mesh.points / 1000
    # else: raise ValueError("Only units in cm, mm or um are supported")

    meshLine.points = meshLine.points * TO_CM[args.unit_mesh_lines]


    if args.unit_mesh_lines=="cm":
        newNameMesh=os.path.join(ht[0],fileName2Use+".vtk")
        newNameMesh_part=fileName2Use
    else: 
        newNameMesh=os.path.join(ht[0],fileName2Use+"_cm.vtk")
        newNameMesh_part=fileName2Use+"_cm"
        
    




    #
    fieldsPointsLine = list(meshLine.point_data.keys())
    fieldsCellsLine = list(meshLine.cell_data.keys())

    fieldsPointsTet = list(mesh.point_data.keys())
    fieldsCellsTet = list(mesh.cell_data.keys())
            
    if args.elemData: #Tags for elemData to be used in openCARP
            
            if args.elemData in fieldsCellsLine:
                layersCells=meshLine.cell_data[args.elemData]
                layersCells=layersCells[0]

                # meshLine.cell_data["PART"]=layersCells
    
            elif args.elemData in  fieldsPointsLine:
                layersPoints=meshLine.point_data[args.elemData]
                layersCells=ut.points2Elements(linescells, layersPoints)
     
                #Save the mesh with this tags
                meshLine.cell_data[args.elemData]=layersCells
                # meshLine.point_data["PART"]=layersPoints

                
                # unique_val, unique_counts = np.unique(layersCells, return_counts=True)
                # Array_aux = np.concatenate((unique_val[:,None],unique_counts[:,None]),axis=1)
                # content = str(Array_aux)
                
                # with open(os.path.join(args.outFolder,meshName+"_labels.txt"), "w") as file:
                #     file.write(content)
                #     file.close()
                # # f = open(, "x")
    
                # #Histogram of elements 
                # if unique_val.shape[0]<12: #If there are less labels
                #     for aux_tag in np.arange(0,unique_val.shape[0]-1,dtype=int):
                #         print(unique_val[aux_tag], unique_counts[aux_tag])
              
            elif args.elemData in  fieldsPointsTet:
                layersPoints=mesh.point_data[args.elemData]
                layersCells=ut.points2Elements(linescells, layersPoints)
                # layersCells=layersPoints.copy()
                #Save the mesh with this tags
                
                meshLine.cell_data[args.elemData]=layersCells
                meshLine.point_data[args.elemData]=layersPoints
    
        
                
    
                
            elif args.elemData in  fieldsCellsTet:#Revisaaaar y modificar
                print('Using cell data for tetrahedral elements')
                # layersCells=mesh.cell_data[args.elemData]
                # layersCells=layersCells[0]
                # # np.array(layersCells)
                # # layersCells=layersCells.astype(int)
                # a=2

            
            
    else:
        print('No elemdata input')
        layersCells=np.zeros(meshLine.cells_dict['line'].shape[0], dtype=np.int_)

    #save labels in a txt file
    print('Saving labels from elem data')
    unique_val, unique_counts = np.unique(meshLine.cell_data[args.elemData], return_counts=True)
    Array_aux = np.concatenate((unique_val[:,None],unique_counts[:,None]),axis=1)
    content = str(Array_aux)
    
    with open(os.path.join(args.outFolder,newNameMesh_part+args.elemData+"_labels.txt"), "w") as file:
        file.write(content)
        file.close()
    # f = open(, "x")

    # Add FEC directly to elements
    if args.add_FEC:
        print('Adding FEC layer to the mesh')
        FEC_flag=2
        #FEC layer will be all the points of 2 element depth from endo
        #Read the mesh surfaces
        LVEndoName = args.mesh_name_surfaces + "_lv_endo.vtu"
        endoLVMesh = meshio.read(os.path.join(args.mesh_path_surfaces, "mesh", LVEndoName))# JRDZC
        
        RVEndoName = args.mesh_name_surfaces + "_rv_endo.vtu"
        endoRVMesh = meshio.read(os.path.join(args.mesh_path_surfaces, 'mesh', RVEndoName))# JRDZC
        
        #Transform units as mesh
        endoLVMesh.points = endoLVMesh.points * TO_CM[args.unit_mesh_surfaces]
        endoRVMesh.points = endoRVMesh.points * TO_CM[args.unit_mesh_surfaces]

        # endoLVPoints = endoLVMesh.points * TO_CM[args.unit_mesh_surfaces]
        # endoRVPoints = endoRVMesh.points * TO_CM[args.unit_mesh_surfaces]

        # if args.unit_mesh_surfaces=="cm":
        #     endoLVMesh.points = endoLVMesh.points * 10
        #     endoRVMesh.points = endoRVMesh.points * 10
        # elif args.unit_mesh_surfaces=="mm":
        #     pass
            
        # elif args.unit_mesh_surfaces=="um":
        #     endoLVMesh.points = endoLVMesh.points / 1000
        #     endoRVMesh.points = endoRVMesh.points / 1000
        # else: raise ValueError("Only units in cm, mm or um are supported")

        endoLVPoints = endoLVMesh.points
        endoRVPoints = endoRVMesh.points

        #Find points within the surfaces mesh- Jimena 22/07/2026
        treeMesh = KDTree(meshLine.points)
        _ , idxsLV = treeMesh.query(endoLVPoints, k=1)
        _ , idxsRV = treeMesh.query(endoRVPoints, k=1)

        # all_markers = np.zeros((mesh.points.shape[0]))
        # all_markers[idxsRV] = FEC_flag
        # all_markers[idxsLV] = FEC_flag
        idxs = [*idxsRV, *idxsLV]

        #Find elements with points in the surface mesh
        elementsSurface=meshLine.cells_dict[3]
        elemS=np.isin(elementsSurface, idxs)
        cell2Choose=np.sum(elemS,axis=1)

        if args.add_FEC=="elem": #Choose all the elements that have at least 1 point in the surface
            print('Adding FEC layer to the mesh: elements with at least 1 point in the surface')
                #FInd elements with those points in the surface
                #Sum , to find all elemets with at least1 point in the surface
            cell2Choose=cell2Choose!=0
            
        else:
            print('Adding FEC layer to the mesh: elements with with 2 points in the surface')
            cell2Choose=cell2Choose==2 #Choose only elements with both points in the surface


        layersCellsFEC= meshLine.cell_data[args.elemData].copy()
        selected = layersCellsFEC[cell2Choose]
        # Modify and assign back directly
        layersCellsFEC[cell2Choose] = 200 + (selected % 100)
        meshLine.cell_data[args.elemData+"_FEClast"+args.add_FEC]=layersCellsFEC
        # meshLine.cell_data["PART_FEClast"]=layersCellsFEC

        layersPointsFEC= meshLine.point_data[args.elemData].copy()
        selected = layersPointsFEC[idxs]
        layersPointsFEC[idxs] = 200 + (selected % 100)
        meshLine.point_data[args.elemData+"_FEClast"+args.add_FEC]=layersPointsFEC
        # meshLine.point_data[args.elemData+"_FEClast"]=layersPointsFEC


        print('Saving labels from elem data with FEC')
        unique_val, unique_counts = np.unique(layersCellsFEC, return_counts=True)
        Array_aux = np.concatenate((unique_val[:,None],unique_counts[:,None]),axis=1)
        content = str(Array_aux)
        
        with open(os.path.join(args.outFolder,newNameMesh_part+args.elemData+args.add_FEC+"_labelswithFEC_last.txt"), "w") as file:
            
            file.write(content)
            file.close()



    else: #If fec is not added
        pass
        # #Save cells in carp format
        # print("Getting cells without FEC as .elem file-------------")
        # # ut.writeCellsFile(mesh.cells_dict[args.cellType], os.path.join(args.outFolder, "{}.elem".format(fileName2Use)), cellType=ut.meshioOCCellsMap[args.cellType],layers)
        # ut.writeCellsFile(meshLine.cells_dict[args.cellType], os.path.join(args.outFolder, "{}.elem".format(fileName2Use)),layersCells, cellType=ut.meshioOCCellsMap[args.cellType])#Add the tags to cells. #JRDZC 20/03/2025
        # #writeCellsFile(arr, outName, cellType="Tt", tags)
    
    

    
    print('Saving mesh')
    meshLine.save(newNameMesh)

 

if __name__ == '__main__':
    start = time.time()
    main()
    print("Total time was {} s".format(time.time() - start))





















# # ---------------------------------------------------------------
# # Entradas
# # ---------------------------------------------------------------
# TET_FILE = "malla_tetra.vtu"      # malla tetraédrica con point_data "rbm_60"
# LINE_FILE = None                  # ruta a la malla de líneas ya existente, o None para
#                                   # generarla a partir de las aristas de la malla tetraédrica
# OUT_FILE = "malla_lineas_rbm_60.vtu"
# ARRAY_NAME = "rbm_60"

# # ---------------------------------------------------------------
# # Carga de mallas
# # ---------------------------------------------------------------
# tet_mesh = pv.read(TET_FILE)

# if ARRAY_NAME not in tet_mesh.point_data:
#     raise KeyError(f"'{ARRAY_NAME}' no está en point_data. Disponibles: {list(tet_mesh.point_data.keys())}")

# fibras_puntos = np.asarray(tet_mesh.point_data[ARRAY_NAME])   # (n_puntos_tet, 3)

# if LINE_FILE is not None:
#     line_mesh = pv.read(LINE_FILE)
# else:
#     # Aristas únicas de la malla tetraédrica -> elementos línea
#     line_mesh = tet_mesh.extract_all_edges()

# # ---------------------------------------------------------------
# # Conectividad de las líneas (cada elemento = 2 puntos)
# # ---------------------------------------------------------------
# # Formato VTK de 'lines': [2, i0, i1, 2, i2, i3, ...]
# conectividad = line_mesh.lines.reshape(-1, 3)[:, 1:]          # (n_lineas, 2)

# # Centro (media) de cada elemento línea
# centros = line_mesh.points[conectividad].mean(axis=1)         # (n_lineas, 3)

# # ---------------------------------------------------------------
# # Punto más cercano de la malla tetraédrica a cada centro
# # ---------------------------------------------------------------
# arbol = cKDTree(tet_mesh.points)
# distancias, idx_cercano = arbol.query(centros)

# # Asignar el vector del punto más cercano al elemento línea (cell_data)
# line_mesh.cell_data[ARRAY_NAME] = fibras_puntos[idx_cercano]

# print(f"Elementos línea: {line_mesh.n_cells}")
# print(f"Distancia media centro -> punto más cercano: {distancias.mean():.4g}")
# print(f"Distancia máxima: {distancias.max():.4g}")

# # ---------------------------------------------------------------
# # Guardar
# # ---------------------------------------------------------------
# line_mesh.save(OUT_FILE)
# print(f"Guardado en {OUT_FILE}")