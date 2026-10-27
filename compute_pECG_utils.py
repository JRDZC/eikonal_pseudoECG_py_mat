import numpy as np
import matplotlib.pyplot as plt
import warnings
import cv2 as cv
from scipy.spatial.distance import cdist
from skimage.morphology import skeletonize
from skan import Skeleton, summarize
from scipy.spatial.transform import Rotation as R
import scipy.stats as stat
import os
import scipy.io as scio
import carputils.carpio.igb as carp


def create_file_name(simulation_path,simulation_name,simulation_ecg_format,file_name):

    if simulation_ecg_format=="igb":
        path_mesh_complete=os.path.join(simulation_path, simulation_name,file_name+".igb")
        
    elif simulation_ecg_format=="txt":
        path_mesh_complete=os.path.join(simulation_path, simulation_name,file_name+".txt")

    return path_mesh_complete

def read_sim_from_mat(filename):
    
    vm_values = scio.loadmat(filename)
    # vm_values=np.transpose(vm_values)

    return vm_values

def read_sim_from_txt(filename):
    vm_values=np.loadtxt(filename)
    vm_values=np.transpose(vm_values)

    # f = open(filename)
    # vm_values=f.readline()

    return vm_values

def read_sim_from_igb(filename):
    """Translate the phie.igb file(s) to 10-lead, 12-trace ECG data

    Extracts the complete mesh data from the phie.igb file using CARPutils, which contains the data for the body
    surface potential for an entire human torso.

    Parameters
    ----------
    filename : str
        Filename for the phie.igb data to extract

    References
    ----------
    https://carpentry.medunigraz.at/carputils/generated/carputils.carpio.igb.IGBFile.html#carputils.carpio.igb.IGBFile
    """
    inputfile=carp.read(filename)
    header=inputfile[1]
    vm_values=inputfile[0]
    # vm_values=np.transpose(vm_values)


    return header,vm_values

def compute_pECG(H, E):
    """
    Computes pseudo-ECG signals based on tissue source gradients and electrode positions.
    
    Parameters:
        H : dict or class object containing:
            - triG      : 3D array of shape (N, 3, T)
            - triCENTER : 2D array of shape (N, 3)
            - triVOL    : 2D array of shape (N, 1) or 1D array (N,)
        E : 2D array of shape (num_electrodes, 3)
        
    Returns:
        pECG : 2D array of shape (T, 12) containing signals for:
               [I, II, III, aVR, aVL, aVF, V1, V2, V3, V4, V5, V6]
    """
    num_time_steps = H['triG'].shape[2]
    num_electrodes = E.shape[0]
    
    BSP = np.full((num_time_steps, num_electrodes), np.nan)
    
    # Reshape triVOL to (N, 1) for automatic broadcasting if flat
    triVOL = H['triVOL'] if H['triVOL'].ndim == 2 else H['triVOL'][:, np.newaxis]
    
    for e in range(num_electrodes):
        if e == 3:  # Corresponds to MATLAB's 1-based 4th electrode (e == 4)
            continue
            
        # r = H.triCENTER - E[e, :]
        r = H['triCENTER'] - E[e, :]
        
        # r2 = sum(r^2, 2)
        r2 = np.sum(r**2, axis=1, keepdims=True)
        
        # d1_r = r * sqrt(r2^-3) * H.triVOL
        d1_r = r * np.sqrt(r2**-3)
        d1_r = triVOL * d1_r
        
        # Flatten d1_r (Fortran order to match MATLAB d1_r(:).')
        d1_r_flat = d1_r.ravel(order='F')
        
        # Flatten H.triG per slice along the 3rd dimension and multiply
        triG_reshaped = H['triG'].reshape(-1, num_time_steps, order='F')
        BSP[:, e] = d1_r_flat @ triG_reshaped

    # Standard Limb Leads (0-indexed: 0 -> Lead 1, 1 -> Lead 2, 2 -> Lead 3)
    I   = BSP[:, 0] - BSP[:, 1]
    II  = BSP[:, 2] - BSP[:, 1]
    III = BSP[:, 2] - BSP[:, 0]
    
    # Wilson's Central Terminal (WCT) subtraction across limbs [0, 1, 2]
    wct = np.mean(BSP[:, [0, 1, 2]], axis=1, keepdims=True)
    BSP_norm = BSP - wct
    
    # Augmented Limb Leads & Precordial Leads
    aVR = BSP_norm[:, 1] * 1.5
    aVL = BSP_norm[:, 0] * 1.5
    aVF = BSP_norm[:, 2] * 1.5
    V1  = BSP_norm[:, 4]
    V2  = BSP_norm[:, 5]
    V3  = BSP_norm[:, 6]
    V4  = BSP_norm[:, 7]
    V5  = BSP_norm[:, 8]
    V6  = BSP_norm[:, 9]
    
    # Combine into a single (T, 12) matrix
    pECG = np.column_stack([I, II, III, aVR, aVL, aVF, V1, V2, V3, V4, V5, V6])
    return pECG


import numpy as np
from scipy import sparse


def mesh_gradient(M, V=None):
    """
    Computes the spatial gradient operator (or gradient vector) for a 3D tetrahedral mesh.

    Parameters:
        M : dict or object containing:
            - xyz : (nV, 3) node coordinates
            - tri : (nT, 4) tetrahedral connectivity (1-based or 0-based)
        V : (nV, 1) or (nV,) optional scalar field at mesh nodes.

    Returns:
        G : scipy.sparse.csr_matrix of shape (3*nT, nV) if V is None,
            or numpy.ndarray of shape (nT, 3) if V is provided.
    """
    # xyz = M['xyz'] if isinstance(M, dict) else M.xyz
    # tri = M['tri'] if isinstance(M, dict) else M.tri

    # Force celltype 10 (Tetrahedra)
    celltype = 10

    # xyz = M.points
    tri = M.cells_dict[celltype]



    if celltype == 10:
        # Extract node positions for all 4 vertices of each tetrahedron
        # Shape of each: (nT, 3)
        p1 = M.points[M.cells_dict[celltype][:, 0], :]
        p2 = M.points[M.cells_dict[celltype][:, 1], :]
        p3 = M.points[M.cells_dict[celltype][:, 2], :]
        p4 = M.points[M.cells_dict[celltype][:, 3], :]

        # Edge vectors relative to vertex 1: (nT, 3)
        d12 = p2 - p1
        d13 = p3 - p1
        d14 = p4 - p1

        # Construct transformation matrix for each tetrahedron
        # MAT shape: (nT, 3, 3) where rows are coordinate deltas
        MAT = np.stack([d12, d13, d14], axis=1)

        # Batch 3x3 matrix inversion: iMAT shape (nT, 3, 3)
        # iMAT[:, i, j] corresponds to inv(MAT_k)[i, j]
        iMAT = np.linalg.inv(MAT)

        
        # Build global sparse gradient matrix operator G of shape (3*nT, nV)
        nV = M.points.shape[0]
        nT = M.cells_dict[celltype].shape[0]

        # Assemble element node matrices G1..G4 (nT, nV)
        row_idx = np.arange(nT)
        G1 = sparse.csr_matrix((np.ones(nT), (row_idx, M.cells_dict[celltype][:, 0])), shape=(nT, nV))
        G2 = sparse.csr_matrix((np.ones(nT), (row_idx, M.cells_dict[celltype][:, 1])), shape=(nT, nV))
        G3 = sparse.csr_matrix((np.ones(nT), (row_idx, M.cells_dict[celltype][:, 2])), shape=(nT, nV))
        G4 = sparse.csr_matrix((np.ones(nT), (row_idx, M.cells_dict[celltype][:, 3])), shape=(nT, nV))

        # Differences: shape (3*nT, nV)
        dG = sparse.vstack([G2 - G1, G3 - G1, G4 - G1], format='csr')

        # Build sparse block transformation matrix for iMAT entries
        # iMAT components mapped into sparse rows to multiply dG
        r_idx = np.tile(np.arange(nT), 3)

        # Columns for dG unrolling (Fortran-style 3*nT indexing)
        c_dx = np.concatenate([np.arange(nT), np.arange(nT) + nT, np.arange(nT) + 2 * nT])

        # Create sparse operators for dx, dy, dz components
        # Extract iMAT coefficients matching MATLAB's permute/vec order
        inv_0 = iMAT[:, :, 0].T.ravel()
        inv_1 = iMAT[:, :, 1].T.ravel()
        inv_2 = iMAT[:, :, 2].T.ravel()

        M_x = sparse.csr_matrix((inv_0, (r_idx, c_dx)), shape=(nT, 3 * nT))
        M_y = sparse.csr_matrix((inv_1, (r_idx, c_dx)), shape=(nT, 3 * nT))
        M_z = sparse.csr_matrix((inv_2, (r_idx, c_dx)), shape=(nT, 3 * nT))

        # Stack to get global operator (3*nT, nV)
        # Rows 0..nT-1 -> X grads, nT..2nT-1 -> Y grads, 2nT..3nT-1 -> Z grads
        M_full = sparse.vstack([M_x, M_y, M_z], format='csr')

        # Re-interleave components back to Fortran-ordered [dx1, dy1, dz1, dx2, dy2, dz2, ...]
        # to match expected MATLAB output format of (3*nT, nV)
        perm_indices = np.arange(3 * nT).reshape(3, nT).ravel(order='F')
        try:
            G = M_full[perm_indices, :] * dG
        except:
            print("Error occurred while computing gradient matrix")
            G=[]
            

        return G


# def mesh_faces_center(M):
#     """
#     Computes the geometric center (centroid) of each element/face in a mesh.

#     Parameters:
#         M : dict or object containing:
#             - xyz : (nV, 3) node coordinates
#             - tri : (nT, 3) or (nT, 4) element connectivity array

#     Returns:
#         C : (nT, 3) array containing the (x, y, z) center of each element.
#     """
#     xyz = M["xyz"] if isinstance(M, dict) else M.xyz
#     tri = M["tri"] if isinstance(M, dict) else M.tri

#     # Adjust 1-based MATLAB indexing to 0-based Python indexing if necessary
#     if tri.min() == 1:
#         tri = tri - 1

#     # Extract node coordinates for each vertex of every element and take the mean along vertices
#     # xyz[tri] shape: (nT, n_vertices_per_element, 3)
#     C = np.mean(xyz[tri], axis=1)

#     return C


# def mesh_volume(M, *args):
#     """
#     Computes the volume of elements in a 3D tetrahedral or triangular mesh.

#     Parameters:
#         M : dict or object containing:
#             - xyz : (nV, d) node coordinates
#             - tri : (nT, n_verts) connectivity matrix
#             - celltype : optional int (defaults to 10 for tetrahedra if tri has 4 columns)
#         *args : strings specifying requested output properties (e.g., 'volume')

#     Returns:
#         tuple or np.ndarray : Element volumes (absolute values). Returns a single 
#                               ndarray if 1 property is requested, or a tuple if multiple.
#     """
#     xyz = M['xyz'] if isinstance(M, dict) else M.xyz
#     tri = M['tri'] if isinstance(M, dict) else M.tri

#     # Adjust 1-based MATLAB indexing to 0-based Python indexing if necessary
#     if tri.min() == 1:
#         tri = tri - 1

#     nT = tri.shape[0]
#     num_verts = tri.shape[1]

#     # Extract vertex coordinates and pad to 3D if in 2D
#     def get_point(col_idx):
#         if num_verts > col_idx:
#             pts = xyz[tri[:, col_idx], :]
#             if pts.shape[1] < 3:
#                 # Pad columns with zeros to ensure (nT, 3)
#                 pts = np.pad(pts, ((0, 0), (0, 3 - pts.shape[1])), mode='constant')
#             return pts
#         return None

#     P1 = get_point(0)
#     P2 = get_point(1)
#     P3 = get_point(2)
#     P4 = get_point(3)

#     # Calculate edge vectors
#     L1 = P2 - P1 if P2 is not None else None
#     L3 = P1 - P3 if P3 is not None else None
#     L4 = P4 - P1 if P4 is not None else None

#     # Compute area/normal vectors via cross product
#     if L3 is not None and L1 is not None:
#         A1 = np.cross(L3, L1)
#         if P4 is not None:
#             A1 = -A1
#     else:
#         A1 = None

#     # Calculate volumes: vs = - dot(A1, L4) / 6
#     if A1 is not None and L4 is not None:
#         vs = -np.sum(A1 * L4, axis=1) / 6.0
#     else:
#         vs = np.zeros(nT)

#     # Absolute volume values
#     volumes = np.abs(vs)

#     # Process return arguments matching MATLAB's varargout
#     if not args:
#         return volumes

#     results = []
#     for arg in args:
#         if not isinstance(arg, str):
#             raise ValueError("Quality property must be a string.")
#         # Currently, all string requests return the element volumes
#         results.append(volumes)


#     #Maybe use this
#     # mesh = pv.read(args.data_path)
#     # mesh = mesh.compute_cell_sizes(length=False, area=False, volume=True)
#     # centers = mesh.cell_centers().points
#     # mesh.cell_data['Centers']=centers
#     # mesh.save(os.path.join(ht[0],"{}_centers_volumes.vtk".format(meshName)))
#     # #Histogram
#     # volumes = mesh["Volume"]

#     return results[0] if len(results) == 1 else tuple(results)