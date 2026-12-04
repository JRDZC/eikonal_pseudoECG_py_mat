'''Compute the pECG and save it. Based on Ana's MATLAB code.
'''


import matplotlib.pyplot as plt
import numpy as np
import sys
import carputils.carpio.igb as carp
import argparse
import os
import scipy.io as scio
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
import compute_pECG_utils as pECGut
import pyvista as pv
import h5py






def read_electrode_file_txt(electrodeFile):
    electrodes = []
    namesElectrode = []
    
    with open(electrodeFile, 'r', encoding='utf-8') as file:
        for line in file:
            electrode, nameElectrode = line.split()
            electrodes.append(int(electrode)) 
            namesElectrode.append(nameElectrode)

    # Order electrodes 
    # E = [ electrodes_positions.LA ; electrodes_positions.RA ; 
    #         electrodes_positions.LL ; electrodes_positions.RL ;
    #         electrodes_positions.V1 ; electrodes_positions.V2 ;
    #         electrodes_positions.V3 ; electrodes_positions.V4 ;
    #         electrodes_positions.V5 ; electrodes_positions.V6 ];
    
    return electrodes, namesElectrode


def read_electrode_file_mat(electrodeFile):
    electrodes = []
    namesElectrode = []

    electrodes = scio.loadmat(electrodeFile)
    
    # with open(electrodeFile, 'r', encoding='utf-8') as file:
    #     for line in file:
    #         electrode, nameElectrode = line.split()
    #         electrodes.append(int(electrode)) 
    #         namesElectrode.append(nameElectrode)

    # Order electrodes 
    # E = [ electrodes_positions.LA ; electrodes_positions.RA ; 
    #         electrodes_positions.LL ; electrodes_positions.RL ;
    #         electrodes_positions.V1 ; electrodes_positions.V2 ;
    #         electrodes_positions.V3 ; electrodes_positions.V4 ;
    #         electrodes_positions.V5 ; electrodes_positions.V6 ];
    
    return electrodes, namesElectrode

def show_ECG(phie_recovery,electrodeFile, resultsLoc,file_name,header_phie):
    
    electrodes = []
    namesElectrode = []
    
    with open(electrodeFile, 'r', encoding='utf-8') as file:
        i = 0
        for line in file:
            i = i+1
            electrode, nameElectrode = line.split()
            electrodes.append(int(electrode)) 
            namesElectrode.append(nameElectrode)
    
        
    # Index for each electrode
    idRA = namesElectrode.index('RA')
    idLA = namesElectrode.index('LA')
    idLL = namesElectrode.index('LL') 
    idV1 = namesElectrode.index('V1')
    idV2 = namesElectrode.index('V2')
    idV3 = namesElectrode.index('V3')
    idV4 = namesElectrode.index('V4')
    idV5 = namesElectrode.index('V5')
    idV6 = namesElectrode.index('V6')

    # WCT computation
    RA = phie_recovery[idRA,:]
    LA = phie_recovery[idLA,:]
    LL = phie_recovery[idLL,:]

    WCT = (RA+LA+LL)/3
    
    # Limb leads
    I   = LA - RA
    II  = LL - RA
    III = LL - LA

    # Augmented limb leads
    aVR = 3/2*(RA-WCT)
    aVL = 3/2*(LA-WCT)
    aVF = 3/2*(LL-WCT)

    # Precordial leads
    V1 = phie_recovery[idV1,:] - WCT
    V2 = phie_recovery[idV2,:] - WCT
    V3 = phie_recovery[idV3,:] - WCT
    V4 = phie_recovery[idV4,:] - WCT
    V5 = phie_recovery[idV5,:] - WCT
    V6 = phie_recovery[idV6,:] - WCT

    ecg_signal = [I, II, III, aVR, aVL, aVF, V1, V2, V3, V4, V5, V6]
    ecg_names  = ['I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6']  

    l = np.arange(11, -1, -1)
    lds = np.arange(0,12)

    # t = np.linspace(0,phie_recovery.shape[1],1)

    t = np.arange(0.0, phie_recovery.shape[1], 1)

    num_samples = phie_recovery.shape[1]
    num_signals = 12

    range_values=np.zeros([num_signals,3])

    #Option1
    fig, ax = plt.subplots(num_signals, 1, figsize=(6, 6))

    for ld in range(num_signals):
        signal = ecg_signal[ld][:num_samples]
        ax[ld].plot(t, signal,color='black')
        ax[ld].set_ylabel(ecg_names[ld])
        # ax[ld].set_xlabel(t)
        range_values[ld,:]=[np.min(signal), np.max(signal),np.max(signal)-np.min(signal)]
        # l[ld]

    # l = 12:-1:1;
    # th = 40;

    # for ld = 1:12, plot(pECG(:,l(ld))+ld*th,'k'); end

    # plt.sca(ax[ld])
    # plt.xticks(range(3), t[range(4)], color='red')
    # ax[ld].xticks(t)
    # ax[ld].set_xlabel("Time (ms)")

    # ax[ld].xaxis.set_major_locator(MultipleLocator(20))
    # ax[ld].xaxis.set_major_formatter('{x:.0f}')

    # # For the minor ticks, use no labels; default NullFormatter.
    # ax[ld].xaxis.set_minor_locator(MultipleLocator(5))

    # fig.tight_layout()
    
    # #Option2
    # for ld in range(num_signals):
    #     signal = ecg_signal[l[ld]][:num_samples]
    #     plt.plot( t, signal/np.max(abs(signal)) + ld,color='black')
    #     # plt.plot( t, signal + ld * 0.2,color='black')
    
    # # plt.yticks( lds * 0.2, ecg_names[::-1])
    # plt.yticks( lds, ecg_names[::-1])
    # plt.xticks([0, 0.5, 1],[1, (phie_recovery.shape[1]-1)/2, phie_recovery.shape[1]-1])
    # plt.xlabel('ms')
    
    plt.savefig(resultsLoc + '/ECG_phie_recovery_'+file_name+'.png')  # Guarda la figura como archivo PNG
    
    ecg_signal = np.array(ecg_signal)
    np.savetxt(resultsLoc + '/ecg_phie_recovery_'+file_name+'.txt', ecg_signal, fmt='%.5f')  

    np.savetxt(resultsLoc + '/ecg_phie_recovery_'+file_name+'_ranges.txt', range_values, fmt='%.5f')  

    with open(resultsLoc + "/ecg_leads_phie_recovery_"+file_name+".txt", "w") as file:
        file.write(', '.join(ecg_names)) 

if __name__=="__main__":

    parser = argparse.ArgumentParser(description="Options")
    parser.add_argument('--mesh_path',      type=str, required=True, help='path to mesh')
    parser.add_argument('--mesh_format',      type=str, required=True, help='mesh format (.mat or .vtk)')
    parser.add_argument('--simulation_path',  type=str, required=True, help='simulation path')
    parser.add_argument('--simulation_name',  type=str, required=True, help='simulation number or name')
    parser.add_argument('--file_name',  type=str, required=True, help='results file to use')
    parser.add_argument('--simulation_ecg_format',  type=str, required=True, help='simulation format (igb, txt or mat)')
    # parser.add_argument('--simulation_ecg_type',  type=str, required=True, help='simulation type (phie_recovery or extracelullar from torso(extra) )')
    parser.add_argument('--electrode_file_path',  type=str, required=True, help='simulation number')
    parser.add_argument('--electrode_file_name',  type=str, required=True, help='simulation number')
    parser.add_argument('--electrode_file_format',  type=str, required=True, help='simulation format (txt or mat)')
    parser.add_argument('--dt',type=float, required=True, help='time step of the simulation in miliseconds, not dt of solution')
    parser.add_argument('--startTime_ms', type=int, required=True, help='start time in milliseconds')
    parser.add_argument('--endTime_ms', type=int, required=True, help='end time in milliseconds')
    parser.add_argument('--step_ms', type=int, required=True, help='step size for pecg in ms')

    args = parser.parse_args()

    #Read mesh


    #Read electrodes

    #Read mesh from MATLAB file to have .Gop
    if args.mesh_format=="vtk":
        mesh = pv.read(args.mesh_path + ".vtk")
        print("Hello vtk mesh")
        
    elif args.mesh_format=="mat":
        try:
            H = scio.loadmat(args.mesh_path + ".mat")
            H['tri']=H['tri']-1 #Convert to 0-based indexing for Python
            mesh = pv.PolyData(H['xyz'], H['tri'])
    
            print("Hello mat mesh")
        except:
            H=dict()
            with h5py.File(args.mesh_path + ".mat", 'r') as f:
                auxfile=f['H']

                H['xyz'] = np.array(auxfile["xyz"][:]).transpose()
                H['tri'] = np.array(auxfile["tri"][:]).transpose()
                H['tri']=H['tri']-1

                mesh = pv.PolyData(H['xyz'], H['tri'])
                # ugrid.cell_data['my-data'] = simple_range

                # if "triCENTER" in auxfile.keys():
                #     H['triCENTER'] = np.array(auxfile["triCENTER"][:]).transpose()
                # else:
                #     H["triCENTER"] = pECGut.meshFacesCenter( H )

                # if "triVOL" in auxfile.keys():
                #     H['triVOL'] = np.array(auxfile["triVOL"][:]).transpose()
                # else:
                #     H["triVOL"] = pECGut.meshVolume( H )

                # H['Gop'] = np.array(auxfile["Gop"][:]).transpose()
                
                # # Example: if your MAT file contains a variable named 'H' or specific arrays:
                # # H = {key: f[key][()] for key in f.keys()}
            print("Something went wrong in  mat mesh")
        else:
            print("Nothing went wrong")
    else:
        print("Mesh format not supported. Use .vtk or .mat")


    #Compute the centers and volumes of the cells and save it in the mesh file
    mesh = mesh.compute_cell_sizes(length=False, area=False, volume=True)
    centers = mesh.cell_centers().points
    mesh.cell_data['triCENTER']=centers
    mesh.cell_data['triVOL']= mesh["Volume"]
    mesh.save(args.mesh_path + ".vtk")

    m_Gop=pECGut.mesh_gradient(mesh)

        
        



    

    #Read simulation file name
        
    simFileName=pECGut.create_file_name(args.simulation_path,args.simulation_name,args.simulation_ecg_format,args.file_name)

    #Read simulation
    if args.simulation_ecg_format=="igb":
        header_phie,phie_recovery=pECGut.read_sim_from_igb(simFileName)
            
    elif args.simulation_ecg_format=="txt":
        phie_recovery=pECGut.read_sim_from_txt(simFileName)
        header_phie=[]

    elif args.simulation_ecg_format=="mat":
        phie_recovery=pECGut.read_sim_from_mat(simFileName)
        header_phie=[]
    else:
        print("sim format not supported. Use .igb, .txt or .mat")
        sys.exit(1)


    #Orden E file as
    electrodeFilePath    = os.path.join(args.electrode_file_path, args.electrode_file_name + "." + args.electrode_file_format)
    if args.simulation_ecg_format=="txt":
        E=read_electrode_file_txt(electrodeFilePath)
        header_phie=[]

    elif args.simulation_ecg_format=="mat":
        E=read_electrode_file_mat(electrodeFilePath)
        header_phie=[]

    else:
        print("Electrode format not supported. Use .txt or .mat")
        sys.exit(1)
    

    #Compute .triG and .Gop. In our case, this was obtained in MATLAB and saved in the mesh file. 
    # If not, it can be computed here.
    
    

    # % Volume of the tetrahedra
    # H.triVOL    = meshVolume( H , 'volume' );

    # % Precomputation of the linear operator to calculate the voltage gradient at each time.
    # %If it is already in mesh, no need to compute again
    # if ~isfield(H, 'Gop')
    #     H.Gop       = meshGradient( H );
    #     %Save
    #     save(mesh_path,'H',"-v7.3")
    # end

    #if MATLAB
    #if vtk
    # mesh.cell_data['Centers']=centers
    # volumes = mesh["Volume"]

    #Compute pECG and save it
    # dt
    # startTime_ms
    # endTime_ms
    # step_ms

    # MATLAB's start:step_ms:end (inclusive of end if exact match)
    # Using np.round ensures floating-point precision issues don't drop the last sample
    start_idx = int(np.round(args.startTime_ms / args.dt))
    end_idx = int(np.round(args.endTime_ms / args.dt))

    # np.arange range is exclusive of stop, so add step_ms/2 to include end boundary safely
    samples = np.arange(start_idx, end_idx + args.step_ms / 2, args.step_ms, dtype=int)

    n_samples = len(samples)
    n_nodes = H['xyz'].shape[0]

    print("Compute ECG in slow mode (step by step) with reading Voltages per step")

    pECG = np.zeros((len(samples), 12))

    for t in range(n_samples):
        # for t = 1:numel(samples)
    # for t, sample_val in enumerate(samples):
        # # Formats integer with leading zeros matching nDigits width
        # number_sol_file = f"{int(sample_val):0{n_digits}d}"
        # name = f"{ens_path}{number_sol_file}.ens"
        
        # MATLAB: Step %d/%d (1-based index t for output display)
        print(f"Step {t + 1}/{n_samples}")
        
        # Read binary voltage data
        #Voltage in t instant
        voltage = phie_recovery[t,:]
        # voltage = read_ens_binary_electra(name, n_nodes)
        
        # Multiply, cast to float64, and reshape using Fortran ('F') memory order
        # to preserve MATLAB's column-major matrix unrolling
        grad_flat = m_Gop @ voltage.astype(np.float64).ravel()
        H['triG'] = grad_flat.reshape((-1, 3), order='F')
        
        # Compute pseudo-ECG for current time step
        pECG[t, :] = pECGut.compute_pECG(H, E)




    #Plot pECG and save it

    

    resultsLoc       = os.path.join(args.simulation_path, args.simulation_name)
    # filename         = os.path.join(args.simulation_path, args.simulation_name ,"phie_recovery.igb")
    
    # create_file_name(simulation_path,simulation_name,simulation_ecg_format)
    #Read phie_recovery files
    

    # Show the computed ECG
    # phie_recovery = read_sim_from_igb(filename)
    show_ECG(phie_recovery, electrodeFile, resultsLoc,args.file_name,header_phie)
    
