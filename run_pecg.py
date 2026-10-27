"""
run_pecg.py - Equivalente a compPECG_script.m
Calcula el pseudoECG usando la malla del corazon H (generada con getInput4PECG).
Las posiciones de electrodos son las de los 10 electrodos del ECG de 12 derivaciones.

Opciones:
  slow=True si trabajas con mallas enormes (millones de celdas) y poca RAM (32GB).
  H puede traer o no los voltajes V dependiendo de la RAM.
"""
import os
import sys

from pecg import comp_pecg_function_txt

# Carpeta donde estan las mallas (cambia solo esta linea si se mueve)
CARPETA = r"C:\Users\fco_m\OneDrive\Documentos\Matlab_cambio\Mallas_cardiacas"

mesh_path = os.path.join(CARPETA, "torso_final_ML_micrometers_mesh_apex_not_resampled_merged_woTorso_stay.mat")
electrodes_path = os.path.join(CARPETA, "ECG_Nodes_torso_surface_um_mesh_apex_sinFEC_not_resampled_merged.mat")
# Subcarpeta con los vm_step_*.txt de la simulacion (ahi tambien se guarda el resultado)
experiment_path = os.path.join(CARPETA, "MD_dt10_FEClast_2.5stimpts_origGvalues_TT2INa") + os.sep

slow = True
n_digits = 3          # numero de digitos al final del archivo
start_time_ms = 0     # tiempo inicial en ms
end_time_ms = 150     # tiempo final en ms
dt = 1                # salida cada dt ms
out_name = "pECG_Anamethod"
step = 1              # paso entre salidas


def _revisar_rutas():
    faltan = [p for p in (mesh_path, electrodes_path, experiment_path) if not os.path.exists(p)]
    if faltan:
        print("No encontre:")
        for p in faltan:
            print("   ", p)
        if os.path.isdir(CARPETA):
            print(f"\nContenido de {CARPETA}:")
            for f in sorted(os.listdir(CARPETA)):
                print("   ", f)
        else:
            print(f"\nLa carpeta {CARPETA} no existe.")
        sys.exit(1)


if __name__ == "__main__":
    _revisar_rutas()
    comp_pecg_function_txt(mesh_path, electrodes_path, experiment_path, slow, n_digits,
                           start_time_ms, end_time_ms, dt, step, out_name, plot=False)
