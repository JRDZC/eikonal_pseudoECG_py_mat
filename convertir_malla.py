"""
convertir_malla.py - Copia un struct de malla de un .mat a otro .mat con el nombre 'H'
(lo que espera run_pecg.py), sin necesitar MATLAB.

Uso:
    python convertir_malla.py ENTRADA.mat SALIDA.mat [NOMBRE_DEL_STRUCT]

Ejemplo:
    python convertir_malla.py DTI003.mat DTI003_H.mat Vfine

Si no das NOMBRE_DEL_STRUCT y el archivo trae un solo struct, usa ese.
La salida se guarda en formato HDF5 como MATLAB -v7.3 (sirve para mallas enormes)
y los indices se dejan tal cual (base 1, como en MATLAB).
"""
import sys

import h5py
import numpy as np

from pecg import load_mat


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    entrada, salida = sys.argv[1], sys.argv[2]
    nombre = sys.argv[3] if len(sys.argv) > 3 else None

    print(f"Leyendo {entrada} ...")
    datos = load_mat(entrada)
    structs = {k: v for k, v in datos.items() if isinstance(v, dict)}
    if nombre is None:
        if len(structs) != 1:
            print(f"El archivo trae estos structs: {list(structs)}. Indica cual usar como tercer argumento.")
            sys.exit(1)
        nombre = next(iter(structs))
    if nombre not in structs:
        print(f"No encontre el struct '{nombre}'. Structs disponibles: {list(structs)}")
        sys.exit(1)

    S = structs[nombre]
    for campo in ("xyz", "tri"):
        if campo not in S:
            print(f"El struct '{nombre}' no tiene el campo '{campo}', que run_pecg.py necesita.")
            sys.exit(1)

    print(f"Guardando '{nombre}' como 'H' en {salida} ...")
    with h5py.File(salida, "w") as f:
        g = f.create_group("H")
        g.attrs["MATLAB_class"] = np.bytes_("struct")
        for campo, valor in S.items():
            arr = np.asarray(valor)
            if arr.dtype.kind not in "biuf":
                print(f"  (se omite el campo '{campo}': no es numerico)")
                continue
            if campo in ("tri", "face"):
                arr = arr.astype(np.int32)                    # indices: ahorra la mitad de espacio
            elif arr.dtype.kind == "f":
                arr = arr.astype(np.float64)
            arr = np.atleast_2d(arr)
            d = g.create_dataset(campo, data=arr.T)           # HDF5 guarda las matrices de MATLAB transpuestas
            d.attrs["MATLAB_class"] = np.bytes_("int32" if arr.dtype == np.int32 else "double")
            print(f"  {campo}: {arr.shape}")
    print("Listo.")


if __name__ == "__main__":
    main()
