'''Compute the elements volume and the center and save. Volume as an array in cell data.
Preferably add the center to the mesh that already has the tags

Version mejorada (mismos argumentos y mismo archivo de salida que la original):
  * Volumen en valor absoluto: pyvista/VTK da volumen negativo en tetraedros con orientacion
    invertida, y meshVolume.m de MATLAB usa abs.
  * matplotlib y seaborn solo se importan si se pide la figura (--save_image).
  * Corrige el texto del resumen ("edges lengths" -> "element volumes").
'''

import argparse
import os
import time

import numpy as np
import pyvista as pv


def main():
    parser = argparse.ArgumentParser(description="Options")
    parser.add_argument('--data_path', type=str, required=True, help='path to data')
    parser.add_argument('--save_image', action='store_true', help='save histogram with element volumes')
    args = parser.parse_args()

    head, tail = os.path.split(args.data_path)
    meshName = os.path.splitext(tail)[0]

    mesh = pv.read(args.data_path)
    mesh = mesh.compute_cell_sizes(length=False, area=False, volume=True)
    volumes = np.abs(np.asarray(mesh.cell_data["Volume"]))
    n_neg = int((np.asarray(mesh.cell_data["Volume"]) < 0).sum())
    if n_neg:
        print(f"{n_neg:,} elements had negative volume (inverted orientation); stored as absolute value.")
    mesh.cell_data["Volume"] = volumes
    mesh.cell_data['Centers'] = mesh.cell_centers().points

    out = os.path.join(head, "{}_centers_volumes.vtk".format(meshName))
    mesh.save(out)
    print(f"Saved {out}")
    print("The element volumes are: Mean: {0:.6g}, Median: {1:.6g}, Min: {2:.6g}, Max: {3:.6g}, Total: {4:.6g}".format(
        np.mean(volumes), np.median(volumes), np.min(volumes), np.max(volumes), np.sum(volumes)))

    if args.save_image:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import seaborn as sns

        f, (ax_box, ax_hist) = plt.subplots(2, sharex=True, gridspec_kw={"height_ratios": (.15, .85)})
        f.suptitle('Element volumes')
        sns.boxplot(x=volumes, ax=ax_box)
        sns.histplot(x=volumes, ax=ax_hist)
        ax_box.set(yticks=[])
        ax_hist.set_ylabel("Count", fontdict=dict(weight='bold'))
        ax_hist.set_xlabel("element volume", fontdict=dict(weight='bold'))
        for val, col, lab in [(np.median(volumes), 'g', 'Median'), (np.mean(volumes), 'r', 'Mean'),
                              (np.min(volumes), 'm', 'Min'), (np.max(volumes), 'y', 'Max')]:
            ax_hist.axvline(val, color=col, linestyle='dashed', linewidth=2, label=f'{lab}={val:.4g}')
        ax_hist.legend()
        sns.despine(ax=ax_hist)
        sns.despine(ax=ax_box, left=True)
        plt.savefig(os.path.join(head, "elemsvolumes_{}.png".format(meshName)), dpi=400)


if __name__ == '__main__':
    start = time.time()
    main()
    print("Total time was {} s".format(time.time() - start))
