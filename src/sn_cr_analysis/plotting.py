"""Figures for the SN-CR feedback simulations."""

import os
import matplotlib.pyplot as plt
import numpy as np
import yt
from matplotlib.colors import LogNorm

from .snapshot import Snapshot

# Titles of the figures for each run
plot_titles = {
    "Thermal_run": "Thermal Feedback",
    "Thermal_CR_run": "Thermal + CR Feedback",
    "Thermal_CR_losses_run": "Thermal + CR Feedback + CR losses",
}

# Name of the view for each projection axis
views = {"z": "face_on", "x": "edge_on"}


def get_title(snapshot):
    """Return the title of the run of a snapshot.
    
    Parameters
    ----------
    snapshot : Snapshot
        A snapshot of one of the runs.
    
    Returns
    -------
    str
        The title given in "plot_titles", or the name of the run folder if the run is not listed there.
    """
    name = snapshot.run_dir.name
    return plot_titles.get(name, name)


def plot_sfr(snapshots, path_to_save_plots):
    """Plot the star formation rate of several runs on the same graph.
    
    Parameters
    ----------
    snapshots : list of Snapshot
        One snapshot per run, usually the last output of each run.
    path_to_save_plots : str
        Folder where the figure "SFR.png" will be saved (created if needed).
    """

    os.makedirs(path_to_save_plots, exist_ok=True)
    fig = plt.figure()
    for snapshot in snapshots:
        time, sfr = snapshot.star_formation_history()
        plt.plot(time, sfr, label=get_title(snapshot))
    plt.title("Star formation rate")
    plt.xlabel("Time  [Myr]")
    plt.ylabel(r"SFR  [M$_\odot$ yr$^{-1}$]")
    plt.legend()
    fig.savefig(os.path.join(path_to_save_plots, "SFR.png"))
    plt.close(fig)


def get_image(
    snapshot,
    field,
    axis,
    width,
    weight_field=None,
    method="integrate",
    is_slice=False,
    resolution=400,
):
    """Compute a 2D image of a field, centred on the box centre.
    
    Parameters
    ----------
    snapshot : Snapshot
        The snapshot to image.
    field: tuple of str
        yt field to image, ex: ("gas", "density"). 
    axis : str
        Line of sight: "z" (face-on) or "x" (edge-on).
    width : float
        Width of the image in kpc.
    weight_field : tuple of str, optional
        Weight of the projection. Default is None (no weighting).
    method : str, optional
        Projection method of yt, ex: "integrate" (default) or "max".
    is_slice: bool, optional
        If True, take a slice through the centre instead of a projection.
    resolution: int, optional
        Number of pixels on each side. Default is 400.

    Returns
    -------
    numpy.ndarray
        Image of shape (resolution, resolution) of the field.
    """
    ds = snapshot.ds
    center = ds.domain_center
    if is_slice:
        data = ds.slice(axis, center[ds.coordinates.axis_id[axis]])
    else:
        data = ds.proj(field, axis, weight_field=weight_field, method=method)
    frb = data.to_frb((width, "kpc"), resolution, center=center)
    return np.array(frb[field])


def plot_grid(snapshots, images, width, cmap, label, filename, zlim=None):
    """Draw a grid of images (one row per run, one column per time) and save it.
    
    Parameters
    ----------
    snapshots : list of list of Snapshot
        snapshots[i][j] is the snapshot of run i at time j.
    images : list of list of numpy.ndarray
        images[i][j] is the image of run i at time j.
    width : float
        Width of the images in kpc.
    cmap : str
        Name of the matplotlib colormap to use.
    label : str
        Label of the colorbar.
    filename : str
        Path to save the figure.
    zlim : tuple of float, optional
        Limits of the colorbar, shared by all the panels. Default: from the largest value of all the images down to 6 orders of magnitude below it.

    """
    if zlim is None:
        vmax = np.nanmax([np.nanmax(image) for row in images for image in row])
        zlim = (vmax / 1e6, vmax)
    vmin, vmax = zlim

    n_rows, n_cols = len(images), len(images[0])
    fig, axes = plt.subplots(
        n_rows,
        n_cols,
        figsize=(3.5 * n_cols + 1, 3.3 * n_rows),
        sharex=True,
        sharey=True,
        squeeze=False,
        constrained_layout=True,
    )
    extent = [-width / 2, width / 2, -width / 2, width / 2]
    for i in range(n_rows):
        for j in range(n_cols):
            im = axes[i, j].imshow(
                images[i][j],
                origin="lower",
                extent=extent,
                cmap=cmap,
                norm=LogNorm(vmin, vmax),
            )
            axes[i, j].set_title(f"t = {snapshots[i][j].time.v:.0f} Myr")
        axes[i, 0].set_ylabel(get_title(snapshots[i][0]) + "\n[kpc]")
    for j in range(n_cols):
        axes[-1, j].set_xlabel("[kpc]")
    fig.colorbar(im, ax=axes, label=label)
    fig.savefig(filename, dpi=150)
    plt.close(fig)


def density_grid(run_dirs, snaps, path_to_save_plots, axis="z"):
    """Grid of gas density maps: one row per run, one column per output.
    Each panel shows the maximum gas density along the line of sight.
    
    Parameters
    ----------
    run_dirs : list of str
        Folders of the runs to compare.
    snaps : list of int
        Numbers of the outputs to compare.
    path_to_save_plots : str
        Folder where the figure will be saved (created if needed).
    axis : str, optional
        Line of sight: default "z" (face-on), "x" (edge-on).
    """
    os.makedirs(path_to_save_plots, exist_ok=True)
    field = ("gas", "density")
    snapshots, images = [], []
    for run_dir in run_dirs:
        row = [Snapshot(run_dir, snap) for snap in snaps]
        snapshots.append(row)
        images.append([get_image(s, field, axis, 8, method="max") for s in row])
    plot_grid(
        snapshots,
        images,
        8,
        "viridis",
        r"Density  [g cm$^{-3}$]",
        os.path.join(path_to_save_plots, "Density_grid_" + views[axis] + ".png"),
    )


def cr_energy_grid(run_dirs, snaps, path_to_save_plots, axis="z"):
    """Grid of CR energy density maps: one row per run, one column per output.
    Each panel shows the density-weighted projection of the CR energy density.

    Parameters
    ----------
    run_dirs : list of str
        Folders of the runs to compare (they must contain cosmic rays).
    snaps : list of int
        Numbers of the outputs to show.
    path_to_save_plots : str
        Folder where the figure will be saved (created if needed).
    axis : str, optional
        Line of sight: default "z" (face-on), "x" (edge-on). 
    
    """
    os.makedirs(path_to_save_plots, exist_ok=True)
    field = ("gas", "cosmic_ray_energy_density")
    snapshots, images = [], []
    for run_dir in run_dirs:
        row = [Snapshot(run_dir, snap) for snap in snaps]
        for s in row:
            s.add_cr_fields()
        snapshots.append(row)
        images.append(
            [get_image(s, field, axis, 8, weight_field=("gas", "density")) for s in row]
        )
    plot_grid(
        snapshots,
        images,
        8,
        "inferno",
        r"$e_\mathrm{CR}$  [erg cm$^{-3}$]",
        os.path.join(path_to_save_plots, "CR_energy_grid_" + views[axis] + ".png"),
    )


def cr_ratio_grid(run_dirs, snaps, path_to_save_plots, axis="x"):
    """Grid of slices of P_CR / P_th: one row per run, one column per output.
    The colorbar goes from 1e-3 to 1e3, so that white means P_CR = P_th, red means P_CR > P_th, and blue means P_CR < P_th.
    
    Parameters
    ----------
    run_dirs : list of str
        Folders of the runs to compare (they must contain cosmic rays).
    snaps : list of int
        Numbers of the outputs to show.
    path_to_save_plots : str
        Folder where the figure will be saved (created if needed).
    axis : str, optional
        Line of sight: default "x" (edge-on), "z" (face-on). 
    """
    os.makedirs(path_to_save_plots, exist_ok=True)
    field = ("gas", "cr_ratio")
    snapshots, images = [], []
    for run_dir in run_dirs:
        row = [Snapshot(run_dir, snap) for snap in snaps]
        for s in row:
            s.add_cr_fields()
        snapshots.append(row)
        images.append([get_image(s, field, axis, 6, is_slice=True) for s in row])
    plot_grid(
        snapshots,
        images,
        6,
        "RdBu_r",
        r"$P_\mathrm{CR} / P_\mathrm{th}$",
        os.path.join(
            path_to_save_plots, "ratio_CR-thermal_grid_" + views[axis] + ".png"
        ),
        zlim=(1e-3, 1e3),
    )
