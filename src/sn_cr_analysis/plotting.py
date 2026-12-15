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
    name = snapshot.run_dir.name
    return plot_titles.get(name, name)


def density_projection(snapshot, path_to_save_plots, axis="z"):
    os.makedirs(path_to_save_plots, exist_ok=True)
    p = yt.ProjectionPlot(
        snapshot.ds, axis, ("gas", "density"), width=(8, "kpc"), method="max"
    )
    p.set_unit(("gas", "density"), "g/cm**3")
    p.set_figure_size(5)
    p.annotate_title(get_title(snapshot))
    p.save(os.path.join(path_to_save_plots, "Density_" + views[axis] + ".png"))


def cr_energy_projection(snapshot, path_to_save_plots, axis="z"):
    os.makedirs(path_to_save_plots, exist_ok=True)
    snapshot.add_cr_fields()
    field = ("gas", "cosmic_ray_energy_density")
    p = yt.ProjectionPlot(
        snapshot.ds, axis, field, weight_field=("gas", "density"), width=(8, "kpc")
    )
    p.annotate_title(get_title(snapshot))
    p.save(os.path.join(path_to_save_plots, "CR_energy_" + views[axis] + ".png"))


def cr_ratio_slice(snapshot, path_to_save_plots, axis="x", zlim=(1e-3, 1e3)):
    os.makedirs(path_to_save_plots, exist_ok=True)
    snapshot.add_cr_fields()
    field = ("gas", "cr_ratio")
    p = yt.SlicePlot(snapshot.ds, axis, field, width=(6, "kpc"))
    p.set_zlim(field, zlim[0], zlim[1])
    p.set_cmap(field, "RdBu_r")
    p.annotate_title(get_title(snapshot))
    p.save(os.path.join(path_to_save_plots, "ratio_CR-thermal_" + views[axis] + ".png"))


def plot_sfr(snapshots, path_to_save_plots):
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
    ds = snapshot.ds
    center = ds.domain_center
    if is_slice:
        data = ds.slice(axis, center[ds.coordinates.axis_id[axis]])
    else:
        data = ds.proj(field, axis, weight_field=weight_field, method=method)
    frb = data.to_frb((width, "kpc"), resolution, center=center)
    return np.array(frb[field])


def plot_grid(snapshots, images, width, cmap, label, filename, zlim=None):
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


def cr_losses_effect_grid(
    run_no_losses, run_losses, snaps, path_to_save_plots, axis="z"
):
    os.makedirs(path_to_save_plots, exist_ok=True)
    field = ("gas", "cosmic_ray_energy_density")
    row, ratios = [], []
    for snap in snaps:
        s_no = Snapshot(run_no_losses, snap)
        s_yes = Snapshot(run_losses, snap)
        s_no.add_cr_fields()
        s_yes.add_cr_fields()
        image_no = get_image(s_no, field, axis, 8, weight_field=("gas", "density"))
        image_yes = get_image(s_yes, field, axis, 8, weight_field=("gas", "density"))
        row.append(s_yes)
        ratios.append(image_yes / image_no)
    plot_grid(
        [row],
        [ratios],
        8,
        "RdBu_r",
        r"$e_\mathrm{CR}$ (losses) / $e_\mathrm{CR}$ (no losses)",
        os.path.join(path_to_save_plots, "CR_losses_effect_" + views[axis] + ".png"),
        zlim=(1e-2, 1e2),
    )