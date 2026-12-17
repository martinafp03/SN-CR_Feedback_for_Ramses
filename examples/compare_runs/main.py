"""Make the comparison figures of the SN-CR feedback runs."""

import argparse
import os
import yt

from sn_cr_analysis import Snapshot, plotting

RUNS = ["Thermal_run", "Thermal_CR_run", "Thermal_CR_losses_run"]


def parse_args():
    """Read the options given in the terminal.
    
    Returns
    -------
    argparse.Namespace
        The options: "base", "runs", "snaps", "outdir" given in the terminal.
    """
    parser = argparse.ArgumentParser(
        description="Make the comparison figures of the SN-CR feedback runs."
    )
    parser.add_argument(
        "--base",
        default="../..",
        help="folder containing the run folders (default: ../..)",
    )
    parser.add_argument(
        "--runs",
        nargs="+",
        default=RUNS,
        help="names of the run folders to compare (Thermal_run, Thermal_CR_run, Thermal_CR_losses_run) (default: the three runs)",
    )
    parser.add_argument(
        "--snaps",
        nargs="+",
        type=int,
        default=[10, 30, 51],
        help="output numbers used in the grids of maps; the last one is "
        "used for the SFR (default: 10 30 51)",
    )
    parser.add_argument(
        "--outdir",
        default="out",
        help="folder where the figures are saved (default: out)",
    )
    return parser.parse_args()


def main():
    """Load the runs and make all the comparison figures."""
    args = parse_args()
    yt.set_log_level(40)  # hide the yt INFO messages

    run_dirs = [os.path.join(args.base, run) for run in args.runs]
    last_snap = args.snaps[-1]

    # Runs with cosmic rays (needed for the CR figures)
    cr_runs = [r for r in run_dirs if Snapshot(r, last_snap).has_cr]

    print("Star formation rate...")
    snapshots = [Snapshot(r, last_snap) for r in run_dirs]
    plotting.plot_sfr(snapshots, args.outdir)

    print("Density maps...")
    plotting.density_grid(run_dirs, args.snaps, args.outdir, axis="z")
    plotting.density_grid(run_dirs, args.snaps, args.outdir, axis="x")

    if cr_runs:
        print("Cosmic-ray maps...")
        plotting.cr_energy_grid(cr_runs, args.snaps, args.outdir, axis="z")
        plotting.cr_energy_grid(cr_runs, args.snaps, args.outdir, axis="x")
        plotting.cr_ratio_grid(cr_runs, args.snaps, args.outdir, axis="z")
        plotting.cr_ratio_grid(cr_runs, args.snaps, args.outdir, axis="x")

    print("Figures saved in", args.outdir)


if __name__ == "__main__":
    main()