README
 · MD
# Example: comparison of the SN-CR feedback runs
 
This example uses the `sn_cr_analysis` package to compare the three runs of the project (thermal feedback, thermal + CR feedback, thermal + CR feedback + CR losses).
 
## Requirements
 
- The package installed: `pip install -e .` from the root of the repository.
- The three simulations already run, with their `output_XXXXX/` folders in `Thermal_run/`, `Thermal_CR_run/` and `Thermal_CR_losses_run/`.
 
## Usage
 
From this folder:
 
```bash
python main.py
```
 
Options:
 
| Option | Default | Description |
|---|---|---|
| `--base` | `../..` | Folder containing the run folders |
| `--runs` | the three runs | Names of the run folders to compare (choose between Thermal_run, Thermal_CR_run and Thermal_CR_losses_run) |
| `--snaps` | `10 30 51` | Output numbers shown in the grids of maps (the last one is used for the SFR) |
| `--outdir` | `out` | Folder where the figures are saved |
 
Examples:
 
```bash
python main.py --snaps 5 25 51              # other times in the grids
python main.py --runs Thermal_CR_run Thermal_CR_losses_run --outdir out_cr # only the runs with CR
```
 
Run `python main.py --help` to see all the options.
 
## Output
 
In `out/`:
 
- `SFR.png`: star formation rate of the runs
- `Density_grid_face_on.png`, `Density_grid_edge_on.png`: gas density maps (one row per run, one column per output (i.e per time))
- `CR_energy_grid_face_on.png`, `CR_energy_grid_edge_on.png`: CR energy density maps
- `ratio_CR-thermal_grid_edge_on.png`: slices of the CR to thermal pressure ratio
- `CR_losses_effect_face_on.png`: e_CR(with losses) / e_CR(without losses)