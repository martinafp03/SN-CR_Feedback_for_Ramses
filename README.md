# SN-CR Feedback for RAMSES

A simple model of **cosmic-ray (CR) supernova feedback** for the adaptive mesh refinement code [RAMSES](https://github.com/ramses-organisation/ramses), with Python tools to analyse and compare isolated dwarf disc galaxy simulations run with and without cosmic rays.

This project was developed for the course *Scientific Software Development* (M2 Physique, ENS de Lyon).

---

## Overview

Supernovae (SNe) release energy both as thermal energy and as cosmic rays. In standard RAMSES runs, SN feedback is purely thermal. This project adds a CR component to the SN feedback and models the CR energy losses due to interactions with the gas.

The model is built on top of the RAMSES tutorial [*Idealised Disc Galaxy*](https://ramses-tutorials.readthedocs.io/en/latest/Idealised-Disc-Galaxy/tuto_disc.html): an isolated dwarf galaxy whose initial conditions are generated with [DICE](https://bitbucket.org/vperret/dice).

**Scientific goals**

- Implement a simple model of SN CR feedback in RAMSES.
- Compare gas density maps in simulations **with and without CRs**.
- Study the influence of **CR energy losses (dissipation)** on the CR energy maps.

### Physical model

The CR energy is stored in a non-thermal energy variable of RAMSES (`NENER=1`).

**1. CR injection.** At each SN event, a fraction $f_\mathrm{CR}$ of the thermal energy released by the SN is deposited as CR energy in the host cell:

$$
\Delta E_\mathrm{CR} = f_\mathrm{CR} \, E_\mathrm{th,SN}, \qquad f_\mathrm{CR} = 0.1 .
$$

**2. CR energy losses.** CRs lose energy through Coulomb interactions and hadronic collisions with the gas, at a rate proportional to the electron density $n_e$:

$$
\frac{\mathrm{d}e_\mathrm{CR}}{\mathrm{d}t} = -(\Lambda_c + \Lambda_h)\, n_e \, e_\mathrm{CR},
\qquad n_e = 1.16\, n_\mathrm{H},
$$

with $\Lambda_c = 1.65\times10^{-16}\ \mathrm{cm^3\,s^{-1}}$ (Coulomb) and $\Lambda_h = 5.86\times10^{-16}\ \mathrm{cm^3\,s^{-1}}$ (hadronic), following Guo & Oh (2008). This equation is integrated exactly over each cooling time step $\Delta t$:

$$
e_\mathrm{CR}(t+\Delta t) = e_\mathrm{CR}(t)\, \exp\!\left[-(\Lambda_c + \Lambda_h)\, n_e\, \Delta t\right].
$$

**3. Gas heating.** All the Coulomb losses and 1/6 of the hadronic losses are transferred to the thermal energy of the gas; the rest is lost from the system (radiated). The fraction of the lost CR energy given back to the gas is therefore

$$
f_\mathrm{heat} = \frac{\Lambda_c + \Lambda_h/6}{\Lambda_c + \Lambda_h}.
$$

CR transport (diffusion, streaming) is **not** included in this model.

---

## Repository structure

```
SN-CR_Feedback_for_Ramses/
├── ramses/patch/SN-CR/          # Modified RAMSES Fortran routines (the CR patch)
│   ├── amr_parameters.f90       #   declaration of the new parameters
│   ├── read_hydro_params.f90    #   reading of the new parameters from the namelist
│   ├── feedback.f90             #   CR energy injection by SNe
│   └── cooling_fine.f90         #   CR energy losses and gas heating
├── Thermal_run/                 # Reference run: thermal SN feedback only
│   ├── setup.nml
│   └── run_parallel
├── Thermal_CR_run/              # Thermal + CR feedback, no CR losses
│   ├── setup.nml
│   └── run_parallel
├── Thermal_CR_losses_run/       # Thermal + CR feedback + CR losses
│   ├── setup.nml
│   └── run_parallel
└── plots/
    └── plots.py                 # Analysis and figures (yt, matplotlib)
```

All modifications to the original RAMSES routines are marked with the comment `(Martina)` in the Fortran files.

---

## Requirements

- A Fortran and a C compiler (e.g. GCC) and an MPI library (e.g. OpenMPI)
- `cmake`, [GSL](https://www.gnu.org/software/gsl/) and [FFTW3](https://www.fftw.org/), needed to compile DICE
- Python ≥ 3.9 with `numpy`, `yt` and `matplotlib`

<!-- TODO: replace with `conda env create -f environment.yml` / `pip install -r requirements.txt` once these files are added -->

---

## Installation

The installation follows the RAMSES tutorial [*Idealised Disc Galaxy*](https://ramses-tutorials.readthedocs.io/en/latest/Idealised-Disc-Galaxy/tuto_disc.html). Steps 1 to 3 set up RAMSES, DICE and the initial conditions as in the tutorial; steps 4 to 7 add this project on top of it.

### 1. Get the RAMSES tutorials and RAMSES

```bash
git clone https://github.com/ramses-organisation/ramses-tutorials
cd ramses-tutorials/Idealised-Disc-Galaxy/
git clone https://github.com/ramses-organisation/ramses
```

In the following, `<tutorial>` denotes the path to `ramses-tutorials/Idealised-Disc-Galaxy/`.

### 2. Install DICE

From `<tutorial>`:

```bash
git clone https://bitbucket.org/vperret/dice
cd dice
mkdir build
cd build
cmake ..
make
make install
```

Depending on your compiler and CMake versions, you may need to add `-DCMAKE_C_FLAGS="-fcommon"` and/or `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` to the `cmake ..` command. The DICE executable is `<tutorial>/dice/build/bin/dice`.

### 3. Generate the initial conditions

The DICE configuration file of the dwarf galaxy is provided by the tutorial in `<tutorial>/ICs/dwarf_galaxy/`:

```bash
cd <tutorial>/ICs/dwarf_galaxy
<tutorial>/dice/build/bin/dice dwarf_galaxy.config
```

This takes a few minutes and creates, in the same folder, the files `dwarf_galaxy.params.rzN` (N = 1–5) and **`dwarf_galaxy.g2`**, the initial conditions read by RAMSES.

### 4. Clone this repository

Anywhere on your machine (for instance next to `ramses-tutorials/`):

```bash
git clone git@github.com:martinafp03/SN-CR_Feedback_for_Ramses.git
cd SN-CR_Feedback_for_Ramses
```

### 5. Add the SN-CR patch to RAMSES

Copy the patch into the `patch/` directory of the RAMSES code cloned in step 1:

```bash
cp -r ramses/patch/SN-CR <tutorial>/ramses/patch/
```

### 6. Link the initial conditions

Each run is launched from its own folder (e.g. `Thermal_CR_losses_run/`) and reads the initial conditions from `../ICs/dwarf_galaxy/dwarf_galaxy.g2`, i.e. from an `ICs/` folder at the root of this repository. From the root of this repository, either link or copy the folder generated in step 3:

```bash
ln -s <tutorial>/ICs ICs        # symbolic link (recommended)
# or
cp -r <tutorial>/ICs ICs        # copy
```

The `ICs/` folder is not tracked by git.

### 7. Compile RAMSES

Compile one executable per configuration, from the RAMSES `bin/` directory (`<path-to-ramses>` = `<tutorial>/ramses`):

```bash
cd <path-to-ramses>/bin

# Thermal feedback only (reference run)
make clean
make NDIM=3 MPI=1 EXEC=ramses

# Thermal + CR feedback
make clean
make NDIM=3 MPI=1 PATCH=../patch/SN-CR NENER=1 EXEC=ramses-thermal-CR

# Thermal + CR feedback + CR losses
make clean
make NDIM=3 MPI=1 PATCH=../patch/SN-CR NENER=1 EXEC=ramses-thermal-CR-losses
```

This produces `ramses3d`, `ramses-thermal-CR3d` and `ramses-thermal-CR-losses3d` in `<path-to-ramses>/bin/`. No DICE patch is needed: recent versions of RAMSES read DICE initial conditions natively.

### 8. Python environment

```bash
conda create -n ramses-env python numpy yt matplotlib -c conda-forge
conda activate ramses-env
```

---

## Usage

### Simulations

Three configurations are provided. Each run directory contains a `setup.nml` namelist and a `run_parallel` file with the compilation and launch commands.

| Run | Patch | `NENER` | `f_cr` | `cr_losses` | Executable |
|---|---|---|---|---|---|
| `Thermal_run` | – | 0 | – | – | `ramses3d` |
| `Thermal_CR_run` | `SN-CR` | 1 | 0.1 | `.false.` | `ramses-thermal-CR3d` |
| `Thermal_CR_losses_run` | `SN-CR` | 1 | 0.1 | `.true.` | `ramses-thermal-CR-losses3d` |

**Run** (example for the run with CR losses):

```bash
cd Thermal_CR_losses_run
mpirun -np 32 <path-to-ramses>/bin/ramses-thermal-CR-losses3d setup.nml > run.log &
```

Adapt `-np` to the number of available cores. 

Each simulation runs for 250 Myr and writes an output every 5 Myr (`output_XXXXX/` directories in the run folder).

### New namelist parameters

The patch adds the following parameters to the `&FEEDBACK_PARAMS` block:

| Parameter | Type | Default | Description |
|---|---|---|---|
| `f_cr` | real | `0.1` | Fraction of the SN thermal energy injected as CR energy |
| `cr_losses` | logical | `.false.` | Activate CR energy losses in `cooling_fine.f90` |
| `lambda_c` | real | `1.65d-16` | Coulomb loss coefficient [cm³ s⁻¹] |
| `lambda_h` | real | `5.86d-16` | Hadronic loss coefficient [cm³ s⁻¹] |

### Analysis

`plots/plots.py` reads a RAMSES output with yt and produces:

- a face-on gas density projection (`Density_face_on.png`);
- the star formation history (`SFR.png`);
- for the CR runs: face-on and edge-on CR energy density projections (`CR_energy_face_on.png`, `CR_energy_edge_on.png`) and an edge-on slice of the CR-to-thermal pressure ratio (`ratio_CR-thermal_edge_on.png`).

Set the run name (`name`), the snapshot number (`snap`) and the paths at the top of the script, then run:

```bash
python plots/plots.py
```

Figures are saved in `plots/plots_<run_name>/`.

<!-- TODO: replace with the command-line interface once argparse is implemented, e.g.
python plots/plots.py --run Thermal_CR_losses_run --snap 51
-->

<!-- TODO: add a result figure, e.g. density maps with / without CRs
![Density maps with and without CRs](docs/images/density_comparison.png)
-->

---

## License

<!-- TODO: choose a license -->

---

## References

- Guo, F. & Oh, S. P. (2008), *Feedback heating by cosmic rays in clusters of galaxies*, MNRAS, 384, 251.

---

## Acknowledgements

I thank **Jérémy Fensch** (CRAL) for his guidance throughout this project. This work is based on the RAMSES tutorial *Idealised Disc Galaxy* and uses the DICE initial conditions generator.

## Author

**Maria Martina Fernandez Pra Baldi**, M2 Physique, ENS de Lyon. GitHub: [@martinafp03](https://github.com/martinafp03)
