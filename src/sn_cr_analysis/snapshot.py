"""Loading and handling of a RAMSES output with yt."""

from pathlib import Path
import yt

from . import physics

# Adiabatic index of the (monoatomic) gas.
GAMMA_GAS = 5 / 3

# Adiabatic index of cosmic rays.
GAMMA_CR = 4 / 3

# RAMSES field holding the thermal pressure.
THERMAL_PRESSURE_FIELD = ("ramses", "Pressure")

# RAMSES field holding the cosmic-ray pressure (first non-thermal energy).
CR_PRESSURE_FIELD = ("ramses", "hydro_non_thermal_pressure_01")


class Snapshot:
    """A RAMSES output shapshot loaded with yt. 
    Parameters
    ----------
    run_dir : str
        Folder of the run, containing the output_* folders.
    snap : int 
        Number of the output to load.
    
    Attributes
    ----------
    run_dir : pathlib.Path
        Folder of the run.
    snap : int
        Number of the output.
    ds: yt dataset
        The loaded yt dataset.
    
    Raises
    ------
    FileNotFoundError
        If the output does not exist.
    """

    def __init__(self, run_dir, snap):
        self.run_dir = Path(run_dir)
        self.snap = int(snap)
        info_file = (self.run_dir / f"output_{self.snap:05d}" / f"info_{self.snap:05d}.txt")
        if not info_file.is_file():
            raise FileNotFoundError(f"RAMSES output not found: {info_file}")
        self.ds = yt.load(str(info_file))

    @property
    def time(self):
        """Current time of the snapshot [Myr]."""
        return self.ds.current_time.in_units("Myr")

    @property
    def has_cr(self):
        """True if the output contains a cosmic-ray energy field."""
        return CR_PRESSURE_FIELD in self.ds.field_list

    def star_formation_history(self, n_bins=100, t_min=-100.0):
        """Star formation rate as a function of time, up to this snapshot.
        Parameters
        ----------
        n_bins : int, optional
            Number of time bins. Default is 100.
        t_min : float, optional
            Start of the time range [yr]. Default is -100.0, which means 100 years before the first star formation.
        
        Returns
        -------
        time : numpy.ndarray
            Centres of the times bins [Myr].
        sfr : numpy.ndarray
            Star formation rate in each time bin [Msun/yr]."""
        ad = self.ds.all_data()
        masses = ad["star", "particle_mass"].in_units("Msun").v
        birth_times = ad["star", "particle_birth_time"].in_units("yr").v
        t_max = self.ds.current_time.in_units("yr").v
        time, sfr = physics.star_formation_rate(
            masses, birth_times, t_min, t_max, n_bins=n_bins
        )
        return time / 1e6, sfr

    def add_cr_fields(self):
        """Add the derived energy fields to the yt dataset.
        The new fields are:
        - ("gas", "thermal_energy_density") [erg/cm**3]
        - ("gas", "cosmic_ray_energy_density") [erg/cm**3]
        - ("gas", "cr_ratio")

        Raises
        ------
        ValueError
            If the snapshot does not contain a cosmic-ray field.
        
        """
        if not self.has_cr:
            raise ValueError(f"{self.run_dir.name} has no cosmic-ray field")

        def _cr_pressure(data):
            """CR pressure with its units."""
            return data.ds.arr(data[CR_PRESSURE_FIELD].v, "code_pressure")

        def _thermal_energy_density(field, data):
            """Thermal energy density of the gas."""
            return physics.energy_density(data[THERMAL_PRESSURE_FIELD], GAMMA_GAS)

        def _cr_energy_density(field, data):
            """Cosmic-ray energy density."""
            return physics.energy_density(_cr_pressure(data), GAMMA_CR)

        def _cr_ratio(field, data):
            """Ratio of the CR pressure to the thermal pressure."""
            return _cr_pressure(data) / data[THERMAL_PRESSURE_FIELD]

        for name, function, units in [
            ("thermal_energy_density", _thermal_energy_density, "erg/cm**3"),
            ("cosmic_ray_energy_density", _cr_energy_density, "erg/cm**3"),
            ("cr_ratio", _cr_ratio, ""),
        ]:
            self.ds.add_field(
                ("gas", name),
                function=function,
                units=units,
                sampling_type="cell",
                force_override=True,
            )