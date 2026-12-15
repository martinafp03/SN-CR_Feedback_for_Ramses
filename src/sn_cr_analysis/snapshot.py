"""Loading and handling of a RAMSES output with yt."""

from pathlib import Path

import yt

from . import physics

#: Adiabatic index of the (monoatomic) gas.
GAMMA_GAS = 5 / 3

#: Adiabatic index of the relativistic cosmic-ray fluid.
GAMMA_CR = 4 / 3

#: RAMSES field holding the thermal pressure.
THERMAL_PRESSURE_FIELD = ("ramses", "Pressure")

#: RAMSES field holding the cosmic-ray pressure (first non-thermal energy).
CR_PRESSURE_FIELD = ("ramses", "hydro_non_thermal_pressure_01")


class Snapshot:
    def __init__(self, run_dir, snap):
        self.run_dir = Path(run_dir)
        self.snap = int(snap)
        info_file = (
            self.run_dir / f"output_{self.snap:05d}" / f"info_{self.snap:05d}.txt"
        )
        if not info_file.is_file():
            raise FileNotFoundError(f"RAMSES output not found: {info_file}")
        self.ds = yt.load(str(info_file))
        self._all_data = None

    def __str__(self):
        return f"Snapshot {self.snap} of {self.run_dir.name} at t = {float(self.time.v):.1f} Myr"

    @property
    def all_data(self):
        """yt data container covering the whole simulation box."""
        if self._all_data is None:
            self._all_data = self.ds.all_data()
        return self._all_data

    @property
    def time(self):
        """Current time of the snapshot [Myr]."""
        return self.ds.current_time.in_units("Myr")

    @property
    def total_gas_mass(self):
        """Total gas mass in the box [Msun]."""
        ad = self.all_data
        return (ad["gas", "density"] * ad["index", "dx"] ** 3).sum().in_units("Msun")

    @property
    def has_cr(self):
        """True if the output contains a cosmic-ray energy field."""
        return CR_PRESSURE_FIELD in self.ds.field_list

    @property
    def thermal_energy(self):
        """Total thermal energy of the gas in the box [erg]."""
        ad = self.all_data
        e_th = physics.energy_density(ad[THERMAL_PRESSURE_FIELD], GAMMA_GAS)
        return (e_th * ad["index", "cell_volume"]).sum().in_units("erg")

    @property
    def cr_energy(self):
        """Total cosmic-ray energy in the box [erg] (0 for a run without CRs)."""
        if not self.has_cr:
            return self.ds.quan(0, "erg")
        ad = self.all_data
        p_cr = self.ds.arr(ad[CR_PRESSURE_FIELD].v, "code_pressure")
        e_cr = physics.energy_density(p_cr, GAMMA_CR)
        return (e_cr * ad["index", "cell_volume"]).sum().in_units("erg")

    @property
    def kinetic_energy(self):
        """Total kinetic energy of the gas in the box [erg]."""
        ad = self.all_data
        e_kin = ad["gas", "kinetic_energy_density"]
        return (e_kin * ad["index", "cell_volume"]).sum().in_units("erg")

    def star_formation_history(self, n_bins=100, t_min=-100.0):
        ad = self.all_data
        masses = ad["star", "particle_mass"].in_units("Msun").v
        birth_times = ad["star", "particle_birth_time"].in_units("yr").v
        t_max = self.ds.current_time.in_units("yr").v
        time, sfr = physics.star_formation_rate(
            masses, birth_times, t_min, t_max, n_bins=n_bins
        )
        return time / 1e6, sfr

    def add_cr_fields(self):
        if not self.has_cr:
            raise ValueError(f"{self.run_dir.name} has no cosmic-ray field")

        def _cr_pressure(data):
            # RAMSES non-thermal pressure is read without units by yt
            return data.ds.arr(data[CR_PRESSURE_FIELD].v, "code_pressure")

        def _thermal_energy_density(field, data):
            return physics.energy_density(data[THERMAL_PRESSURE_FIELD], GAMMA_GAS)

        def _cr_energy_density(field, data):
            return physics.energy_density(_cr_pressure(data), GAMMA_CR)

        def _cr_ratio(field, data):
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