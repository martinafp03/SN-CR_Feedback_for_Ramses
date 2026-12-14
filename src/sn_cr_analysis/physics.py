"""Physical quantities for the cosmic-ray supernova feedback model."""

import numpy as np

def energy_density(pressure, gamma):
    return pressure / (gamma - 1)

def star_formation_rate(masses, birth_times, t_min, t_max, n_bins=100):
    masses=np.asarray(masses, dtype=float)
    birth_times = np.asarray(birth_times, dtype=float)
    if masses.shape != birth_times.shape:
        raise ValueError("Masses and birth_times must have the same shape.")
    if t_max <= t_min:
        raise ValueError("t_max must be greater than t_min.")
    if n_bins <= 0:
        raise ValueError("n_bins must be a positive integer.")
    mass_per_bin, edges = np.histogram( birth_times, bins=n_bins, range=(t_min, t_max), weights=masses)
    time = (edges[:-1] + edges[1:]) / 2
    sfr = mass_per_bin / np.diff(edges)
    return time, sfr