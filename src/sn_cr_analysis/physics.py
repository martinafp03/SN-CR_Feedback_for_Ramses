"""Physical quantities for the cosmic-ray supernova feedback model."""

import numpy as np

def energy_density(pressure, gamma):
    """Compute the energy density of a fluid from its pressure.
    
    Parameters
    ----------
    pressure : float or array-like
        The pressure of the fluid.
    gamma : float
        The adiabatic index of the fluid.

    Returns
    -------
    float or array-like
        The energy density of the fluid.
    
    Examples
    --------
    >>> round(energy_density(pressure=1.0, gamma=5/3), 6)
    1.5
    """
    return pressure / (gamma - 1)

def star_formation_rate(masses, birth_times, t_min, t_max, n_bins=100):
    """Compute the star formation rate from the star particles.
    
    Parameters
    ----------
    masses : array-like
        The masses of the star particles. [Msun]
    birth_times : array-like
        The birth times of the star particles. [yr]
    t_min, t_max : float
        Time range of the histogram. [yr]
    n_bins : int, optional
        Number of bins for the histogram. Default is 100.
    
    Returns
    -------
    time : numpy.ndarray
        Centres of the time bins. [yr]
    sfr : numpy.ndarray
        Star formation rate in each time bin. [Msun/yr]
    
    Raises
    ------
    ValueError
        If the input arrays have different shapes, if t_min is greater than t_max, or if the number of bins is negative.

    Examples
    --------
    >>> time, sfr = star_formation_rate([1., 2.], [0.5, 1.5], 0., 2., n_bins=2)
    >>> time
    array([0.5, 1.5])
    >>> sfr
    array([1., 2.])
    """
    masses=np.asarray(masses, dtype=float)
    birth_times = np.asarray(birth_times, dtype=float)
    if masses.shape != birth_times.shape:
        raise ValueError("Masses and birth_times must have the same shape.")
    if t_max <= t_min:
        raise ValueError("t_max must be greater than t_min.")
    if n_bins <= 0:
        raise ValueError("n_bins must be a positive integer.")
    mass_per_bin, edges = np.histogram(birth_times, bins=n_bins, range=(t_min, t_max), weights=masses)
    time = (edges[:-1] + edges[1:]) / 2
    sfr = mass_per_bin / np.diff(edges)
    return time, sfr