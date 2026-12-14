"""Analysis tools for RAMSES simulations with cosmic-ray supernova feedback."""

from importlib.metadata import version

from .snapshot import Snapshot

__all__ = ["Snapshot"]
__version__ = version("sn_cr_analysis")  # read from pyproject.toml
