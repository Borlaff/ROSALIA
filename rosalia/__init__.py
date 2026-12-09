"""
ROSALIA: ROman Sky Analyst for Low surface brightness Imaging & Astronomy

Alejandro S. Borlaff
NASA Ames Research Center, Moffett Field, 94035, California, USA.
a.s.borlaff@nasa.gov
"""

from importlib.metadata import version, PackageNotFoundError

# Exposing main ROSALIA functions

from .core import exposure

try:
    __version__ = version("rosalia-wfi")
except PackageNotFoundError:
   __version__ = "1.5.2"


__author__ = "Alejandro S. Borlaff"
__author_email__ = "a.s.borlaff@nasa.gov"
__description__ = "A software to calibrate the sky background of Space Telescope images"
__url__ = "https://github.com/Borlaff/ROSALIA"

from . import (
    albedo as albedo,
    astrometry as astrometry,
    attitude as attitude,
    bootima as bootima,
    constants as constants,
    core as core,
    correct as correct,
    detectors as detectors,
    gaia as gaia,
    gnu as gnu,
    horizons as horizons,
    inspector as inspector,
    hst as hst,
    irsa as irsa,
    ndi as ndi,
    mast as mast,
    plots as plots,
    mosaics as mosaics,
    psf as psf,
    render as render,
    roman as roman,
    sky as sky,
    skywalker as skywalker,
    sso as sso,
    telescopes as telescopes,
    tests as tests,
    thermal as thermal,
    utils as utils,
)


# Ensuring that the environment variable ROSALIACACHE is set and the directory exists
import os
from rosalia.utils import ensure_directory
from pathlib import Path

if os.environ.get("MAST_API_TOKEN") is None:
    print("You need a token to access MAST. Please set the environment variable MAST_API_TOKEN with your token.")
    print("Visit https://auth.mast.stsci.edu/token to get your token.")

if os.environ.get("ROSALIACACHE") is None:
    print("ROSALIA cache directory has not been created yet.")
    print("Setting a temporary cache directory to $HOME/rosalia_cache")
    print("")
    print("To avoid this message in the future, please create add a valid path to a ROSALIACACHE environment variable.")
    print("Example, add the following line to your .bashrc or .zshrc file:")
    print("export ROSALIACACHE=/path/to/rosalia/cache")
    print("")
    print("Stray-light models require NDI files to be downloaded and stored in the ROSALIACACHE directory.")
    print("Visit the rosalia.readthedocs.io for more information.")

    _ = ensure_directory(Path(os.getcwd()) / Path("rosalia_cache")) # Ensure the cache directory exists

else:
    _ = ensure_directory(os.environ.get("ROSALIACACHE")) # Ensure the cache directory exists

__all__ = [
    "utils",
    "astrometry",
    "bootima",
    "correct",
    "core",
    "detectors",
    "inspector",
    "horizons",
    "irsa",
    "ndi",
    "psf",
    "gaia",
    "gnu",
    "roman",
    "mosaics",
    "mast",
    "sky",
    "sso",
    "superback",
    "skywalker",
    "telescopes",
    "thermal",
    "tests",
    "constants",
    "plots",
    "albedo",
    "render",
    "attitude",
]