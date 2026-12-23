"""Expose the same PACE scene writer used by the Python wrapper.

Within a source checkout use its shared module. Copied generators can instead
use an installed rtsos package. NetCDF4/HDF5 writing uses the wrapper's existing
xarray, numpy, and netCDF4 dependencies.
"""
from pathlib import Path
import sys

_source_root = next(
    (parent / 'src' for parent in Path(__file__).resolve().parents
     if (parent / 'src/rtsos/pace_input.py').is_file()),
    None,
)
if _source_root is not None:
    sys.path.insert(0, str(_source_root))

from rtsos.pace_input import input_filename, write_hdf5_input, write_pace_input, land_spectrum_header

from rtsos.pace_batch import case_filenames, write_batch_input
