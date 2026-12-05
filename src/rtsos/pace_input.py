"""Shared single-scene PACE inputs: xarray coordinates in NetCDF4/HDF5.

The wrapper expands sweep dimensions before calling this writer. Standalone
inputs use exactly the same names and storage, and can be opened with xarray.
"""
import math
from dataclasses import fields
from pathlib import Path

import numpy as np
import xarray as xr

from .parameters import Parameters

INPUT_FORMAT_VERSION = 3
HDF5_INPUT_FORMATS = ('h5', 'hdf5', 'hdf', 'nc')
LAND_SPECTRAL_DIM = 'land_wavelength_nm'
LAND_SPECTRAL_FIELDS = ('land_fiso', 'land_fvol', 'land_fgeo', 'land_Bpol',
                        'land_n_real', 'land_n_imag')
LAND_SPECTRAL_NAMES = (LAND_SPECTRAL_DIM, *LAND_SPECTRAL_FIELDS)



def input_filename(filestrbase, input_format, use_user_whitecap_fraction=False,
                   whitecap_fraction=None):
    """Choose an input suffix and keep prescribed runs distinct."""
    fmt = input_format.lower().lstrip('.')
    if fmt not in ('txt', *HDF5_INPUT_FORMATS):
        raise ValueError("input_format must be 'txt', 'h5', 'hdf5', 'hdf', or 'nc'")
    if use_user_whitecap_fraction:
        if fmt == 'txt':
            raise ValueError("User whitecap fraction requires HDF5 input; select input_format='h5'")
        fraction = _fraction(whitecap_fraction)
        filestrbase += f'_fwc_{fraction:.8g}'
    return 'input_ps_' + filestrbase + '.' + fmt, filestrbase


def _fraction(value):
    if value is None or not math.isfinite(float(value)) or not 0 <= float(value) <= 1:
        raise ValueError('Whitecap_Fraction must be a finite number between 0 and 1')
    return float(value)


def prepare_pace_input(parameters, wind_vector=None,
                       use_user_whitecap_fraction=None, whitecap_fraction=None):
    """Normalize a scalar scene without changing the caller's dataset.

    Wind_Direction (degrees, blows toward) is canonical; NaN means isotropic.
    Wind_X/Wind_Y are accepted as legacy aliases and converted to that angle.
    Optional whitecap settings default to the existing wind parameterization.
    """
    if isinstance(parameters, xr.Dataset):
        source = parameters.variables
        global_attrs = parameters.attrs.copy()
    else:
        source = parameters
        global_attrs = {}
    coords = {}
    spectrum = {}
    metadata = {item.name: dict(item.metadata) for item in fields(Parameters)}
    for name, value in source.items():
        if name in LAND_SPECTRAL_NAMES:
            spectrum[name] = value
            continue
        if isinstance(value, (xr.DataArray, xr.Variable)):
            item_attrs = value.attrs.copy()
            value = value.values
        else:
            item_attrs = {}
        if np.ndim(value) != 0:
            raise ValueError(f'PACE input {name} must be scalar; use the wrapper to expand sweep dimensions')
        value = np.asarray(value).item()
        if isinstance(value, (bool, np.bool_)):
            value = np.int32(value)
        if isinstance(value, Path):
            value = str(value)
        attrs = metadata.get(name, {}).copy()
        dtype = attrs.pop('dtype', None)
        attrs.pop('dim', None)
        attrs.update(item_attrs)
        if dtype is not None and np.issubdtype(dtype, np.integer):
            number = float(value)
            limits = np.iinfo(dtype)
            if not math.isfinite(number) or number != round(number) or not limits.min <= number <= limits.max:
                raise ValueError(f'PACE input {name} must be an integer in range')
        coords[name] = xr.DataArray(np.asarray(value, dtype=dtype), attrs=attrs)
    scene = xr.Dataset(coords=coords, attrs=global_attrs)
    if spectrum:
        spectrum = validate_land_spectrum(spectrum)
        scene = scene.assign_coords({LAND_SPECTRAL_DIM: xr.DataArray(
            spectrum[LAND_SPECTRAL_DIM], dims=LAND_SPECTRAL_DIM,
            attrs={'units': 'nm', 'long_name': 'Land surface spectral wavelength'})})
        for name in LAND_SPECTRAL_FIELDS:
            scene[name] = xr.DataArray(spectrum[name], dims=LAND_SPECTRAL_DIM)

    ocean = int(scene['OCEAN_CASE_SELECT'].item()) >= 0
    version = scene.get('Input_Format_Version', xr.DataArray(1)).item()
    if version not in (1, 2, INPUT_FORMAT_VERSION):
        raise ValueError('Unsupported Input_Format_Version')
    scene = scene.assign_coords(Input_Format_Version=np.int32(INPUT_FORMAT_VERSION))
    if use_user_whitecap_fraction is None:
        flag = scene.get('Use_User_Whitecap_Fraction', xr.DataArray(0)).item()
    else:
        flag = use_user_whitecap_fraction
    if flag not in (0, 1):
        raise ValueError('Use_User_Whitecap_Fraction must be 0 or 1')
    flag_attrs = {k: v for k, v in metadata['Use_User_Whitecap_Fraction'].items() if k != 'dtype'}
    scene = scene.assign_coords(Use_User_Whitecap_Fraction=xr.DataArray(np.int32(flag), attrs=flag_attrs))
    if flag:
        if not ocean:
            raise ValueError('User whitecap fraction is only available for ocean cases')
        value = whitecap_fraction
        if value is None and 'Whitecap_Fraction' in scene:
            value = scene.Whitecap_Fraction.item()
        value = _fraction(value)
    else:
        value = whitecap_fraction
        if value is None:
            value = scene.get('Whitecap_Fraction', xr.DataArray(0.01)).item()
    fraction_attrs = {k: v for k, v in metadata['Whitecap_Fraction'].items() if k != 'dtype'}
    scene = scene.assign_coords(Whitecap_Fraction=xr.DataArray(value, attrs=fraction_attrs))

    have_x, have_y = 'Wind_X' in scene, 'Wind_Y' in scene
    if have_x != have_y:
        raise ValueError('Supply both Wind_X and Wind_Y')
    if wind_vector is None and have_x:
        wind_vector = (scene.Wind_X.item(), scene.Wind_Y.item())
    angle = float(scene.get('Wind_Direction', xr.DataArray(float('nan'))).item())
    if ocean:
        if math.isinf(angle):
            raise ValueError('Wind_Direction must be finite, or NaN for isotropic glint')
        if wind_vector is not None:
            if len(wind_vector) != 2 or not all(math.isfinite(float(v)) for v in wind_vector):
                raise ValueError('wind_vector must contain two finite unit-vector components')
            norm = math.hypot(*wind_vector)
            if abs(norm - 1) > 1e-6:
                raise ValueError('wind_vector must have unit norm within 1e-6')
            vector_angle = math.degrees(math.atan2(wind_vector[1], wind_vector[0])) % 360
            if not math.isnan(angle):
                difference = (angle - vector_angle + 180) % 360 - 180
                if abs(math.radians(difference)) > 1e-6:
                    raise ValueError('Wind_Direction conflicts with Wind_X/Wind_Y')
            else:
                angle = vector_angle
        if not math.isnan(angle):
            angle %= 360
    scene = scene.drop_vars([name for name in ('Wind_X', 'Wind_Y') if name in scene])
    scene = scene.assign_coords(Wind_Direction=angle)
    scene.Wind_Direction.attrs.update(
        units='degrees',
        long_name='Wind direction toward which the wind blows',
        comment='Counterclockwise from viewing azimuth zero; NaN selects isotropic glint.',
    )
    return scene


def write_hdf5_input(filename, parameters, wind_vector=None,
                     use_user_whitecap_fraction=None, whitecap_fraction=None):
    """Write the wrapper-compatible NetCDF4 variant of HDF5.

    Scene settings are scalar coordinates. Land surface tables are stored as
    data variables on land_wavelength_nm, and travel with the .h5/.nc input. Optional OUTFILE is the Fortran
    output stem; the wrapper supplies a separate stem for each expanded scene.
    """
    scene = prepare_pace_input(parameters, wind_vector,
                               use_user_whitecap_fraction, whitecap_fraction)
    scene = embed_land_spectrum(scene)
    scene.attrs['description'] = 'PACE simulator scene input, NetCDF4/HDF5 version 3'
    scene.to_netcdf(Path(filename), engine='netcdf4', format='NETCDF4')


def validate_land_spectrum(spectrum):
    """Validate the wavelength grid and the six columns of a land surface table."""
    missing = [name for name in LAND_SPECTRAL_NAMES if name not in spectrum]
    if missing:
        raise ValueError('Incomplete embedded land spectrum; missing ' + ', '.join(missing))
    arrays = {}
    for name in LAND_SPECTRAL_NAMES:
        value = spectrum[name]
        if isinstance(value, (xr.DataArray, xr.Variable)):
            value = value.values
        values = np.asarray(value, dtype=np.float64)
        if values.ndim != 1 or values.size < 2:
            raise ValueError(f'{name} must be a one-dimensional array with at least two values')
        if not np.isfinite(values).all():
            raise ValueError(f'{name} must contain only finite values')
        arrays[name] = values
    wavelength = arrays[LAND_SPECTRAL_DIM]
    if any(a.size != wavelength.size for a in arrays.values()):
        raise ValueError('All land spectral arrays must have the same length')
    difference = np.diff(wavelength)
    if (wavelength <= 0).any() or not ((difference > 0).all() or (difference < 0).all()):
        raise ValueError('land_wavelength_nm must be positive and strictly monotonic')
    return arrays


def read_land_spectrum(filename):
    """Read the heritage header, row count, and seven-column land spectrum."""
    filename = Path(filename)
    with filename.open() as stream:
        stream.readline()
        count = int(stream.readline().split('#', 1)[0].split()[0])
        table = np.loadtxt(stream, ndmin=2)
    if table.shape != (count, 7):
        raise ValueError(f'{filename}: expected {count} rows and seven columns')
    return validate_land_spectrum(dict(zip(LAND_SPECTRAL_NAMES, table.T)))


def embed_land_spectrum(scene):
    """Make a land scene self-contained, using embedded arrays or a text source."""
    if scene.OCEAN_CASE_SELECT.item() >= 0:
        return scene
    if LAND_SPECTRAL_DIM not in scene:
        source = str(scene.get('land_ref_spectra_filename', xr.DataArray('')).item())
        if not source:
            raise ValueError('Land cases require embedded spectral arrays or land_ref_spectra_filename')
        spectrum = read_land_spectrum(source)
        scene = prepare_pace_input(dict(scene.variables, **spectrum)).assign_attrs(scene.attrs)
        scene.attrs['land_spectrum_source'] = source
    return scene.drop_vars('land_ref_spectra_filename', errors='ignore')


def write_land_spectrum_text(filename, scene):
    """Export embedded surface data when heritage text output is requested."""
    arrays = validate_land_spectrum({name: scene[name] for name in LAND_SPECTRAL_NAMES})
    table = np.column_stack([arrays[name] for name in LAND_SPECTRAL_NAMES])
    with Path(filename).open('w') as stream:
        stream.write('wavelength_nm col2 col3 col4 col5 n_real n_imag\n')
        stream.write(str(table.shape[0]) + '\n')
        np.savetxt(stream, table, fmt='%.17g')
