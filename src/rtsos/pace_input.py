"""Shared single-scene PACE inputs: NetCDF4/HDF5 and Fortran NAMELIST.

The wrapper expands sweep dimensions before calling this writer. Standalone
inputs use the same parameter names. NetCDF4/HDF5 scenes can be opened with
xarray; NAMELIST scenes can be edited in a text editor.
"""
import math
from dataclasses import fields
from pathlib import Path

import numpy as np
import xarray as xr

from .parameters import Parameters

INPUT_FORMAT_VERSION = 3
HDF5_INPUT_FORMATS = ('h5', 'hdf5', 'hdf', 'nc')
NAMED_INPUT_FORMATS = (*HDF5_INPUT_FORMATS, 'nml')
NAMELIST_FIELDS = frozenset({
    'Batch_ID',
    'Case_ID',
    'Config_SHA256',
    'Simulator_Version',
    'Input_Format_Version',
    'Wind_Speed',
    'Solar_Zenith_Angle',
    'wv_pace_ref',
    'tau_ref_hi',
    'height_particle_hi',
    'height_particle_variance_hi',
    'tau_ref_low',
    'height_particle_low',
    'height_particle_variance_low',
    'Aerosol_Model',
    'Aerosol_FMF',
    'Relative_Humidity',
    'OCEAN_CASE_SELECT',
    'albedo_ground',
    'water_depth_max',
    'chla',
    'phytoplankton_index_refraction',
    'phytoplankton_spectral_slope',
    'sediment_sample_num',
    'sediment_spectral_slope',
    'sediment_concentration',
    'adg440',
    'bbp660_BackscatterCoeff',
    'Bp660_BackscatterFraction',
    'Sdg',
    'Sbp',
    'S_Bp',
    'ncolinput',
    'nquadainput',
    'nquadoinput',
    'MAXMORDINPUT',
    'NTHETAV',
    'NPHIV',
    'CHLA_HOMOGENEITY',
    'OCEAN_RAMAN_FLAG',
    'OCEAN_FCHLA_FLAG',
    'OCEAN_FCDOM_FLAG',
    'ap_select',
    'MONOCHROMATIC_FLAG',
    'hyspectral_flag',
    'NonPhotochemicalQuenching_FLAG',
    'OCEAN_PHMX_ONE',
    'ATMOS_ZERO',
    'SUN_GLINT_FLAG',
    'gas_abs_flag',
    'OZONE_COLUMN_DobsonUnit',
    'H2O_COLUMN',
    'NO2_COLUMN_DobsonUnit',
    'Pressure_Surface_mb',
    'WAVEBAND_SEG_FLAG',
    'AirSensor_Height',
    'pss_flag',
    'Aux_Dir',
    'Atmos_Dir',
    'CFILE_AP',
    'Aerosol_Phasematrix_File_Hi',
    'Aerosol_Phasematrix_File_Low',
    'OUTFILE',
    'Use_User_Whitecap_Fraction',
    'Whitecap_Fraction',
    'Wind_X',
    'Wind_Y',
    'Wind_Direction',
    'land_ref_spectra_filename',
    'Input_File',
    'Case_Description',
})
LAND_SPECTRAL_DIM = 'land_wavelength_nm'
LAND_SPECTRAL_FIELDS = ('land_fiso', 'land_fvol', 'land_fgeo', 'land_Bpol',
                        'land_n_real', 'land_n_imag')
LAND_SPECTRAL_NAMES = (LAND_SPECTRAL_DIM, *LAND_SPECTRAL_FIELDS)



def input_filename(filestrbase, input_format, use_user_whitecap_fraction=False,
                   whitecap_fraction=None):
    """Choose an input suffix and keep prescribed runs distinct."""
    fmt = input_format.lower().lstrip('.')
    if fmt not in ('txt', *NAMED_INPUT_FORMATS):
        raise ValueError("input_format must be 'txt', 'h5', 'hdf5', 'hdf', 'nc', or 'nml'")
    if use_user_whitecap_fraction:
        if fmt == 'txt':
            raise ValueError("User whitecap fraction requires named input; select 'h5', 'nc', or 'nml'")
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
        source_encoding = parameters.encoding.copy()
    else:
        source = parameters
        global_attrs = {}
        source_encoding = {}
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
    scene.encoding.update(source_encoding)
    return scene


def write_hdf5_input(filename, parameters, wind_vector=None,
                     use_user_whitecap_fraction=None, whitecap_fraction=None):
    """Write the wrapper-compatible NetCDF4 variant of HDF5.

    Scene settings are scalar coordinates. Land inputs reference a seven-column
    text spectrum, shared with NAMELIST and heritage text. Array inputs create a
    companion .land.txt file. Optional OUTFILE is the Fortran output stem.
    """
    scene = prepare_pace_input(parameters, wind_vector,
                               use_user_whitecap_fraction, whitecap_fraction)
    scene, companions = external_land_spectrum(filename, scene)
    for path, text in companions.items():
        path.write_text(text, encoding='utf-8')
    scene.attrs['description'] = 'PACE simulator scene input, NetCDF4/HDF5 version 3'
    scene.to_netcdf(Path(filename), engine='netcdf4', format='NETCDF4')


def _namelist_literal(value):
    """Quote strings for native Fortran, retaining binary floating-point values."""
    if isinstance(value, str):
        if any(char in value for char in ('\n', '\r', '\0')):
            raise ValueError('NAMELIST strings cannot contain line breaks or NUL')
        if len(value.encode('utf-8')) > 360:
            raise ValueError('NAMELIST strings must fit the 360-byte input buffer')
        return "'" + value.replace("'", "''") + "'"
    if isinstance(value, (int, bool)):
        return str(int(value))
    if isinstance(value, float) and math.isfinite(value):
        return format(value, '.17e').replace('e', 'd')
    raise ValueError('NAMELIST numeric values must be finite scalars')


def namelist_input_files(filename, parameters, **kwargs):
    """Serialize one scene and an optional companion land table without writing.

    The batch writer compares these exact contents before reusing an existing ID.
    Paths, metadata and the semantic scene fingerprint retain their usual meaning.
    """
    filename = Path(filename)
    scene, files = external_land_spectrum(filename, prepare_pace_input(parameters, **kwargs))
    lines = ['! PACE input. Relative OUTFILE and land spectrum paths use the input directory.',
             '! Relative auxiliary paths use the process working directory.',
             '! Numeric switches use 0/1; SUN_GLINT_FLAG=0 includes glint.',
             '! Omit Wind_Direction for isotropic glint. Edit paths when moving this scene.',
             '&RTSOS_INPUT']
    for name, variable in scene.variables.items():
        if name not in NAMELIST_FIELDS:
            raise ValueError('Unsupported PACE NAMELIST parameter: ' + name)
        value = variable.item()
        if name == 'Wind_Direction' and math.isnan(float(value)):
            continue
        literal = _namelist_literal(value)
        # Keep long quoted strings on a separate line.
        if len(literal) > 100:
            lines.extend([f'  {name} =', f'    {literal}'])
        else:
            lines.append(f'  {name} = {literal}')
    lines.append('/')
    files[filename] = '\n'.join(lines) + '\n'
    return files


def write_namelist_input(filename, parameters, wind_vector=None,
                         use_user_whitecap_fraction=None, whitecap_fraction=None):
    """Write a readable .nml scene and, for land, a companion .land.txt spectrum."""
    files = namelist_input_files(
        filename, parameters, wind_vector=wind_vector,
        use_user_whitecap_fraction=use_user_whitecap_fraction,
        whitecap_fraction=whitecap_fraction,
    )
    for path, text in files.items():
        path.write_text(text, encoding='utf-8')


def write_pace_input(filename, parameters, **kwargs):
    """Write a named scene, selecting NetCDF4/HDF5 or NAMELIST by extension."""
    fmt = Path(filename).suffix.lower().lstrip('.')
    if fmt == 'nml':
        return write_namelist_input(filename, parameters, **kwargs)
    if fmt in HDF5_INPUT_FORMATS:
        return write_hdf5_input(filename, parameters, **kwargs)
    raise ValueError('Named PACE input requires an HDF5/NetCDF4 or .nml suffix')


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


def land_spectrum_path(scene):
    """Resolve a table beside a loaded input; in-memory source paths use cwd."""
    value = str(scene.get('land_ref_spectra_filename', xr.DataArray('')).item())
    if not value:
        raise ValueError('Land case requires land_ref_spectra_filename')
    path = Path(value)
    origin = scene.encoding.get('source')
    if not path.is_absolute() and origin:
        path = Path(origin).resolve().parent / path
    return path.resolve()


def embed_land_spectrum(scene, *, validate_reference=False):
    """Materialize arrays for identity, validation and older embedded inputs.

    New scene files store a filename. Fingerprints use the actual spectral values,
    so an external table and its embedded equivalent retain the same identity.
    """
    if scene.OCEAN_CASE_SELECT.item() >= 0:
        return scene
    source = str(scene.get('land_ref_spectra_filename', xr.DataArray('')).item())
    if LAND_SPECTRAL_DIM not in scene:
        if not source:
            raise ValueError('Land cases require embedded spectral arrays or land_ref_spectra_filename')
        spectrum = read_land_spectrum(land_spectrum_path(scene))
        materialized = prepare_pace_input(dict(scene.variables, **spectrum)).assign_attrs(scene.attrs)
        materialized.encoding.update(scene.encoding)
        scene = materialized
        scene.attrs['land_spectrum_source'] = source
    elif source and validate_reference:
        referenced = read_land_spectrum(land_spectrum_path(scene))
        arrays = validate_land_spectrum({name: scene[name] for name in LAND_SPECTRAL_NAMES})
        if any(not np.array_equal(arrays[name], referenced[name]) for name in LAND_SPECTRAL_NAMES):
            raise ValueError('Land spectral arrays conflict with land_ref_spectra_filename')
    return scene.drop_vars('land_ref_spectra_filename', errors='ignore')


def external_land_spectrum(filename, scene):
    """Return a filename-only scene and any companion table that must be written.

    Every new input references a table in its own directory by basename. A source
    elsewhere is copied to a companion table; a source already beside the input
    is reused. The original source is never modified.
    """
    if scene.OCEAN_CASE_SELECT.item() >= 0:
        return scene, {}
    source = str(scene.get('land_ref_spectra_filename', xr.DataArray('')).item())
    materialized = embed_land_spectrum(scene, validate_reference=True)
    target = Path(filename).resolve()
    source_path = land_spectrum_path(scene) if source else None
    local_source = source_path is not None and source_path.parent == target.parent
    table = source_path if local_source else target.with_suffix('.land.txt')
    if len(str(table).encode('utf-8')) > 359:
        raise ValueError('Land spectrum path must fit the solver filename buffer')
    companions = {} if local_source else {table: land_spectrum_text(materialized)}
    stored = materialized.drop_dims(LAND_SPECTRAL_DIM).assign_coords(land_ref_spectra_filename=table.name)
    stored.encoding['source'] = str(target)
    return stored, companions


def land_spectrum_header(surface_type):
    """Name the seven spectrum columns for the selected land BRDF model."""
    columns = {
        -200: ('albedo', 'fraction_lambertian', 'unused_4', 'unused_5', 'n_real', 'n_imag'),
        -201: ('pBRDFa', 'pBRDFk', 'pBRDFb', 'pBRDFe', 'n_real', 'n_imag'),
        -202: ('snow_albedo', 'unused_3', 'unused_4', 'unused_5', 'unused_6', 'unused_7'),
        -203: ('fiso', 'fvol', 'fgeo', 'Bpol', 'n_real', 'n_imag'),
    }
    try:
        fields = columns[int(surface_type)]
    except KeyError:
        raise ValueError(f'Unsupported land surface model: {surface_type}') from None
    return ' '.join(('wavelength_nm', *fields))


def land_spectrum_text(scene):
    """Serialize the common seven-column surface table without writing it."""
    import io

    arrays = validate_land_spectrum({name: scene[name] for name in LAND_SPECTRAL_NAMES})
    table = np.column_stack([arrays[name] for name in LAND_SPECTRAL_NAMES])
    stream = io.StringIO()
    stream.write(land_spectrum_header(scene.OCEAN_CASE_SELECT.item()) + '\n')
    stream.write(str(table.shape[0]) + '\n')
    np.savetxt(stream, table, fmt='%.17g')
    return stream.getvalue()


def write_land_spectrum_text(filename, scene):
    """Export embedded surface data when heritage text output is requested."""
    Path(filename).write_text(land_spectrum_text(scene), encoding='utf-8')
