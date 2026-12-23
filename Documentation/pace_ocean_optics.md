# Ocean and surface model options

This guide describes the implemented PACE simulator surface choices and ocean-optics
updates introduced in November 2026. The selector controls both land surfaces and
ocean water models despite its name, `OCEAN_CASE_SELECT`. The mineral tables described
later are used only for the Case 2 suspended-sediment calculation. Their dust-derived
optical constants feed the simulator's spherical Mie solver; this integration does
not replace atmospheric aerosol models or load the dataset's dust phase matrices.

## Supported OCEAN_CASE_SELECT values

The implemented choices are `0`, `1`, `2`, `3`, `-200`, `-201`, `-202`, and `-203`.
Use these specific values. The generic `-1` entry in the current Python parameter
metadata is not an implemented land-surface selector in the PACE Fortran program.

| Value | Lower boundary / water model | Main inputs | Extra data beyond the standard auxiliary bundle |
| --- | --- | --- | --- |
| `0` | Ocean interface, black water body | Wind speed and interface flags | None |
| `1` | Chlorophyll-based Case 1 water | `chla`, `ap_select`, depth/profile and inelastic settings | None |
| `2` | Chlorophyll-associated particles and mineral sediment | Case 1 absorption/profile inputs, phytoplankton Mie inputs, sediment sample/slope/concentration | `nall27_coarse.dat`, `kall27_coarse.dat` |
| `3` | Seven-parameter water model | `chla`, `adg440`, `bbp660_BackscatterCoeff`, `Bp660_BackscatterFraction`, `Sdg`, `Sbp`, `S_Bp` | None |
| `-200` | Lambertian–Fresnel land surface | Albedo, Lambertian fraction, real and imaginary index | External land spectrum (embedded arrays remain readable) |
| `-201` | mRPV land surface | `pBRDFa`, `pBRDFk`, `pBRDFb`, `pBRDFe`, real and imaginary index | External land spectrum (embedded arrays remain readable) |
| `-202` | Snow surface | Spectral snow albedo | External land spectrum (embedded arrays remain readable) and snow BRDF tables |
| `-203` | Ross–Li surface with polarized reflection | `fiso`, `fvol`, `fgeo`, `Bpol`, real and imaginary index | External land spectrum (embedded arrays remain readable) |

These descriptions follow `main_PACE_Simulator_DoubleK.f90`, especially its input
reader, `RTSOSINIT`, and `HYDRSL_PARA_INIT`. The generic parameter metadata and some
older script comments are less specific than these implemented branches.

### Case 0: black water body beneath the ocean interface

This option suppresses the water-leaving contribution and sets the lower water
boundary to black. The ocean interface remains, so surface reflection, including sun
glint when enabled, can still contribute to the observed signal. It is not equivalent
to removing the ocean interface. The code disables Raman scattering, chlorophyll and
CDOM fluorescence, and hyperspectral water-source calculations for this case.

Supply the complete non-land positional input layout, including unused ocean
parameters. Use a valid integer placeholder such as `sediment_sample_num=1`. The
mineral tables are not loaded for this case.

### Case 1: chlorophyll-based water

This option combines pure seawater, chlorophyll-associated particle absorption and
scattering, and a chlorophyll-dependent CDOM absorption model. `chla` is in mg m^-3;
`ap_select=1` uses the Bricaud absorption lookup table and `ap_select=2` uses the
Ciotti pico/micro mixture. The UV absorption is joined to the selected visible model
at 400 nm. Water depth, chlorophyll profile, Raman scattering, and fluorescence flags
control the corresponding water-column calculations.

The current source fixes `BIOCASE1_SELECT=2` inside `HYDRSL_PARA_INIT`. Its active
attenuation parameterization is:

```text
cp550 = 0.33 * chla**0.57
gamma = -0.4 + 2.2 / (1 + sqrt(chla))
cp(lambda) = cp550 * (550 / lambda_nm)**gamma
bp(lambda) = cp(lambda) - ap(lambda)
```

These are the current deterministic values: the local random-number vector is reset
to 0.5 before evaluating this branch. The alternative `BIOCASE1_SELECT=1` scattering
law remains in the source but is not selected by a parameter-file option. The
Case 2 Morel (2009) attenuation law described below does not replace this Case 1 law.

Case 1 uses an empirical backscattering fraction and a Fournier–Forand particle phase
function mixed with seawater scattering. It does not use the new sediment mineral
model, sediment concentration, or phytoplankton Mie index/slope inputs. These unused
fields must still occupy their positions in a text input file.

### Case 2: chlorophyll-associated particles plus mineral sediment

This option uses the selected `ap_select` absorption model, a chlorophyll-associated
attenuation model, and separate Mie optical properties for phytoplankton and minerals.
The current chlorophyll-associated attenuation is
`cp(lambda) = 0.377 * chla**0.53 * (488 / lambda_nm)` in m^-1.
The sediment contribution depends on `sediment_sample_num`,
`sediment_spectral_slope`, and `sediment_concentration`; the phytoplankton phase matrix
depends on its own relative index and size-distribution exponent.

The full mineral data, units, input migration, and calculation details are given in
[the following data section](#required-data-and-provenance) and
[the Case 2 calculation notes](#changes-to-the-optical-calculations).
The two mineral tables are required even for a zero sediment concentration.

### Case 3: seven-parameter water model

This option uses chlorophyll for particle absorption, with six additional parameters
that control combined dissolved/nonalgal absorption and particle backscattering:

| Python/input-generator name | Meaning | Units |
| --- | --- | --- |
| `chla` | Chlorophyll-a concentration used for absorption | mg m^-3 |
| `adg440` | Combined dissolved/nonalgal absorption at 440 nm | m^-1 |
| `bbp660_BackscatterCoeff` | Particle backscattering coefficient at 660 nm | m^-1 |
| `Bp660_BackscatterFraction` | Particle backscattering fraction at 660 nm | Dimensionless |
| `Sdg` | Exponential absorption slope | nm^-1 |
| `Sbp` | Power-law exponent of particle backscattering | Dimensionless |
| `S_Bp` | Power-law exponent of the backscattering fraction | Dimensionless |

For wavelength `lambda_nm` in nanometres, the code evaluates:

```text
adg(lambda) = adg440 * exp(-Sdg * (lambda_nm - 440))
bbp(lambda) = bbp660_BackscatterCoeff * (lambda_nm / 660)**(-Sbp)
Bbp(lambda) = Bp660_BackscatterFraction * (lambda_nm / 660)**(-S_Bp)
bp(lambda) = bbp(lambda) / Bbp(lambda)
```

Use a positive backscattering fraction no larger than one over the simulated range.
The power-law exponents `Sbp` and `S_Bp` are dimensionless, although current Python
metadata and some generator comments label them as `1/nm`. Only `Sdg` has inverse-nm
units. `adg` is assigned to `ACDMLOCAL` in the implementation; a separate sediment
absorption/scattering component is not added in this option.

The program forces `AP_SELECT=1` for Case 3, so Bricaud absorption is used even if the
input requests Ciotti. As in Case 1, the phase matrix is assembled using the empirical
particle representation and seawater scattering rather than the new mineral Mie
component. The mineral data files are not required.

### Land cases -200 through -203

These options replace the atmosphere–ocean system with an atmosphere–land system.
Water-column inputs and ocean inelastic flags are omitted from the land text-input
layout; the code disables ocean Raman and fluorescence calculations. A land spectral
filename is inserted after the two aerosol phase-matrix filenames and before the
output filename.

Use `test/PACE_Simulator/python_script/pace_simulator_twolayer_inputfile_land.py`.
Set `bottom_case_select` and its index `icase`, and edit the surface spectra and
auxiliary paths. For example, to generate mRPV inputs:

```python
bottom_case_select = np.array([-201])
icase = 0
```

With `input_format='h5'` (the default), `'nc'`, or `'nml'`, the generator writes
`<input-stem>.land.txt` and stores its path in `land_ref_spectra_filename`.
All formats use the same seven-column surface table. Heritage text mode keeps
its historical spectrum filename. Each table has one header line,
a wavelength-row count, and **seven numeric columns per row**. All formats use
the following model-specific meanings:

| Case | Column 1 | Column 2 | Column 3 | Column 4 | Column 5 | Column 6 | Column 7 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `-200` | Wavelength, nm | Lambertian albedo | Lambertian fraction | Unused | Unused | Real index | Imaginary index |
| `-201` | Wavelength, nm | `pBRDFa` | `pBRDFk` | `pBRDFb` | `pBRDFe` | Real index | Imaginary index |
| `-202` | Wavelength, nm | Snow albedo | Unused | Unused | Unused | Unused | Unused |
| `-203` | Wavelength, nm | `fiso` | `fvol` | `fgeo` | `Bpol` | Real index | Imaginary index |

Retain numeric placeholders for unused columns. Cover the wavelengths used in the
simulation; the reader interpolates each input column to the requested wavelengths.
The common storage names `fiso_input`, `fvol_input`, `fgeo_input`, and `Bpol_input`
therefore have different physical meanings for different surface cases.

- **`-200`, Lambertian–Fresnel:** the Lambertian fraction ranges from zero to one.
  One selects a purely Lambertian surface; reducing it introduces the weighted
  Fresnel specular contribution. The real and imaginary indices specify the Fresnel
  material. For a pure Lambertian example at 550 nm, a row could be
  `550 0.2 1.0 0 0 1.5 0`.
- **`-201`, mRPV:** supply the four mRPV parameters and the complex surface index.
  This is a directional land-reflection model, not an ocean IOP selection. The
  generator's example row at 550 nm is `550 0.155 1.5 -0.5 0 1.5 0`.
- **`-202`, snow:** the supplied spectral albedo sets the brightness; the angular
  BRDF shape uses the snow auxiliary tables. The current path construction requires
  a trailing slash on `aux_dir`, for example `/absolute/path/to/Data/`, followed by
  the existing subdirectory `SnowBRDF_Data/brdfPaperMaterial/`. It reads `albedo.txt`
  and `eof_A.txt` through `eof_F.txt` from that subdirectory. The mineral refractive-index
  tables are not used. A surface-file row could be `550 0.98 0 0 0 0 0`.
- **`-203`, Ross–Li:** provide isotropic, volumetric, and geometric kernel weights
  (`fiso`, `fvol`, `fgeo`), the polarized term parameter `Bpol`, and the complex
  surface index. These are surface-reflectance parameters, not water absorption or
  scattering coefficients. An example row is `550 0.05 0.005 0.025 1 1.5 0`.

### Choosing the input interface

In text mode, the ocean generator writes the ocean-format record sequence for
choices `0`–`3`. The land generator writes the shorter land-format sequence and
surface filename for `-200`–`-203`. In HDF5 mode, both use named fields and
land inputs reference the same external spectrum format. Changing only the selector in an existing ocean
text file does not convert it to a land input.

The Python wrapper now uses named NetCDF4/HDF5 inputs for both ocean and land.
For a land run, set the negative selector and supply `land_ref_spectra_filename`.
The shared writer validates the text table and keeps a copy beside each input.
A table already in the input directory is reused without modification. Array
inputs are exported into a companion table. Only its basename is stored in the
executable scene. The wrapper treats
`land_wavelength_nm` as a spectral-table dimension, not a parameter-sweep dimension.

All choices still require the main RTSOS auxiliary files, atmosphere profile, and
instrument data; the program loads some water tables during common initialization
even for land runs. The mineral pair is an additional requirement only for Case 2.
For ocean cases, `SUN_GLINT_FLAG=0` includes glint and `1` disables it. For all cases,
`ATMOS_ZERO=1` removes the atmospheric contribution, whereas the default `0` retains it.

## Text and HDF5 scene inputs

PACE uses the same **NetCDF4/HDF5 input schema** in the Python wrapper and the
standalone generators. Files contain named xarray coordinates with the parameter
names in `src/rtsos/parameters.py`. Both paths call the shared writer in
`src/rtsos/pace_input.py`, including the parameter dtypes and metadata.
A generated `.h5` file can be loaded with `xr.load_dataset` and passed to the wrapper.

The executable selects its reader from the filename. `.h5`, `.hdf5`, `.hdf`, and
`.nc` (case insensitive) select HDF5; a directly supplied `.nc` must be NetCDF4
(HDF5 storage). `.nml` selects native Fortran NAMELIST. Other names, including `.txt` and existing
extensionless inputs, retain the heritage positional text reader. That reader is now isolated in
`READ_PACE_TEXT`; named input is handled by `READ_PACE_HDF5`.
Older plain HDF5 scene files remain supported by the executable.

Relative `OUTFILE` values are resolved against the **input file's directory** in
all scene formats. Newly generated ocean and land batch inputs store only the
output basename. For example, `scenes/input_ps_ocean_000002.nml` with
`OUTFILE='output_ps_ocean_000002.h5'` writes `scenes/output_ps_ocean_000002.h5`,
regardless of the directory from which the executable is launched. Moving that
input moves the destination of its relative output reference. An explicit
absolute `OUTFILE` remains an override. Older batch inputs with matching absolute
references can still be reused without being rewritten. Rebuild PACE to use the
new relative-output behavior; earlier executables interpreted relative outputs
from the process working directory.

All three standalone generators in `test/PACE_Simulator/python_script/` support:

```python
input_format = 'h5'  # Also: 'nc', 'hdf5', 'hdf', readable 'nml', or heritage 'txt'
```

These generators use the wrapper's existing `xarray`, `numpy`, and `netCDF4`
dependencies. In a source checkout keep `pace_input_io.py` beside the generators
and retain the `src/rtsos` directory; copied generators can use an installed rtsos
package instead. Rebuild the executable used by your scripts after updating sources.

### Human-readable NAMELIST scenes

A rebuilt PACE executable also reads a single scene from `.nml` (case insensitive):

```fortran
&RTSOS_INPUT
  Aux_Dir = './Data/'
  Atmos_Dir = './Gas_Absorption_Coefficients/'
  OUTFILE = './output.h5'
  Wind_Speed = 7.0
  ncolinput = 20
  NTHETAV = 60
  NPHIV = 61
  Wind_Direction = 60.0
  Use_User_Whitecap_Fraction = 1
  Whitecap_Fraction = 0.005
/
```

Run it directly with `rtsos_PACE_Simulator_DoubleK input.nml`. Use `OUTFILE` for the
output name; omitting it, or setting it to an empty string, gives
`<input-stem>.outfile.h5`. Existing output files are not overwritten.

The [complete commented template](pace_input_example.nml) lists the scalar default
scene. Every omitted setting retains the value shown there; new optional settings
can therefore be added without breaking older inputs. These defaults apply to
NAMELIST only; existing HDF5 required-field rules and positional text layouts are
unchanged. Parameters are order independent and names are case insensitive in
NAMELIST. Use `!` for comments, quote strings, and double an embedded apostrophe
inside a single-quoted string. Numeric flags use **0/1**, including the existing
`SUN_GLINT_FLAG=0` convention for enabled glint. Unknown keys, unsupported versions,
malformed values and invalid switches produce an input error. Older executables
will reject new parameter names that they do not recognize.

Omit `Wind_Direction` to retain isotropic glint. A supplied angle has the same
blows-toward convention as HDF5. The legacy `Wind_X`/`Wind_Y` unit-vector pair is
also supported; supply both, and keep them consistent with an angle if supplied.
Whitecap controls use the same wind-derived/prescribed selection as HDF5.

Relative `OUTFILE` and `land_ref_spectra_filename` paths use the **input file's
directory**. Other relative paths use the **process working directory**. The NAMELIST reader supplies a missing final directory separator for
`Aux_Dir` and `Atmos_Dir`. Set these paths for each machine. Land scenes require
`land_ref_spectra_filename`, pointing to the existing seven-column text table.
The shared writer exports in-memory land arrays into `<input-stem>.land.txt`
and stores only the filename in NAMELIST, NetCDF4 and HDF5 alike. A source table
outside the input directory is copied there; a source already in that directory
is reused. Move the input and its spectrum together; their relative reference
remains valid when launched from another directory.

Set `input_format = 'nml'` in any standalone generator. Ocean and land batch names
remain predictable, e.g. `input_ps_ocean_000001.nml` and `output_ps_ocean_000001.h5`,
with the usual CSV manifest and output provenance. Reusing a case verifies both
the NAMELIST and any land companion table. To change a generated batch scene,
regenerate it under a new case ID so the manifest and configuration fingerprint
stay consistent. The executable records the supplied fingerprint; it does not
recompute it after manual edits.

The Python scene API also supports
`program.infile(directory, scalar_scene, input_format='nml')`. The Python command-line
wrapper continues to accept NetCDF sweep datasets and to generate HDF5 scenes by
default. NAMELIST itself represents one scene, with an external table for land.
No additional Fortran or Python parsing library is required.

To run the parser, serializer, batch and generator regression checks:

```shell
PYTHONPATH=src python -B -m unittest discover -s src/checks -p test_pace_namelist.py -v
```

Set `RTSOS_PACE_EXECUTABLE`, `RTSOS_DATA_DIR`, and `RTSOS_GAS_DIR` to include
HDF5-versus-NAMELIST radiance comparisons for ocean and land cases.

### Running the standalone generators

From `test/PACE_Simulator/python_script`, activate the RTSOS environment before
running a generator. On this workstation, the tested environment is named
`rtsos-project`:

```shell
conda activate rtsos-project
python pace_simulator_twolayer_inputfile_ocean.py
```

The prompt should show `(rtsos-project)`. Use your own project environment name
if it differs. The same activation applies before running the land or Halton
generator. The project requires Python 3.12 or later.

Errors such as `_ARRAY_API not found` or `numpy.dtype size changed` indicate
incompatible compiled Python dependencies. Use the compatible project environment;
this avoids mixing NumPy 2 with dependencies built against NumPy 1.x.
The generator was verified in `rtsos-project`.

Each direct executable invocation reads **one scene**. A wrapper input with scalar scene settings can therefore also be passed directly
to Fortran when its referenced land spectrum is available. `OUTFILE` optionally supplies the
output stem; if absent, `scene.nc` produces `scene.outfile.h5`. The wrapper accepts
parameter arrays, expands them into scalar scenes in the same format, and combines
the results. An input containing multiple values for a parameter must go through
the wrapper. Older NetCDF3 wrapper inputs can still be loaded by the wrapper and
are converted to NetCDF4/HDF5 for the executable.

Names are case sensitive and order independent, for example `Wind_Speed`,
`Solar_Zenith_Angle`, `OCEAN_CASE_SELECT`, `Aux_Dir`, and `OUTFILE`. Ocean settings
are required for ocean cases; newly generated land cases use
`land_ref_spectra_filename`. Numeric flags use 0/1.
`Input_Format_Version=3` supports both external tables and older embedded arrays. Versions 1 and 2, and
omission of the version, remain readable. New version-3 inputs require rebuilding
the executable; older binaries reject the version instead of ignoring the table. Unknown datasets are ignored,
and missing required settings or nonscalar scene values produce an input error.
Both filename-based and older embedded HDF5 land inputs remain readable.
The Fortran external-file reader and its interpolation are unchanged.

<a id="embedded-land-surface-spectra"></a>

### Land surface spectra

New `.h5`, `.nc`, and `.nml` land inputs store **only**
`land_ref_spectra_filename` for the surface spectrum. The table is always kept in
the input directory, and only its basename is stored in the input. A supplied
table elsewhere is copied to `<input-stem>.land.txt`; a table already beside the
input is reused. Array inputs create the same companion table.
The file has a header, a wavelength count, and seven columns:

```text
wavelength_nm albedo fraction_lambertian unused_4 unused_5 n_real n_imag
2
350 0.1 0.2 0 0 1.4 0
1000 0.1 0.2 0 0 1.4 0
```

Generated headers name the columns for the selected BRDF type:

```text
-200: wavelength_nm albedo fraction_lambertian unused_4 unused_5 n_real n_imag
-201: wavelength_nm pBRDFa pBRDFk pBRDFb pBRDFe n_real n_imag
-202: wavelength_nm snow_albedo unused_3 unused_4 unused_5 unused_6 unused_7
-203: wavelength_nm fiso fvol fgeo Bpol n_real n_imag
```

The same labels are used by the shared named-input writer and the legacy text
generator. Numeric placeholders remain in unused columns. Headers are descriptive;
the readers and configuration fingerprints use the unchanged numerical data rows.
Existing tables with older headers remain readable and reusable in batch cases.

The physical meanings of columns 2–5 depend on the selected land model. The Python
array names below remain supported for convenience and for older embedded inputs:

| Array | Surface-table column / meaning |
| --- | --- |
| `land_wavelength_nm` | Column 1: wavelength grid in nm; also the shared xarray dimension |
| `land_fiso` | Column 2: albedo, mRPV `pBRDFa`, or Ross–Li `fiso` |
| `land_fvol` | Column 3: Lambertian fraction, mRPV `pBRDFk`, or Ross–Li `fvol` |
| `land_fgeo` | Column 4: mRPV `pBRDFb` or Ross–Li `fgeo` |
| `land_Bpol` | Column 5: mRPV `pBRDFe` or Ross–Li `Bpol` |
| `land_n_real` | Column 6: real refractive index |
| `land_n_imag` | Column 7: imaginary refractive index |

Use at least two rows, finite values, and a positive, strictly monotonic wavelength
grid. Retain numeric placeholders for columns unused by the selected model.
Existing interpolation and surface-model calculations are unchanged.

References written by the shared writer are basenames, consistently across formats.
The reader resolves them against the input file's directory, like `OUTFILE`.
Move the input and table together without editing their reference. An older
absolute reference remains supported; replace its directory prefix with just the
filename when relocating an existing pair. Python in-memory source filenames are
read from the working directory; loaded NetCDF inputs retain their own directory
as the base for relative references. To inspect a new input:

```python
import xarray as xr
from rtsos.pace_input import read_land_spectrum, land_spectrum_path

scene = xr.load_dataset("input.nc")
print(scene.land_ref_spectra_filename.item())
print(read_land_spectrum(land_spectrum_path(scene)))
```

For batch generation, the configuration fingerprint covers the actual spectral
values, regardless of whether the source was arrays or a file. Editing a shared
table therefore requires another case ID. Existing embedded batch inputs can be
reused without rewriting them. The wrapper archives each generated land input
with a copy of its table and a relative spectrum reference, so they survive
removal of the temporary run directory. Rebuild PACE to resolve relative spectrum
paths from the input directory. Other auxiliary data, including snow BRDF and aerosol
phase-matrix tables, retain their existing external-data requirements.

Run the focused regressions with:

```shell
PYTHONPATH=src python -B -m unittest discover -s src/checks -p test_pace_land_input.py -v
```

Set `RTSOS_PACE_EXECUTABLE`, `RTSOS_DATA_DIR`, and `RTSOS_GAS_DIR` for comparisons
of embedded, external HDF5/NetCDF4, NAMELIST and archived-input solver outputs.

### Prescribed whitecap coverage

The default remains `FWC = 2.95e-6 * Wind_Speed**3.52`. In either ocean generator,
enable prescribed coverage with:

```python
input_format = 'h5'
use_user_whitecap_fraction = True
whitecap_fraction = 0.01  # dimensionless: 1% of the surface
```

The corresponding HDF5 datasets are:

| Dataset | Default / meaning |
| --- | --- |
| `Use_User_Whitecap_Fraction` | Missing or `0`: retain the wind parameterization. `1`: use `Whitecap_Fraction`. |
| `Whitecap_Fraction` | Required only when enabled; finite fraction in `[0,1]`. Ignored when disabled. |
| `Wind_Direction` | Canonical direction in degrees counterclockwise from viewing azimuth zero, toward which wind blows; NaN or omission retains isotropic glint. |
| `Wind_X`, `Wind_Y` | Legacy HDF5 aliases: a pair of unit direction cosines. New writers convert these to `Wind_Direction`. |

The fraction is independent of isotropic or directional wind treatment. Zero
explicitly disables foam, including at nonzero wind speed; very small positive
fractions are preserved; one covers the entire surface. A positive prescribed
fraction retains the core's existing minimum wind speed of 0.5 m/s for a covered
interface. `SUN_GLINT_FLAG` controls specular glint independently of foam.

The foam albedo is always evaluated with
`WHITECAP_REFLECTANCE(WAVELENGTH_MICRON)` at each solver wavelength. The shared
`APPLY_WHITECAP_OVERRIDE` routine keeps this choice consistent between RTSOS and
`RT_SINGLE_SCATTERING`. These runtime controls require no further Fortran edits.
Text inputs retain their existing whitecap behavior and have no new positional
fields; the generators reject prescribed coverage with `input_format='txt'`; NAMELIST supports it.

Output HDF5 files record `Use_User_Whitecap_Fraction`,
`Whitecap_Fraction_Input` (when enabled), and `Whitecap_Fraction_Used`.
Generated prescribed-run filenames include `_fwc_<fraction>`.
The Python wrapper exposes the same controls in its template. For example:

```python
import xarray as xr

ds = xr.load_dataset("defaults.nc")
ds = ds.assign_coords(Use_User_Whitecap_Fraction=1, Whitecap_Fraction=0.01,
                      Wind_Direction=60.0)
ds.to_netcdf("prescribed.nc", engine="netcdf4", format="NETCDF4")
```

Run `rtsos PACE_Simulator_DoubleK prescribed.nc results.nc`. To sweep coverage, use
`Whitecap_Fraction=("Whitecap_Fraction", [0.0, 0.01])` in `assign_coords`; wind
sweeps continue to use `Wind_Direction`. Defaults or older inputs without the new
controls retain the wind-derived fraction. Python users who need a positional
scene file can call `program.infile(path, scene, input_format="txt")`.

## Optional wind direction

PACE ocean cases `0`, `1`, `2`, and `3` accept an optional line after the output
filename, at the end of the positional text input:

```text
output_scene.h5
0.5 0.8660254  # wind direction cosines
```

The first input line still specifies wind speed in m/s. The optional pair is
`wind_x = cos(theta_w)`, `wind_y = sin(theta_w)`, with a unit norm. `theta_w` is the
direction **toward which** the wind blows, in degrees counterclockwise viewed from
above, measured from viewing azimuth zero on the solar-glint side of the principal
plane. These are dimensionless direction cosines, not east/north velocity components.

The reader follows the monochromatic executable's behavior: EOF retains isotropy;
blank and comment-only lines are skipped; `#` and `!` start comments. A nonnumeric
first meaningful line retains isotropy and ends the search. A finite vector whose
norm differs from 1 by more than `1e-6` is reported and ignored. Accepted vectors
are normalized to remove rounding errors. Parsed NaN/Inf components and read errors
other than EOF stop the program. Land cases ignore the optional wind trailer.

The direction is initialized once and reused across excitation wavelengths and all
output-wavelength calls. With the default Cox-Munk roughness parameterization, it
selects non-Gaussian **direct solar reflection and air-to-water transmission**.
Both use the same wind-oriented Cox-Munk slope PDF, including skewness, peakedness,
and zero clipping of negative Gram-Charlier values without renormalization. The
transmission routine derives its facet normal from `s - n_water*t`, where `s` and
`t` are the incoming and transmitted propagation vectors, and retains the existing
Fresnel transmission matrix and refraction Jacobian. If no vector is accepted, or
the alternative roughness parameterization is selected, direct transmission uses
the existing isotropic routine.

The direct radiance kernels and the scattering interface use separate thresholds:
`RADACMDRCT` and `RADOCMDRCT` select a flat Fresnel beam only when the core wind speed
is **below `1e-6` m/s**. At and above that speed they preserve the rough reflected
and transmitted glint patterns. The multiple-scattering interface continues to use
`FLATO=.TRUE.` for wind speeds **below 0.5 m/s** and an isotropic rough interface
otherwise. Therefore `1e-6 <= WNDSPD < 0.5` is a hybrid calculation: rough direct
solar radiances with flat-interface scattering.

Direct-beam irradiances and water-column scattering-source illumination follow the
`FLATO` surface treatment; Smith shadowing retains its isotropic approximation.
Consequently, an angular integral of the rough direct-radiance pattern need not
match the reported irradiance in the hybrid interval. The `1e-6` cutoff does not
introduce a calm-wind slope-variance floor, solar-disk averaging, or sensor angular
averaging. Disabling sun glint disables the direct reflected/transmitted radiance
contributions but does not change the selected surface model codes.

An accepted wind vector extends the generated viewing-azimuth grid from `N` points
on `[0,180]` to `2*(N-1)` points on `[0,360)` for `N > 1`, preserving the
half-plane spacing. For `N=1`, the full-circle grid contains 0 and 180 degrees. See the
[README azimuth-grid documentation](../README.md#viewing-azimuth-grid-with-optional-wind-direction)
for spacing, examples, inactive-wind behavior, and HDF5 output dimensions. For an
arbitrary fixed wind direction, do not reconstruct the second half-plane by mirror
symmetry.

### Standalone input generators

In `test/PACE_Simulator/python_script/`, both
`pace_simulator_twolayer_inputfile_ocean.py` and
`synthetic_Holton_sequence_inputfiles.py` now provide:

```python
wind_vector = None  # e.g. (0.5, 0.8660254)
```

`None` retains isotropic glint. Set a two-component tuple to write the corresponding `Wind_Direction` angle in
NetCDF4/HDF5, or append the wind line in text mode. Directional filenames include `_wind_<x>_<y>` so they are
distinct from the corresponding isotropic run. The Halton sequence still samples
its original five parameters; `wind_vector` is a configurable setting shared by
that generated batch.

### Python wrapper

The `rtsos PACE_Simulator_DoubleK` wrapper starts from a NetCDF input dataset,
writes a scalar NetCDF4/HDF5 scene for each parameter combination, runs the
executable, and combines the HDF5 results. It exposes wind direction as the
coordinate `Wind_Direction`, in degrees. Fortran converts this angle into its
cosine/sine pair. The default NaN retains isotropic glint. Existing NetCDF inputs without this
coordinate are also supported. Infinite angles are rejected; finite angles are
wrapped into `[0,360)`. Land runs ignore the ocean wind control.

For example, create defaults, then enable a single wind direction:

```sh
rtsos PACE_Simulator_DoubleK --pre pace_defaults.nc
```

```python
import xarray as xr

ds = xr.load_dataset("pace_defaults.nc")
ds["Wind_Direction"][()] = 60.0
# Configure Aux_Dir, Atmos_Dir, and other simulation settings as usual.
ds.to_netcdf("pace_wind.nc")
```

```sh
rtsos PACE_Simulator_DoubleK pace_wind.nc pace_output.nc
```

To sweep several directions, replace the scalar coordinate with:

```python
direction_attrs = ds["Wind_Direction"].attrs.copy()
ds = ds.assign_coords(Wind_Direction=xr.DataArray(
    [0.0, 60.0, 270.0], dims="Wind_Direction", attrs=direction_attrs,
))
```

The wrapper writes a separate valid unit vector and a distinct temporary output
name for each direction. Avoid treating the x and y components as independent
sweep coordinates, which would create non-unit combinations. The Fortran output
uses `Wind_Direction_Used` for the accepted angle, so input/output comparisons do
not confuse the requested angle with its wrapped or normalized representation.

### Wind metadata in HDF5 output

The existing `Wind_Speed` dataset is retained. New scalar datasets are:

| Dataset | Meaning |
| --- | --- |
| `Wind_Vector_Present` | `1` if the direction was accepted; otherwise `0`. |
| `Wind_X`, `Wind_Y` | Accepted, normalized direction cosines; both zero when unspecified. |
| `Wind_Direction_Used` | Accepted angle in `[0,360)` degrees; `-999` when unspecified. |
| `Wind_Direction_Active` | `1` if an accepted vector is used for direct glint: core wind speed `>=1e-6` m/s, Cox-Munk roughness, and sun glint enabled. This can be `1` while `FLATO=.TRUE.`. Otherwise `0`. |
| `Water_Surface_Model` | Selected **direct radiance** kernel: `-1`: non-ocean; `0`: flat Fresnel beam (`WNDSPD < 1e-6`); `1`: isotropic Gaussian rough glint; `2`: directional Cox-Munk reflection/transmission. |
| `Multiple_Scattering_Surface_Model` | Interface used for **multiple scattering**, direct-beam irradiances, and scattering-source illumination: `-1`: non-ocean; `0`: flat Fresnel (`FLATO=.TRUE.`); `1`: isotropic Gaussian rough (`FLATO=.FALSE.`). |

Descriptions, angle units, model codes, and each model's scope are attached as
HDF5 attributes. The model codes describe the selected kernels independently of
the glint switch; `Wind_Direction_Active` records whether directional direct glint
is enabled. An accepted vector remains inactive below `1e-6` m/s or when sun glint
is disabled. For example:

| Wind speed / vector / glint | `Water_Surface_Model` | `Multiple_Scattering_Surface_Model` | `Wind_Direction_Active` |
| --- | --- | --- | --- |
| `0`, accepted, enabled | 0 | 0 | 0 |
| `1e-6`, accepted, enabled | 2 | 0 | 1 |
| `0.4`, accepted, enabled | 2 | 0 | 1 |
| `0.4`, omitted, enabled | 1 | 0 | 0 |
| `0.4`, accepted, disabled | 2 | 0 | 0 |
| `0.5`, accepted, enabled | 2 | 1 | 1 |

Earlier files without `Multiple_Scattering_Surface_Model` derived
`Water_Surface_Model` from `FLATO`; that metadata could not distinguish the hybrid
case. Regenerate outputs when the explicit direct/scattering distinction is needed.

### Regression checks

From the repository root, run the wrapper and input-generator checks with:

```sh
PYTHONPATH=src python -m pytest src/checks/test_pace_wind.py src/checks/test_ocean_transmission_wind.py
```

The transmission-kernel checks require `gfortran` but no HDF5 installation or
auxiliary data. They compile the actual modules, kernels, and polarization routines,
and check the isotropic Gaussian limit, known refracting facets, wind rotation and
mirror symmetry, clipping, invalid geometry, and the direct-call fallback.

For executable/HDF5 checks, also set `RTSOS_PACE_EXECUTABLE` to the rebuilt PACE
executable, `RTSOS_DATA_DIR` to the extracted Data directory, and `RTSOS_GAS_DIR`
to the gas/profile directory. Optionally set `RTSOS_PACE_BASELINE` to an older
executable to check that existing output datasets are unchanged when wind direction
is omitted. All simulation inputs and outputs are generated in temporary directories.

## Required data and provenance

First obtain the main RTSOS auxiliary data as described in the
[README](../README.md#12-auxiliary-data). Then follow the
[mineral-table download instructions](../README.md#additional-mineral-data-for-case-2).
The additional dataset is:

- Zhang, Y., Saito, M., Yang, P., Schuster, G. L., and Trepte, C. R. (2024),
  *Sensitivities of Spectral Optical Properties of Dust Aerosols to their
  Mineralogical and Microphysical Properties*.
  [Paper DOI](https://doi.org/10.1029/2023JD040181).
- [Dataset version 1.3, pinned record](https://doi.org/10.5281/zenodo.14171144).
  Its [readme](https://zenodo.org/records/14171144/files/readme_v1.3.txt?download=1)
  describes the different files and versions.

The runtime files are `nall27_coarse.dat` and `kall27_coarse.dat`. Place them directly
in the directory specified by `aux_dir` / `Aux_Dir`, alongside the existing water,
plankton, and instrument files. For example:

```text
/path/to/auxiliary/Data/
    nall27_coarse.dat
    kall27_coarse.dat
    ap_PicoMicro.txt
    ap_UV_biosope.dat
    ...other RTSOS auxiliary files...
```

The simulator reads both tables during Case 2 Mie initialization, including runs with
zero sediment concentration. Case 1 and Case 3 do not initialize this mineral model.

For reproducibility, the v1.3 file MD5 values published by Zenodo are:

| File | MD5 |
| --- | --- |
| `nall27_coarse.dat` | `4fea222a6b423518f9a67440c5438bea` |
| `kall27_coarse.dat` | `c72aafff7b0999da1d93b0e4758405a7` |

On macOS, run `md5 /path/to/auxiliary/Data/nall27_coarse.dat` and the corresponding
command for `kall27_coarse.dat`. On Linux, use `md5sum` with the same paths.

### Which files and sample should I choose?

Use the coarse-mode n and k pair together. The current reader expects these exact
filenames; fine-mode files are not selected through an input flag. The word *coarse*
identifies the source optical-constant dataset. The simulator's particle size
distribution is still controlled by its own sediment model parameters.

`sediment_sample_num` selects a column, numbered **1 through 27 in the original
order**. Consult
[NewRegionalSamples.xlsx](https://zenodo.org/records/14171144/files/NewRegionalSamples.xlsx?download=1)
for regional composition information when choosing a representative sample. The
Python default is column 1; it is a default selection, not an automatic geographic
match or a universal sediment composition. The 27 columns represent regional mineral
mixtures, not 27 individual mineral species.

The files `GroupRefInd.tar.gz`, `DustSamples.tar.gz`, `BulkProperties.tar.gz`, and
`PhaseMatrices.tar.gz` are not required by this runtime reader. The simulator computes
its own Mie optical properties. `GroupRefInd.tar.gz` is useful for inspecting the
original wavelength grid and individual mineral-group optical constants.

### Wavelengths and table format

Each runtime table contains **127 rows by 27 columns**. The parser accepts comma- or
whitespace-separated numeric fields. Do not add a header or a wavelength column.
The real and imaginary tables must retain the same row and column ordering.

The 127-point wavelength grid spans **0.2 to 50 micrometres**. It is the concatenation
of `GroupRefInd/swav.txt` followed by `GroupRefInd/lwav.txt`, and is embedded in
`src/core/mineral_refractive_index.f90`. Neither `wavelength_um.dat` nor an extracted
`GroupRefInd` directory is needed at runtime. The module linearly interpolates n and k
separately and rejects extrapolation outside this grid.

The tables contain absolute refractive indices. Supply them unchanged: the simulator
converts n and k to indices relative to water and uses the wavelength in water when
calling the Mie solver. The tabulated absorption index k is nonnegative.

## Case 2 inputs and units

| Input | Meaning | Units or allowed values |
| --- | --- | --- |
| `OCEAN_CASE_SELECT` | Selects the Case 2 ocean implementation | `2` |
| `chla` | Chlorophyll-a concentration | mg m^-3 |
| `phytoplankton_index_refraction` | Existing real phytoplankton index relative to water | Dimensionless, e.g. `1.02` |
| `sediment_sample_num` | Column of the paired mineral tables | Integer 1–27 |
| `sediment_spectral_slope` | Junge exponent used in the sediment particle size distribution | Dimensionless |
| `sediment_concentration` | Sediment mass concentration | g m^-3; nonnegative |
| `aux_dir` / `Aux_Dir` | Directory containing both new tables and existing auxiliary data | Directory path |
| `ap_select` | Chlorophyll-associated absorption model | `1`: Bricaud; `2`: Ciotti mixture |

The concentration unit g m^-3 is numerically equivalent to mg L^-1. The sediment
size-distribution exponent is no longer applied as an additional power law to a
665 nm sediment scattering coefficient; its effect enters through the Mie calculation.

### Standalone input generators

In `test/PACE_Simulator/python_script/pace_simulator_twolayer_inputfile_ocean.py`
or `synthetic_Holton_sequence_inputfiles.py`, select a Case 2 run and set:

```python
sediment_sample_num = 1
sediment_spectral_slope = 4.0
sediment_concentration = 1.0  # g m^-3; illustrative, not a recommended concentration
aux_dir = "/absolute/path/to/auxiliary/Data/"
```

Retain the other required inputs and regenerate the parameter file. HDF5 mode
writes these as named datasets. In text mode (`input_format='txt'`), the relevant
lines in the positional ocean-input block are:

```text
1.02       # PHYTOPLANKTON_INDEX_REFRACTION
3.0        # PHYTOPLANKTON_SPECTRAL_SLOPE
1          # SEDIMENT_SAMPLE_NUM: integer column number, 1-27
4.0        # SEDIMENT_SPECTRAL_SLOPE
1.0        # SEDIMENT_CONCENTRATION, g m^-3
```

### Python wrapper and NetCDF inputs

Generate a new template using the updated installation:

```shell
rtsos PACE_Simulator_DoubleK --pre defaults.nc
```

For a scalar Case 2 selection, update the template with Python:

```python
import numpy as np
import xarray as xr

with xr.open_dataset("defaults.nc") as source:
    inputs = source.load()
inputs["OCEAN_CASE_SELECT"] = np.int32(2)
inputs["sediment_sample_num"] = np.int32(1)
inputs["sediment_concentration"] = np.float32(1.0)  # g m^-3
inputs["Aux_Dir"] = "/absolute/path/to/auxiliary/Data"
inputs["Atmos_Dir"] = "/absolute/path/to/Gas_Absorption_Coefficients"
inputs.to_netcdf("inputs.nc")
```

The template contains arrays for several other parameters. Select their values or
subsets as needed before running. Preview generated NetCDF4/HDF5 scene inputs without running the
radiative-transfer calculation:

```shell
rtsos PACE_Simulator_DoubleK --dry-run inputs.nc preview.nc
```

Run the actual simulations with:

```shell
rtsos PACE_Simulator_DoubleK inputs.nc outputs.nc
```

### Migrating existing inputs

The former floating-point `sediment_index_refraction` / `SEDIMENT_INDEX_REFRACTION`
parameter has been replaced by the integer `sediment_sample_num` /
`SEDIMENT_SAMPLE_NUM`, in the same text-input position. An old value such as `1.2`
is not a valid sample number. There is no unique conversion from a constant index to
a regional mixture; select a sample from the dataset and regenerate the inputs.

This position is read for all non-land input cases (`OCEAN_CASE_SELECT >= 0`), even
though the mineral optical model is used only for Case 2. Use an integer placeholder
such as `1` for the other ocean cases.

For existing NetCDF inputs, the preferred approach is to generate a fresh template and
transfer the desired settings, choosing an integer `sediment_sample_num`. Remove the
obsolete `sediment_index_refraction` coordinate. Do not simply rename that coordinate
while keeping its old refractive-index value. The named input reader now reports a missing required field directly, rather
than shifting subsequent positional fields. The former text layout is still
available for existing workflows.

## Changes to the optical calculations

The following describe the implemented choices, rather than a claim that one empirical
model applies universally to all water types.

- **Mineral absorption and scattering:** sediment scattering uses Mie `Csca`, and
  absorption uses `Cext - Csca`, with the same particle distribution and mass
  normalization. The previous 665 nm extrapolation with an empirical absorption
  subtraction is no longer active. Sediment absorption is therefore not additionally
  added from the old Babin exponential parameterization.
- **Sediment density:** the current approximation evaluates the selected sample's real
  index at 0.55 micrometres, divides it by 1.34, and uses
  `rho = 6.779e6 * n_relative - 5.232e6` in g m^-3. Density is constant with wavelength
  for a selected sample. This empirical estimate is not a measured sample density.
- **Chlorophyll-associated attenuation, Case 2:** the code uses
  `cp(488) = 0.377 * chla**0.53` in m^-1, from
  [Morel (2009), Eq. 17](https://doi.org/10.1029/2008JC004803), and
  `cp(lambda) = cp(488) * (488 / lambda_nm)**gamma_cp`, with `gamma_cp = 1` currently
  fixed in the source. The spectral choice is informed by
  [Boss et al. (2013)](https://doi.org/10.1016/j.mio.2013.11.002).
  Scattering is calculated as `bp = cp - ap`. This is the chlorophyll-associated
  component; the separately computed sediment coefficients are added to it.
- **Backscattering:** Case 2 uses Mie-derived backscattering fractions consistently
  when calculating and reporting the plankton and mineral backscattering coefficients.
  Nearest-band lookups in these coefficient routines are restricted to initialized bands.
- **Absorption normalization:** the UV absorption spectrum is matched to the selected
  visible absorption model at 400 nm for both `ap_select=1` and `ap_select=2`.
  The Ciotti pico basis is anchored at 676 nm and the micro basis at 674 nm, following
  [Ciotti et al. (2002), Table 3](https://doi.org/10.4319/lo.2002.47.2.0404).
- **Inelastic calculations:** enabling Raman scattering or either fluorescence source
  causes initialization over the full existing instrument-band grid. Aerosol phase
  matrices loaded from files must cover the corresponding required bands.

The 0.2–50 micrometre refractive-index grid does not establish the validity range of
the empirical chlorophyll model or extend the simulator's Mie band grid. Its existing
lack of bands below approximately 314.6 nm remains a separate limitation; shorter
wavelength coefficient lookups may use the nearest initialized band. Evaluate UV and
infrared applications separately. Dust-derived mineral mixtures and spherical Mie
particles are also modeling assumptions when representing natural aquatic sediments.

## Fortran interface and rebuilding

`src/core/mineral_refractive_index.f90` stores the tables privately in double
precision. Its public calls are:

```fortran
use mineral_refractive_index, only: ri_dp, read_mineral_ri, interpolate_mineral_ri
integer :: ierr
character(len=512) :: message
real(ri_dp) :: n_real, k_imag

call read_mineral_ri('/absolute/path/to/auxiliary/Data', ierr, message)
if (ierr /= 0) error stop trim(message)
call interpolate_mineral_ri(0.55_ri_dp, 1, n_real, k_imag, ierr, message)
if (ierr /= 0) error stop trim(message)
```

`read_mineral_ri` takes the directory containing the two files and does not return the
tables or wavelength grid. `interpolate_mineral_ri` takes wavelength in micrometres
and a one-based sample number. Both routines accept optional error-code and message
outputs. Without an error-code argument, invalid input terminates the program. The
PACE simulator performs this initialization itself; users do not add these calls to
its parameter files.

Both the PACE Makefile and the core CMake library must include the new module.
After updating sources, use a fresh build directory to avoid stale module files:

```shell
cmake -S . -B build/ocean-optics
cmake --build build/ocean-optics --target rtsos_PACE_Simulator_DoubleK -j 2
```

Configure `HDF5_ROOT` as described in the README if needed. This CMake target produces
`build/ocean-optics/src/rtsos_PACE_Simulator_DoubleK` on macOS/Linux. The legacy Makefile
build produces `rtsos_PACE_Simulator_DoubleK.exe` in its build directory. Rebuild the
executable used by your scripts, or reinstall the updated Python package so its bundled
executable is rebuilt.

## Ocean phase-matrix memory

The core stores the ocean scattering matrices (`PMO`, `PMOX`, and `SPMO`) only
over the particle-ID range used by the ocean layers. Atmospheric particle types
outside that range are neither stored nor evaluated in these ocean matrices.
When `OCEAN_PHMX_ONE=1`, all water layers share one ID, so each ocean matrix has
one particle slot. With `OCEAN_PHMX_ONE=0`, the PACE driver uses consecutive ocean
IDs and retains the separate matrices for those layers. Input formats, particle
IDs, and optical calculations are unchanged; rebuild the executable to use this.

`PMO` storage in bytes is `NQUADO**2 * N_ocean_ids * (MAXMORD+1) * 16 * 8`,
where `N_ocean_ids` is the inclusive ocean particle-ID range. For example, at
`NQUADO=62`, `MAXMORD=40`, and `NUMMIE=104`, a shared water phase matrix reduces
this allocation from about 1.95 GiB to 19.2 MiB. This is the saving for `PMO`
alone; atmospheric matrices, gas tables, and spectral output storage still
contribute to total process memory. Custom core callers with gaps between ocean
IDs retain the intervening slots.

The bounds and numerical-equivalence regression needs only `gfortran`:

```sh
python -B -m unittest discover -s src/checks -p test_ocean_phase_storage.py -v
```

It compares every retained element against the full layout, covering single and
multiple water IDs, scalar/vector calculations, flat/rough interfaces, and
viewing-angle matrices. The small test allocations use the actual core allocation
statements, and run the actual matrix-generation routines with bounds checking.

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| Cannot open `nall27_coarse.dat` or `kall27_coarse.dat` | Both files must be directly inside the configured auxiliary directory; check the path, filenames, and read permissions. |
| Reader expects 127 rows or 27 fields | Download the original coarse-mode pair, retain its layout, and check the file checksums. A saved HTML download page is not a data table. |
| Invalid integer while reading the input | Replace the old refractive-index value with an integer sample number and regenerate the positional input. |
| Sample number outside 1–27 | Select a valid original column; do not use zero-based numbering. |
| Wavelength outside 0.2–50 micrometres | Pass micrometres to the interpolation routine; it does not extrapolate. |
| `CPTCLOCAL<APTCLOCAL` | The chosen absorption and attenuation models imply negative `bp`; inspect the wavelength, chlorophyll concentration, and model choices. The code stops rather than accepting that result. |
| No initialized bands available | Check the Mie initialization sequence and the selected band/inelastic settings. |
| Cannot open `mineral_refractive_index.mod` | Ensure the build configuration includes the new module and rebuild in a fresh directory. |
