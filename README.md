<!--
RTSOS — Radiative Transfer model based on Successive Orders of Scattering
Copyright © 2025 Pengwang Zhai.

Licensed under the Creative Commons Attribution–NonCommercial 4.0
International License (CC BY-NC 4.0).
You may use, modify, and share this code for research and
educational purposes with proper attribution.
Commercial use requires written permission from the author.

Full license: https://creativecommons.org/licenses/by-nc/4.0/
Contact: Pengwang Zhai  |  [pwzhai@gmail.com]
-->

# Radiative Transfer model based on Successive Orders of Scattering

The Radiative Transfer model based on Successive Orders of Scattering (RTSOS) solves the
multiple scattering radiative transfer equation from UV, visible, to infrared. It can
handle atmosphere-land or atmosphere-ocean coupled systems. The atmosphere can be a
mixture of molecules, aerosols, and cloud droplets. The land bottom can be Lambertian,
snow surface, Ross-Li, and a number of other surfaces. The ocean waters are modeled by a
mixture of pure ocean water, phytoplankton, and colored dissolved organic matter (CDOM),
and other hydrosols. The sensors can be placed at arbitrary levels in the Earth system.
The output of the sensor can include the full polarized Stokes parameters (I, Q, U, V).
For more information, see [References](#references) at the end of this document.

PACE simulator is a wrapper built around the monochromatic RTSOS, which has a list of
built-in aerosol and ocean inherent optical properties. A publication on the PACE
simulator is published on Frontiers in Remote Sensing
(Zhai et al., 2022).

GSFC AC LUT is a wrapper built around the monochromatic RTSOS which builds look up
tables used in atmospheric correction for retrievals of surface reflectance from
top-of-atmosphere measurements.

## 1. Installation

The software is distributed as source code, so the programs must be built locally. There
are two options for building:
- use `cmake` to build and install the binary RTSOS executables
- use `pip` to build and install the binary RTSOS executables along with their Python
   wrappers

### 1.1A First Option

The software is configured for building with `cmake` on a system with the following
prerequistes available:

- [CMake] >= 3.31
- [HDF5] >= 1.10
- [LAPACK] >= 3.9
- a modern [Fortran] compiler (e.g. gfortran)

One option for installing these prerequistes is through [Conda], which is described in
[section 1.1B](#11b-second-option), but installation with a system package manager is
also suitable.

#### Get the Source Code

You can retrieve the [latest release] by downloading the `.zip` or `.tar.gz` assets from
GitHub. Alternatively, to retrieve the development version, use `git`:

```shell
git clone --filter=blob:none https://github.com/aoog-umbc/rtsos
```

#### Build and Install

Open a Terminal with the working directory at the project root (i.e. where this
README.md is located). Choose an unused name for the RTSOS build directory, and
optionally an existing installation prefix, and call `cmake`. For example, to use a
folder named "build" for the build files and the `.local` folder within your home
directory as the prefix for installation:

```shell
$ cmake -B build --install-prefix ~/.local
```

The `--install-prefix` argument is optional. Now change to the build directory and run
cmake twice more, first with `--build` and then with `--install`.

```shell
$ cd build
$ cmake --build .
$ cmake --install .
```

CMake will display the locations of the binary executables installed. If CMake cannot
find the prerequisties, you can provide an environment variable with the prefix, e.g.
`export HDF5_ROOT=...`. The prefix is the path up to the folder containing a "lib"
folder with the HDF5 libraries.

### 1.1B Second Option

The software is configured for installing with `pip` on a system with the following
prerequistes available:

- [Python] >= 3.12
- [HDF5] >= 1.10
- [LAPACK] >= 3.9
- a modern [Fortran] compiler (e.g. gfortran)

The `pip` installer invokes `scikit-build-core`, a package build-system that uses
`cmake` internally, to build the programs locally. One option for installing the
prerequistes is through [Conda], which is our recommended approach for preparing a
Python environment when choosing to install with `pip`. Set a name for the Conda
environment and create it with the required prerequistes. For example, with "my-project"
as the environment name:

```shell
$ conda create --yes --name my-project python hdf5 lapack
$ conda activate my-project
```

To install the [latest release] of RTSOS from PyPI:

```shell
(my-project) $ pip install rtsos
```

To install the development version of RTSOS from GitHub:

```shell
(my-project) $ pip install git+https://github.com/aoog-umbc/rtsos
```

If installation fails with the message `ERROR: Could not build wheels for rtsos...`,
then CMake may not have found the prerequisties.  You can provide an environment
variable with the prefix, e.g. `export HDF5_ROOT=...`. The prefix is the path up to the
folder containing a "lib" folder with the HDF5 libraries.

### 1.2 Auxiliary Data

In addition to the software, simulating the PACE instruments and generating atmospheric
correction look-up tables requires a collection of data files available from a Zenodo
repository:

https://doi.org/10.5281/zenodo.17410093

The auxiliary data file is named as `RTSOS_data_v1.0_20251022.tar.gz`, which can be
extracted into a convenient location of your choice. You can extract the files by doing
the following in a Terminal with your chosen location as the working directory.

```shell
$ tar -zxf RTSOS_data_v1.0_20251022.tar.gz
```

You will get two directories. One is `Gas_Absorption_Coefficients`, which contains the
gas absorption cross section lookup table for H2O, O2, CH4, CO2, NO2, ozone. This lookup
table was generated by using the Atmospheric Radiative Transfer
Simulator([ARTS](https://www.radiativetransfer.org)) version 2.3 with the HITRAN2020
([Gordon et al. 2022](https://doi.org/10.1016/j.jqsrt.2021.107949)) database.

The other is `Data`, which contains the absorption coefficients of pure water, plankton
particles, the bidirectional reflectance distribution functions of snow surface,
scattering matrix of dust particles, the instrument response functions of ocean color
instrument, HARP2, and SPEXone, and a number of other data files used in the PACE
simulator.

### 1.3 Ocean and Surface Models and Required Data

`OCEAN_CASE_SELECT` selects the lower boundary and, for ocean cases, the water-body
optical model. The text-input generator scripts call this setting
`bottom_case_select[iocean]` or `bottom_case_select[icase]`.

| Value | Model | Model-specific inputs and additional data |
| --- | --- | --- |
| `0` | Ocean interface with a black water body; no water-leaving contribution | Wind speed and ocean-interface settings; no mineral tables |
| `1` | Chlorophyll-based Case 1 water | Chlorophyll, `ap_select`, and water-column settings; no mineral tables |
| `2` | Chlorophyll-associated particles plus mineral sediment | Case 2 particle inputs and the two mineral tables below |
| `3` | Seven-parameter ocean model | Chlorophyll plus six absorption/backscattering parameters; no mineral tables |
| `-200` | Lambertian land reflection mixed with Fresnel specular reflection | External land spectrum with albedo, Lambertian fraction, and refractive index |
| `-201` | Modified Rahman–Pinty–Verstraete (mRPV) land reflection | External land spectrum with `pBRDFa`, `pBRDFk`, `pBRDFb`, `pBRDFe`, and refractive index |
| `-202` | Snow reflection | Land spectral albedo file and `SnowBRDF_Data/brdfPaperMaterial/` auxiliary tables |
| `-203` | Ross–Li land reflection with a polarized term | External land spectrum with `fiso`, `fvol`, `fgeo`, `Bpol`, and refractive index |

All cases still use the standard RTSOS auxiliary data described above. Use the ocean
text-input generator for `0`–`3`, and the separate land generator for `-200`–`-203`;
their positional input layouts differ. The current Python wrapper writes ocean-format
inputs and is not a land-input generator. See the
[ocean and surface guide](Documentation/pace_ocean_optics.md#supported-ocean_case_select-values)
for detailed options, parameter units, land-file columns, and interface limitations.

#### Additional Mineral Data for Case 2

`OCEAN_CASE_SELECT=2` now uses wavelength-dependent, absorbing mineral refractive
indices for the suspended sediment component. Obtain these two additional files from
[Zhang et al.'s dataset, version 1.3](https://zenodo.org/records/14171144):

| Required file | Contents |
| --- | --- |
| `nall27_coarse.dat` | Absolute real refractive index, n |
| `kall27_coarse.dat` | Nonnegative imaginary refractive index, k |

Download both into the **same auxiliary `Data` directory used by the simulator**.
From the directory containing your `Data` folder:

```shell
mkdir -p Data
curl --fail --location --output Data/nall27_coarse.dat \
  'https://zenodo.org/records/14171144/files/nall27_coarse.dat?download=1'
curl --fail --location --output Data/kall27_coarse.dat \
  'https://zenodo.org/records/14171144/files/kall27_coarse.dat?download=1'
```

Set `aux_dir` in the text-input generator, or `Aux_Dir` in the Python wrapper's
NetCDF input, to this directory; an absolute path is recommended. Both tables are
required for Case 2 initialization even when `sediment_concentration=0`. They are
separate downloads from the main RTSOS auxiliary-data bundle; check for them after
extracting an existing bundle.

Use the **coarse** pair with their original filenames. Each file has 127 wavelength
rows and 27 sample columns, without a wavelength column or header. The wavelength
grid is embedded in the Fortran module, so no extra wavelength file is needed at
runtime. The regional sample descriptions are supplied separately in
[NewRegionalSamples.xlsx](https://zenodo.org/records/14171144/files/NewRegionalSamples.xlsx?download=1).

The input is now `sediment_sample_num`, an **integer from 1 to 27**, replacing the
old floating-point `sediment_index_refraction` input. Existing input files need to be
regenerated or migrated. See the [ocean and surface guide](Documentation/pace_ocean_optics.md)
for sample selection, checksums, input examples, model changes, and troubleshooting.

## 2. Usage

The first of two ways to use RTSOS is with a single parameterization, given to the
binary executables as a plain text file. You can do this regardless of the installation
method above; follow the procedures in [section 2.1A](#21a-binary-executables). The
second way to use RTSOS is with multiple parameterizations, given to the Python wrapper
in a single NetCDF file. You can do this if you used the second installation option
[section 1.1B](#11b-second-option); follow the procedures in [section
2.1B](#21b-python-wrapper).

### 2.1A Binary Executables

For monochromatic simulations, see the
[input and output guide](Documentation/SOS_io.md).

### 2.1A.1 PACE Simulator

#### Input Files 

The current version can conveniently generate synthetic datasets for OCI, HARP, and SPEX
for flexible atmospheric and ocean conditions given as parameters. To run the PACE
simulator from the binary executables, users should become familiar with the parameter
file formats. We provided two Python scripts to generate these input files, one for
ocean and the other for land surfaces, respectively, which are located in the
`test/PACE_Simulator/python_script/` folder of the source code repository:

- [pace_simulator_twolayer_inputfile_land.py](https://github.com/aoog-umbc/rtsos/blob/main/test/PACE_Simulator/python_script/pace_simulator_twolayer_inputfile_land.py)
- [pace_simulator_twolayer_inputfile_ocean.py](https://github.com/aoog-umbc/rtsos/blob/main/test/PACE_Simulator/python_script/pace_simulator_twolayer_inputfile_ocean.py)

Run these generators using the RTSOS Python environment. On this workstation,
that environment is `rtsos-project`. From the repository root:

```shell
cd test/PACE_Simulator/python_script
conda activate rtsos-project
python pace_simulator_twolayer_inputfile_ocean.py
```

If you used a different environment name during installation (for example,
`my-project` above), activate that name instead. The prompt should show the
selected project environment. Activating it selects the compatible Python,
NumPy, pandas, xarray, and netCDF4 packages needed to generate HDF5 inputs.

The ocean and land generators use explicit `batch_id` and `case_id` settings for
HDF5/NetCDF and NAMELIST inputs. For example, `batch_id = 'fwc_sweep'`, `case_id = 1`, and
`input_format = 'h5'` produce:

```text
input_ps_fwc_sweep_000001.h5
output_ps_fwc_sweep_000001.h5
manifest_fwc_sweep.csv
```

Choose IDs from a saved case list and set `output_dir` to the batch directory.
The input stores the output basename in `OUTFILE`; the rebuilt simulator resolves
it relative to the input file's directory. The output therefore stays beside the
input when launched from another directory or after the input is moved. Explicit
absolute output paths remain supported. Wind direction and whitecap coverage do not change these filenames. Numeric case
IDs are padded to six digits; string IDs such as `'baseline'` are also supported.
`input_format = 'nc'` changes only the input extension; `input_format = 'nml'`
writes a readable Fortran NAMELIST. Simulator outputs remain `.h5`. Heritage text input retains the historical descriptive naming convention.
The default batch IDs are `ocean` and `land`, respectively, with `case_id = 1`.
Other standalone generators and wrapper-generated filenames are unchanged.

Each input records `Batch_ID`, `Case_ID`, `Input_File`, `Config_SHA256`, and the
full simulation settings. A rebuilt PACE executable copies the IDs, checksum,
actual input path, and `Simulator_Version` label into output root attributes.
The CSV manifest links each case to its filenames, wind settings, requested
whitecap mode/coverage, configuration checksum, and simulator label. The output
also retains `Whitecap_Fraction_Used`, which distinguishes actual coverage from
requested settings for ocean cases. Land manifests leave wind fields blank and
set `fwc_mode` to `not-applicable`; the referenced land surface spectra are covered
by the configuration checksum. `simulator_version` is an optional caller-supplied
executable label, such as a build's Git revision; its default is `'unrecorded'` and it is
not detected or verified against the executable.

Identical cases can be generated again without rewriting the input or adding a
second manifest row. Reusing an ID with different settings or another input
extension raises an error; assign another ID instead. Existing outputs are never
overwritten. Manifest updates are locked to support concurrent batch generation.
The checksum covers normalized input values and the simulator label; auxiliary
file contents and executable bytes are not included. Existing executables can
read these inputs, but must be rebuilt to write the new output provenance.

For example, a saved case list can drive a whitecap sweep from Python:

```python
import pace_simulator_twolayer_inputfile_ocean as ocean

cases = [(1, 0.01), (2, 0.05), (3, 0.10)]  # Keep these IDs when rerunning subsets.
ocean.wind_vector = (0.5, 0.8660254)
ocean.use_user_whitecap_fraction = True
for case_id, fraction in cases:
    ocean.whitecap_fraction = fraction
    input_path = ocean.ocean_input_writer(
        ocean.filestrbase, ocean.ipss, ocean.iocean,
        batch_id='fwc_sweep', case_id=case_id, output_dir='fwc_runs',
    )
    # Run the simulator with input_path; OUTFILE already names the matching output.
```

The land generator uses the same controls. For example:

```python
import pace_simulator_twolayer_inputfile_land as land

input_path = land.pace_land_input_writer(
    land.filestrbase, land.ipss, land.icase,
    batch_id='land_sweep', case_id=1, output_dir='land_runs',
)
```

This writes `land_runs/input_ps_land_sweep_000001.h5` and
`land_runs/manifest_land_sweep.csv`, with `OUTFILE='output_ps_land_sweep_000001.h5'`
resolved beside the input as `land_runs/output_ps_land_sweep_000001.h5`. The seven-column surface table is
`land_runs/input_ps_land_sweep_000001.land.txt`; the input contains its filename. Changing the surface model, its spectral coefficients, or
other settings requires another case ID. Importing either generator creates no
files, so it can be used from a batch driver.

For ocean simulations, ocean inherent optical properties are documented in Zhai et al.
(2017, 2018, 2022).
The current Case 2 implementation and changes since those publications are described
in the [ocean and surface guide](Documentation/pace_ocean_optics.md).
Optional wind-direction input, Python-wrapper controls, and HDF5 metadata are
described in its [wind-direction section](Documentation/pace_ocean_optics.md#optional-wind-direction).

Study each file before you execute them. Most importantly, set `aux_dir` to the path
ending in the `Data` folder and `gas_absorption_coeff_dir` to the path ending in the
`Gas_Absorption_Coefficients` folder.

#### Viewing-azimuth grid with optional wind direction

The PACE simulator generates viewing azimuths from the input count `NPHIOUT`
(`NPHIV` in the Python wrapper). Let this positive integer input count be `N`:

| Wind-vector input | Actual output count | Azimuth range | Spacing in degrees |
| --- | --- | --- | --- |
| Absent or rejected | `N` | `[0,180]`, including both endpoints | `180/(N-1)` for `N > 1` |
| Accepted (`WIND_VECTOR_PRESENT=.TRUE.`) | `2*(N-1)` for `N > 1` | `[0,360)`, including 0 and 180 but excluding 360 | `180/(N-1)` for `N > 1` |

For zero-based sample index `j`, the generated angles in degrees are:

```text
No accepted vector: phi[j] = j * 180/(N-1), j = 0, ..., N-1  (N > 1)
Accepted vector:    phi[j] = j * 180/(N-1), j = 0, ..., 2*(N-1)-1  (N > 1)
```

Without an accepted vector, `N=1` gives only azimuth 0. With an accepted vector,
`N=1` gives two azimuths, 0 and 180.

For example, the usual input count `N=19` produces 19 azimuths at
`0, 10, ..., 180` without an accepted vector. With an accepted vector, the same
input produces **36 azimuths** at `0, 10, ..., 350`. For `N=61`, the respective
outputs are 61 azimuths at `0, 3, ..., 180` and 120 azimuths at `0, 3, ..., 357`.

The full-circle grid doubles the number of intervals and excludes the duplicate
360-degree endpoint. It preserves the half-plane spacing, and its first `N`
angles match the isotropic grid. Older executables used `2*N` full-circle points
at `180/N` spacing, so directional output lengths have changed. Use the actual
`PhiV` coordinate rather than assuming that the output count is `2*NPHIV`.

Grid expansion depends on an **accepted wind vector**, even when its directional
contribution is inactive because the wind speed is below `1e-6` m/s or sun glint
is disabled. Missing or rejected wind input retains the half-plane grid.
Land cases also retain that grid because they do not accept the optional vector.

Read the actual angles from the HDF5 **`PhiV` coordinate**, in degrees; the Stokes
azimuth dimension has length `len(PhiV)`. In wrapper output, `NPHIV` retains the
requested input count and is not the output count when a vector is accepted.
For arbitrary wind directions, use the computed full-circle values instead of
reconstructing the second half-plane by mirror symmetry with the wind held fixed.

The direct glint model and the interface used for multiple scattering have
separate wind-speed thresholds. With sun glint enabled, the current treatments are:

| Wind speed `U` (m/s) | Direct reflected/transmitted sunlight | Multiple-scattering interface (`FLATO`) |
| --- | --- | --- |
| `U < 1e-6` | Flat Fresnel beam | Flat (`.TRUE.`) |
| `1e-6 <= U < 0.5` | Rough-surface glint pattern | Flat (`.TRUE.`) |
| `U >= 0.5` | Rough-surface glint pattern | Isotropic rough surface (`.FALSE.`) |

For rough direct glint, an accepted vector selects wind-dependent Cox-Munk
reflection and transmission with the default roughness parameterization; otherwise
the direct kernels are isotropic Gaussian. The transmission kernel uses the same
wind-oriented slope statistics as reflection, with its own refracting-facet geometry
and transmission Jacobian. The hybrid interval preserves direct glint while
retaining flat-interface scattering, beam-source illumination, and direct-beam
irradiances. Thus, the reported irradiances need not equal an angular integral of
the rough direct-radiance pattern. Smith shadowing retains its isotropic treatment.

The HDF5 metadata records these choices separately:

- `Water_Surface_Model` describes the **direct** radiance kernel: `-1` non-ocean,
  `0` flat beam, `1` isotropic Gaussian, `2` directional Cox-Munk.
- `Multiple_Scattering_Surface_Model` describes the interface selected by **`FLATO`**:
  `-1` non-ocean, `0` flat Fresnel, `1` isotropic Gaussian rough.
- `Wind_Direction_Active` is `1` when directional direct glint is enabled, including
  the hybrid interval. It is `0` below `1e-6` m/s, without an accepted vector, for
  non-Cox-Munk roughness, for land, or when sun glint is disabled.

For example, at `U=0.4` with an accepted vector and glint enabled, these three
values are respectively `2`, `0`, and `1`. Without a vector they are `1`, `0`, and
`0`. Model codes describe the selected kernels even if the glint switch suppresses
the direct contributions. The `1e-6` cutoff is a numerical model choice; it does
not regularize the increasingly narrow directional glint just above zero wind.

The flat-water reflection and transmission routines test azimuth periodically,
so 0 and 360 degrees are equivalent within the existing `1e-6`-radian tolerance.
These automatic grid rules apply to the PACE simulator; the monochromatic
executable continues to use its explicitly supplied viewing angles.

####  Aerosol Models

The `Aerosol_Model[iaerosol]` value in the input file generator scripts is used in the
PACE simulator input file to specify the aerosol models.

In the Python script, `Aerosol_Model` is an array, and `iaerosol` specifies which one of
the aerosol models to use. In the following we use `IAEROSOL` and
`Aerosol_Model[iaerosol]` equivalently. The available `IAEROSOL` settings are:

- Values from 1-10 use the Shettle & Fenn (1979) model.
- Values from 11-20 are the operational aerosol models currently used in
  the atmospheric correction at GSFC (Ahmad et al. 2010). The values span a range of
  fine mode fractions. When using these aerosol models, a value `irh` is also used to
  select relative humidity from the array `RH`.
- The value of `-99` is reserved for the case that a user supplies aerosol
  and cloud phase matrices. See [section 2.2](#21a2-single-scattering-matrix-code) for
  more information.

#### Run the Simulator

Starting from the repository root, enter the generator directory and activate the
RTSOS Python environment before generating a land input file:

```shell
cd test/PACE_Simulator/python_script
conda activate rtsos-project
python pace_simulator_twolayer_inputfile_land.py
```

`rtsos-project` is the tested environment on this workstation. If your RTSOS
environment has a different name, activate that name instead. The prompt should
show the selected project environment. For an ocean input, run
`python pace_simulator_twolayer_inputfile_ocean.py` after the same activation.

New HDF5/NetCDF4 and NAMELIST land inputs store `land_ref_spectra_filename`
and use the same seven-column text spectrum. The generator writes the spectrum
to `<input-stem>.land.txt` beside the input and stores only its basename. A source
table elsewhere is copied into the input directory; local tables can be reused.
Keep the input and spectrum together when moving them; relative spectrum and
output references are resolved from the input directory by the rebuilt reader. Older embedded HDF5/NetCDF4 inputs remain readable. See the
[land spectrum guide](Documentation/pace_ocean_optics.md#land-surface-spectra).

The generators default to `input_format = 'h5'` and write a NetCDF4/HDF5 parameter
file named `input_ps_*.h5`. Below, `input.h5` stands for that generated filename;
replace it with the actual name. Run the rebuilt executable with this file as
its only argument:

```shell
rtsos_PACE_Simulator_DoubleK input.h5
```

If your executable is in the current directory and has the `.exe` suffix, use:

```shell
./rtsos_PACE_Simulator_DoubleK.exe input.h5
```

Set `input_format = 'nml'` for a human-readable Fortran NAMELIST scene and run it
with `rtsos_PACE_Simulator_DoubleK input.nml`. Named settings can be reordered;
omitted values use the defaults in the [commented template](Documentation/pace_input_example.nml).
Wind direction and prescribed whitecap coverage are supported. Land scenes use a
companion `.land.txt` spectrum. See the [NAMELIST guide](Documentation/pace_ocean_optics.md#human-readable-namelist-scenes)
for syntax, paths, defaults and batch provenance.

Set `input_format = 'txt'` in the generator to retain the heritage text format.
See the [shared input format and environment instructions](Documentation/pace_ocean_optics.md#running-the-standalone-generators)
for details.

### 2.1A.2 Single Scattering Matrix Code

If you set `IAEROSOL=-99` in the PACE simulator input file, you will need to prepare the
aerosol phase matrix. A tool was written by [Neranga K. Hannadige](https://scholar.google.com/citations?user=0lAwqNsAAAAJ&hl=en)
to generate the input scattering matrix files for the PACE simulator.

We provided a Python script to generate the input files in the
`test/PACE_Simulator/python_script/` folder of the source code repository:

- [Aerosol_PhaseMatrix_Cal_InputPre.py](https://github.com/aoog-umbc/rtsos/blob/main/test/PACE_Simulator/python_script/Aerosol_PhaseMatrix_Cal_InputPre.py)

In this script, you want to specify `aux_dir` as for the PACE simulator.

```shell
$ python Aerosol_PhaseMatrix_Cal_InputPre.py
```

The script will write a parameter file with a long name, which we refer to here as
`input.txt`. Call the executable with the parameter file as the only argument.

```shell
$ rtsos_Aerosol_Phmx_Cal input.txt
```

The output is an aerosol phase matrix that can be referenced in the parameter file for
the PACE simulator. To do so, set the `aerosol_phasematrix_file_hi` or the
`aerosol_phasematrix_file_low` to the files that are generated with the procedure shown
above.

The single scattering matrix simulation uses the Mie code developed by M. Mishchenko
(Mishchenko et al. 2002). A non spherical dust scattering matrix database is included,
which was provided by Prof. Ping Yang at Texas A&M University (Meng et al. 2010). The
single scattering matrix code assumes either a bimodal (NMODE=2) or trimodal (NMODE=3)
size distribution:

```
----------------------------------------------------------------------
NMODE=2
----------------------------------------------------------------------
Available aerosol modes: 

	*fine mode 		(fmfrac)
		dust like 		(rf1)
		water soluble 	(rf2)
		BrC 			(rf3)
		soot			(1-(rf1+rf2+rf3))
	
	*coarse mode 	(1-fmfrac)
		sea salt		(cmsfrac)
		dust			(1-cmsfrac)
----------------------------------------------------------------------
NMODE=3
----------------------------------------------------------------------
Available aerosol modes:

	*fine mode		(fmfrac)
		water soluble 	(rf2)
		BrC 			(rf3)
		soot			(1-(rf2+rf3))

	*dust mode		(dustfrac)
		dust like		(dsfrac)
		dust			(1-dsfrac)

	*coarse mode 	(1-(fmfrac+dustfrac))
		coarse mode includes sea salt only
----------------------------------------------------------------------

*Note: Different sets of parameters are used for nmode=2 and nmode=3 
		For nmode=2 dustfrac and dsfrac do not exist
		For nmode=3 rf1 and cmsfrac do not exist
```

### 2.1B Python Wrapper

The Python wrapper adds a command line tool `rtsos` with subcommands `GSFC_AC_LUT`,
`PACE_Simulator_DoubleK`, and `Aerosol_Phmx_Cal`. These wrappers presently work by
calling the binary executables `rtsos_GSFC_AC_LUT`, `rtsos_PACE_Simulator_DoubleK`, and
`rtsos_Aerosol_Phmx_Cal` which are included with the install.

The Python wrapper adds the ability to run the programs over arrays of parameters
provided in NetCDF files. To run the PACE simulator with default values from a working
directory that contains the `Data` and `Gas_Absorption_Coefficients` folders, call
`rtsos PACE_Simulator_DoubleK` with two arguments: the first argument is a name
for the NetCDF file where default parameter values will be written, the second argument
is a name for the NetCDF file where outputs will be stored. For example:

```shell
(my-project) $ rtsos PACE_Simulator_DoubleK inputs.nc outputs.nc
```

If a file called `inputs.nc` already exists, then it will be read as a parameter file
and not overwritten.

PACE now writes each executable scene as **NetCDF4/HDF5**, using the same
parameter names, dtypes, and shared writer as the standalone input generators.
Generator `.h5` files can be opened with `xarray.load_dataset` and used by the
wrapper. `.h5`, `.hdf5`, `.hdf`, and NetCDF4 `.nc` scene inputs can also be passed
directly to the rebuilt executable. The wrapper expands scene parameter arrays
into separate runs while retaining each land-spectrum reference. Saved land scene
inputs include a companion spectrum file with persistent paths.
Heritage `.txt` and extensionless inputs remain supported by `READ_PACE_TEXT`.
See the [common input schema and whitecap controls](Documentation/pace_ocean_optics.md#text-and-hdf5-scene-inputs).

For example, enable prescribed whitecap coverage in a wrapper input:

```python
import xarray as xr

ds = xr.load_dataset("defaults.nc")
ds = ds.assign_coords(Use_User_Whitecap_Fraction=1, Whitecap_Fraction=0.01,
                      Wind_Direction=60.0)
ds.to_netcdf("inputs.nc", engine="netcdf4", format="NETCDF4")
```

Leaving `Use_User_Whitecap_Fraction=0` (or omitting it) retains the existing wind
parameterization. The foam albedo remains `WHITECAP_REFLECTANCE(wavelength)`.

For Case 2 runs, obtain the [mineral refractive-index tables](#additional-mineral-data-for-case-2)
and use an integer `sediment_sample_num` in the input dataset. The
[migration instructions](Documentation/pace_ocean_optics.md#migrating-existing-inputs)
explain how older inputs must change.

To run the PACE simulator over non-default parameters, generate a suitable NetCDF
parameter file as follows:

1. Generate a template for the parameters over which you wish to run the PACE simulator.
   ```shell
   (my-project) $ rtsos PACE_Simulator_DoubleK --pre defaults.nc
   ```
1. Using whatever tools you want, update `defaults.nc` with different values for any
   variables in the default dataset. New dimensions are allowed, but every variable must
   be either scalar or one dimensional. Certain coordinates must be scalar, but which
   ones is not presently documented. We refer to the updated parameters file as
   `inputs.nc`.
1. Choose to run `rtsos` on the outer-join of all parameterizations or on subsets
   of all combinations (e.g. for parallel execution):
    - To run all parameterizations in one process, provide the input and output file
      paths:
      ```shell
      (my-project) $ rtsos PACE_Simulator_DoubleK inputs.nc outputs.nc
      ```
    - To run subsets of the parameterizations as separate jobs, add the `--split`
      argument to indicate dimensions and indices over which to slice the inputs.
      ```shell
      (my-project) $ rtsos PACE_Simulator_DoubleK --split=chla:0-2,tau_ref_hi:0 inputs.nc outputs.nc
      (my-project) $ rtsos PACE_Simulator_DoubleK --split=chla:0-2,tau_ref_hi:0 inputs.nc outputs.nc
      (my-project) $ rtsos PACE_Simulator_DoubleK --split=chla:3-4,tau_ref_hi:1 inputs.nc outputs.nc
      (my-project) $ rtsos PACE_Simulator_DoubleK --split=chla:3-4,tau_ref_hi:1 inputs.nc outputs.nc
      ```
      Instead of writing a sinlge `outputs.nc`, multiple `outputs.nc` files are written
      under `outputs/` with results from each job. Once all jobs are complete, use the
      `--combine` argument to combine those outputs into a single file.
      ```shell
      (my-project) $ rtsos PACE_Simulator_DoubleK --combine=chla,tau_ref_hi inputs.nc outputs.nc
      ```
1. Reference `rtsos --help` for additional arguments, such as `--dry-run`.

## References

Ahmad, Z., Franz, B. A., McClain, C. R., Kwiatkowska, E. J., Werdell, J., Shettle, E.
P., & Holben, B. N. (2010). New aerosol models for the retrieval of aerosol optical
thickness and normalized water-leaving radiances from the SeaWiFS and MODIS sensors over
coastal regions and open oceans. Applied Optics, 49(29), 5545.
https://doi.org/10.1364/ao.49.005545

Gordon, I. E., Rothman, L. S., Hargreaves, R. J., Hashemi, R., Karlovets, E. V.,
Skinner, F. M., Conway, E. K., Hill, C., Kochanov, R. V., Tan, Y., Wcisło, P., Finenko,
A. A., Nelson, K., Bernath, P. F., Birk, M., Boudon, V., Campargue, A., Chance, K. V.,
Coustenis, A., … Yurchenko, S. N. (2022). The HITRAN2020 molecular spectroscopic
database. Journal of Quantitative Spectroscopy and Radiative Transfer, 277, 107949.
https://doi.org/10.1016/j.jqsrt.2021.107949

Shettle, E. P. and R. W. Fenn. (1979). “Models for the aerosols of the lower atmosphere
and the effects of humidity variations on their optical properties,” AFGL-TR 790214, U.
S. Air Force Laboratory, Hanscom Air Force Base, Mass..

Meng, Z., Yang, P., Kattawar, G. W., Bi, L., Liou, K. N., & Laszlo, I. (2010).
Single-scattering properties of tri-axial ellipsoidal mineral dust aerosols: A database
for application to radiative transfer calculations. Journal of Aerosol Science, 41(5),
501–512. https://doi.org/10.1016/j.jaerosci.2010.02.008

Mishchenko, M. I., Travis, L. D., & Lacis, A. A. (2002). Scattering, absorption, and
emission of light by small particles. Cambridge, England: Cambridge University Press.
https://search.worldcat.org/title/48932103

Zhai, P., Hu, Y., Trepte, C. R., & Lucker, P. L. (2009). A vector radiative transfer
model for coupled atmosphere and ocean systems based on successive order of scattering
method. Optics Express, 17(4), 2057. https://doi.org/10.1364/oe.17.002057

Zhai, P., Hu, Y., Chowdhary, J., Trepte, C. R., Lucker, P. L., & Josset, D. B.
(2010). A vector radiative transfer model for coupled atmosphere and ocean systems with
a rough interface. Journal of Quantitative Spectroscopy and Radiative Transfer,
111(7–8), 1025–1040. https://doi.org/10.1016/j.jqsrt.2009.12.005

Zhai, P., Hu, Y., Josset, D. B., Trepte, C. R., Lucker, P. L., & Lin, B. (2013).
Advanced angular interpolation in the vector radiative transfer for coupled atmosphere
and ocean systems. Journal of Quantitative Spectroscopy and Radiative Transfer, 115,
19–27. https://doi.org/10.1016/j.jqsrt.2012.09.018

Zhai, P., Hu, Y., Winker, D. M., Franz, B. A., & Boss, E. (2015). Contribution of
Raman scattering to polarized radiation field in ocean waters. Optics Express, 23(18),
23582. https://doi.org/10.1364/oe.23.023582

Zhai, P., Hu, Y., Winker, D. M., Franz, B. A., Werdell, J., & Boss, E. (2017). Vector
radiative transfer model for coupled atmosphere and ocean systems including inelastic
sources in ocean waters. Optics Express, 25(8), A223.
https://doi.org/10.1364/oe.25.00a223

Zhai, P., Boss, E., Franz, B., Werdell, P. J., & Hu, Y. (2018). Radiative Transfer
Modeling of Phytoplankton Fluorescence Quenching Processes. Remote Sensing, 10(8), 1309.
https://doi.org/10.3390/rs10081309

Zhai, P., & Hu, Y. (2022). An improved pseudo spherical shell algorithm for vector
radiative transfer. Journal of Quantitative Spectroscopy and Radiative Transfer, 282,
108132. https://doi.org/10.1016/j.jqsrt.2022.108132

Zhai, P., Gao, M., Franz, B. A., Werdell, P. J., Ibrahim, A., Hu, Y., & Chowdhary, J.
(2022). A Radiative Transfer Simulator for PACE: Theory and Applications. Frontiers in
Remote Sensing, 3. https://doi.org/10.3389/frsen.2022.840188

[CMake]: https://cmake.org/
[LAPACK]: https://www.netlib.org/lapack/
[Fortran]: https://fortran-lang.org/
[HDF5]: https://www.hdfgroup.org/solutions/hdf5/
[Python]: https://python.org
[latest release]: https://github.com/aoog-umbc/rtsos/releases/latest
[Conda]: https://conda.org/
