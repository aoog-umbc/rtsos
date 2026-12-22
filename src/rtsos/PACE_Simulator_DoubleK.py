# ===============================================================
#  RTSOS – Radiative Transfer model based on Successive Orders of Scattering
#  Copyright (C) 2025  Pengwang Zhai

#  Licensed under the Creative Commons Attribution–NonCommercial 4.0
#  International License (CC BY-NC 4.0).
#  You may use, modify, and share this code for research and
#  educational purposes with proper attribution.
#  Commercial use requires written permission from the author.

#  Full license: https://creativecommons.org/licenses/by-nc/4.0/
#  Contact: Pengwang Zhai  |  [pwzhai@gmail.com]
# ===============================================================

import math
from pathlib import Path
from shutil import copy

from dask.tokenize import tokenize

import xarray as xr

from .core import Program
from .parameters import Parameters as P
from .pace_input import (
    HDF5_INPUT_FORMATS, NAMED_INPUT_FORMATS, LAND_SPECTRAL_DIM, prepare_pace_input, write_pace_input,
    embed_land_spectrum, write_land_spectrum_text, land_spectrum_path,
)


OCEAN_INPUT_FIELDS = frozenset({
    "albedo_ground", "water_depth_max", "chla",
    "phytoplankton_index_refraction", "phytoplankton_spectral_slope",
    "sediment_sample_num", "sediment_spectral_slope", "sediment_concentration",
    "adg440", "bbp660_BackscatterCoeff", "Bp660_BackscatterFraction", "Sdg", "Sbp", "S_Bp",
    "CHLA_HOMOGENEITY", "OCEAN_RAMAN_FLAG", "OCEAN_FCHLA_FLAG", "OCEAN_FCDOM_FLAG",
    "ap_select", "NonPhotochemicalQuenching_FLAG", "OCEAN_PHMX_ONE", "SUN_GLINT_FLAG",
})


class PACE(Program):
    """Class that drives `rtsos PACE_Simulator_DoubleK`"""

    static_input_dims = (LAND_SPECTRAL_DIM,)

    def __init__(self, *args, **kwargs):
        self.program = __name__.replace(".", "_")
        super().__init__(*args, **kwargs)

    def scene_input(self, inputs: xr.Dataset) -> xr.Dataset:
        if bool((inputs.OCEAN_CASE_SELECT < 0).all()):
            # These controls are ignored/disabled by the land calculation.
            return inputs.drop_vars(list(OCEAN_INPUT_FIELDS), errors="ignore")
        return inputs

    def sweep_inputs(self, inputs: xr.Dataset) -> xr.Dataset:
        return super().sweep_inputs(self.scene_input(inputs))

    def infile(self, path: Path, dataset: xr.Dataset,
               input_format: str = "h5") -> tuple[Path, Path]:
        """Write one scene using the same named schema as the generators.

        The public wrapper input may contain sweep dimensions; Program.run
        selects scalar combinations before calling this method. Heritage text
        can still be requested with input_format="txt"; "nml" writes NAMELIST.
        """
        scene = prepare_pace_input(self.scene_input(dataset))
        fmt = input_format.lower().lstrip(".")
        if fmt not in ("txt", *NAMED_INPUT_FORMATS):
            raise ValueError("Unsupported PACE input_format")
        if fmt == "txt" and scene.Use_User_Whitecap_Fraction.item():
            raise ValueError("User whitecap fraction requires named input ('h5', 'nc', or 'nml')")
        identity = embed_land_spectrum(scene, validate_reference=True) if (
            fmt != "txt" and scene.OCEAN_CASE_SELECT.item() < 0
        ) else (scene if scene.OCEAN_CASE_SELECT.item() < 0 else dataset)
        outfile = Path(tokenize(identity, ensure_deterministic=True)).with_suffix(".outfile")
        infile = outfile.with_suffix(".infile." + fmt)
        if fmt != "txt":
            scene = scene.assign_coords(OUTFILE=str(path / outfile))
            write_pace_input(path / infile, scene)
        else:
            self._write_text_input(path / infile, path / outfile, scene)
        return infile, outfile.with_suffix(".outfile.h5")

    def archive_input(self, infile: Path, directory: Path) -> None:
        """Keep archived land scenes usable after their temporary directory is removed."""
        if infile.suffix.lower().lstrip('.') in HDF5_INPUT_FORMATS:
            scene = xr.load_dataset(infile, engine='netcdf4')
            if scene.OCEAN_CASE_SELECT.item() < 0:
                source = land_spectrum_path(scene)
                table = (directory / infile.with_suffix('.land.txt').name).resolve()
                if source.resolve() != table:
                    copy(source, table)
                scene = scene.assign_coords(land_ref_spectra_filename=str(table))
                if 'OUTFILE' in scene:
                    scene = scene.assign_coords(OUTFILE=str(
                        (directory / Path(scene.OUTFILE.item()).name).resolve()
                    ))
                write_pace_input(directory / infile.name, scene)
                return
        super().archive_input(infile, directory)

    def _write_text_input(self, filename: Path, outfile: Path, scene: xr.Dataset) -> None:
        """Serialize only the established positional fields and wind trailer."""
        ocean = scene.OCEAN_CASE_SELECT.item() >= 0

        lines = []
        for name in self.params:
            if not ocean and name in OCEAN_INPUT_FIELDS:
                continue
            if name not in scene:
                raise ValueError("Missing required PACE parameter: " + name)
            param = scene[name]
            lines.append(f"{param.item():<24} # {param.attrs.get('long_name', name)}")
        if not ocean:
            if LAND_SPECTRAL_DIM in scene:
                spectrum_file = filename.with_suffix('.land.txt')
                write_land_spectrum_text(spectrum_file, scene)
                lines.append(str(spectrum_file))
            else:
                lines.append(str(scene.land_ref_spectra_filename.item()))
        lines.append(str(outfile))
        angle = float(scene.Wind_Direction.item())
        if ocean and not math.isnan(angle):
            angle = math.radians(angle)
            lines.append(f"{math.cos(angle):.17g} {math.sin(angle):.17g}  # wind direction cosines (blows toward)")
        filename.write_text("\n".join(lines) + "\n")


def init() -> PACE:
    """Prepare subclass for execution defaults"""

    # Named input values; the order is retained only for heritage text export.
    values = {
        P.Wind_Speed: 5.0,
        P.Wind_Direction: float("nan"),
        P.Use_User_Whitecap_Fraction: 0,
        P.Whitecap_Fraction: 0.01,
        P.Solar_Zenith_Angle: [20.0, 60.0],
        P.wv_pace_ref: 532.0,
        P.tau_ref_hi: [0.1, 0.3],
        P.height_particle_hi: 15.0,
        P.height_particle_variance_hi: 2.0,
        P.tau_ref_low: 0.0,
        P.height_particle_low: -1,
        P.height_particle_variance_low: -1,
        P.Aerosol_Model: -1,
        P.Aerosol_FMF: 0.3,
        P.Relative_Humidity: 0.3,
        P.OCEAN_CASE_SELECT: 1,
        P.albedo_ground: 0.3,
        P.water_depth_max: 200.0,
        P.chla: [0.03, 0.3, 3, 10, 30],
        P.phytoplankton_index_refraction: 1.02,
        P.phytoplankton_spectral_slope: 3.0,
        P.sediment_sample_num: 1,
        P.sediment_spectral_slope: 4.0,
        P.sediment_concentration: 0.0,
        P.adg440: 1.0,
        P.bbp660_BackscatterCoeff: 0.05,
        P.Bp660_BackscatterFraction: 0.01,
        P.Sdg: 0.015,
        P.Sbp: 0.3,
        P.S_Bp: 0.01,
        P.ncolinput: 40,
        P.nquadainput: 40,
        P.nquadoinput: 60,
        P.MAXMORDINPUT: 40,
        P.NTHETAV: 36,
        P.NPHIV: 19,
        P.CHLA_HOMOGENEITY: 1,
        P.OCEAN_RAMAN_FLAG: 1,
        P.OCEAN_FCHLA_FLAG: 1,
        P.OCEAN_FCDOM_FLAG: 1,
        P.ap_select: 1,
        P.MONOCHROMATIC_FLAG: 0,
        P.hyspectral_flag: 0,
        P.NonPhotochemicalQuenching_FLAG: 0,
        P.OCEAN_PHMX_ONE: 1,
        P.ATMOS_ZERO: 0,
        P.SUN_GLINT_FLAG: 0,
        P.gas_abs_flag: 1,
        P.OZONE_COLUMN_DobsonUnit: 345.66,
        P.H2O_COLUMN: 1.4387,
        P.NO2_COLUMN_DobsonUnit: 0.2075,
        P.Pressure_Surface_mb: 1013.0,
        P.WAVEBAND_SEG_FLAG: 0,
        P.AirSensor_Height: 2.2,
        P.pss_flag: 0,
        P.Aux_Dir: "Data",
        P.Atmos_Dir: "Gas_Absorption_Coefficients",
        P.CFILE_AP: "afglus.dat",
        P.Aerosol_Phasematrix_File_Hi: "",
        P.Aerosol_Phasematrix_File_Low: "",
        P.land_ref_spectra_filename: "",
    }

    # create a dataset to hold the inputs as coordinates
    params = P()
    dataset = params.make_dataset(values)

    # the callable object that runs the given program
    # These named controls do not occupy rows in the heritage text layout.
    return PACE(
        defaults=dataset,
        params=tuple(key for key in values if key not in (
            P.Wind_Direction, P.Use_User_Whitecap_Fraction, P.Whitecap_Fraction,
            P.land_ref_spectra_filename,
        )),
    )
