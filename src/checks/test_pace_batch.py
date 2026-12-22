"""Run with PYTHONPATH=src python -m unittest discover -s src/checks -p test_pace_batch.py.

RTSOS_PACE_EXECUTABLE, RTSOS_DATA_DIR and RTSOS_GAS_DIR enable the solver check.
All generated inputs, outputs and manifests are isolated in temporary directories.
"""

import csv
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from netCDF4 import Dataset
import xarray as xr

from rtsos.PACE_Simulator_DoubleK import init
from rtsos.pace_batch import case_filenames, configuration_sha256, write_batch_input
from rtsos.pace_input import input_filename, prepare_pace_input


def _parallel_case(directory, case):
    return write_batch_input(
        {"OCEAN_CASE_SELECT": 1, "Wind_Speed": 5.0},
        batch_id="parallel", case_id=case, output_dir=directory,
    )[0].name


class BatchInputs(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name).resolve()
        self.parameters = {"OCEAN_CASE_SELECT": 1, "Wind_Speed": 5.0}

    def write(self, case_id=1, **kwargs):
        return write_batch_input(self.parameters, batch_id="fwc_sweep", case_id=case_id,
                                 output_dir=self.directory, **kwargs)

    def manifest(self):
        with (self.directory / "manifest_fwc_sweep.csv").open(newline="") as stream:
            return list(csv.DictReader(stream))

    def test_filenames_and_input_extensions(self):
        for fmt in ("h5", "nc", "HDF5", ".nc"):
            with self.subTest(fmt=fmt):
                infile, outfile = case_filenames("fwc_sweep", 12, fmt)
                self.assertEqual(infile.name, "input_ps_fwc_sweep_000012." + fmt.lower().lstrip("."))
                self.assertEqual(outfile.name, "output_ps_fwc_sweep_000012.h5")
        self.assertEqual(case_filenames("test", "baseline")[0].name, "input_ps_test_baseline.h5")
        self.assertEqual(case_filenames("test", 1), case_filenames("test", "000001"))

    def test_unsafe_ids_and_text_batch_rejected(self):
        for batch, case in [("../escape", 1), ("test", "a/b"), ("test", -1), ("test", True), ("test", 1.2)]:
            with self.subTest(batch=batch, case=case), self.assertRaises(ValueError):
                case_filenames(batch, case)
        with self.assertRaises(ValueError):
            self.write(input_format="txt")
        self.assertFalse(tuple(self.directory.iterdir()))

    def test_three_case_manifest_and_embedded_provenance(self):
        for case, fwc in enumerate((0.01, 0.05, 0.1), 1):
            infile, outfile = self.write(case, wind_vector=(0.5, 0.8660254),
                                         use_user_whitecap_fraction=True, whitecap_fraction=fwc,
                                         simulator_version="test-build")
            self.assertEqual(infile.name, f"input_ps_fwc_sweep_{case:06d}.h5")
            self.assertFalse(outfile.exists())
            scene = xr.load_dataset(infile)
            self.assertEqual(scene.Case_ID.item(), f"{case:06d}")
            self.assertEqual(scene.Batch_ID.item(), "fwc_sweep")
            self.assertEqual(scene.OUTFILE.item(), outfile.name)
            self.assertEqual(scene.Input_File.item(), str(infile))
            self.assertEqual(scene.Config_SHA256.item(), configuration_sha256(scene))
            self.assertAlmostEqual(scene.Wind_Direction.item(), 60.0, places=5)
            self.assertEqual(scene.Whitecap_Fraction.item(), fwc)
        rows = self.manifest()
        self.assertEqual(len(rows), 3)
        self.assertEqual(len({row["config_sha256"] for row in rows}), 3)
        self.assertEqual([row["fwc_requested"] for row in rows], ["0.01", "0.05", "0.1"])

    def test_repeat_is_idempotent_and_output_untouched(self):
        infile, outfile = self.write()
        before = infile.read_bytes()
        modified = infile.stat().st_mtime_ns
        outfile.write_bytes(b"existing solver output")
        self.assertEqual(self.write(), (infile, outfile))
        self.assertEqual(infile.read_bytes(), before)
        self.assertEqual(infile.stat().st_mtime_ns, modified)
        self.assertEqual(outfile.read_bytes(), b"existing solver output")
        self.assertEqual(len(self.manifest()), 1)

    def test_changed_settings_or_format_cannot_reuse_id(self):
        infile, _ = self.write()
        before = infile.read_bytes()
        cases = [dict(wind_vector=(1.0, 0.0)), dict(use_user_whitecap_fraction=True, whitecap_fraction=0.05),
                 dict(input_format="nc"), dict(simulator_version="another-build")]
        for changes in cases:
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, "different settings"):
                self.write(**changes)
        self.assertEqual(infile.read_bytes(), before)
        self.assertEqual(len(self.manifest()), 1)

    def test_tampered_input_cannot_be_reused(self):
        infile, _ = self.write()
        with Dataset(infile, "a") as handle:
            handle["Wind_Speed"][...] = 12.0
        with self.assertRaisesRegex(ValueError, "Existing input differs"):
            self.write()

    def test_orphan_output_does_not_get_assigned_a_new_case(self):
        _, output_name = case_filenames("fwc_sweep", 1)
        output = self.directory / output_name
        output.write_bytes(b"older untracked output")
        with self.assertRaisesRegex(FileExistsError, "without a matching manifest"):
            self.write()
        self.assertEqual(output.read_bytes(), b"older untracked output")
        self.assertFalse(tuple(self.directory.glob("input_ps_*")))

    def test_h5_and_nc_roundtrip(self):
        for case, fmt in enumerate(("h5", "nc"), 1):
            infile, _ = self.write(case, input_format=fmt)
            self.assertEqual(xr.load_dataset(infile).Case_ID.item(), f"{case:06d}")
        self.assertEqual(self.manifest()[0]["fwc_mode"], "wind-derived")
        self.assertEqual(self.manifest()[0]["fwc_requested"], "")

    def test_invalid_fwc_leaves_no_files(self):
        for fraction in (-0.1, 1.1, float("nan")):
            with self.subTest(fraction=fraction), self.assertRaises(ValueError):
                self.write(use_user_whitecap_fraction=True, whitecap_fraction=fraction)
        self.assertFalse(tuple(self.directory.iterdir()))

    def test_checksum_ignores_identity_but_tracks_physical_settings(self):
        scene = prepare_pace_input(self.parameters)
        baseline = configuration_sha256(scene)
        self.assertEqual(baseline, configuration_sha256(scene.assign_coords(OUTFILE="elsewhere", Case_ID="other")))
        self.assertNotEqual(baseline, configuration_sha256(scene.assign_coords(Wind_Speed=6.0)))
        self.assertNotEqual(baseline, configuration_sha256(scene.assign_coords(Wind_Direction=60.0)))

    def test_parallel_generation_preserves_all_rows(self):
        with ProcessPoolExecutor(max_workers=3) as pool:
            names = list(pool.map(_parallel_case, [str(self.directory)] * 6, [1, 2, 3, 1, 2, 3]))
        self.assertEqual(len(set(names)), 3)
        with (self.directory / "manifest_parallel.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual(sorted(row["case_id"] for row in rows), ["000001", "000002", "000003"])

    def test_legacy_helper_is_unchanged(self):
        self.assertEqual(input_filename("old", "h5", True, 0.05), ("input_ps_old_fwc_0.05.h5", "old_fwc_0.05"))
        with self.assertRaises(ValueError):
            input_filename("old", "txt", True, 0.05)

    def test_ocean_generator_import_and_explicit_ids(self):
        scripts = Path(os.environ.get("RTSOS_PACE_GENERATOR_DIR", Path(__file__).resolve().parents[2] / "test/PACE_Simulator/python_script"))
        source = scripts / "pace_simulator_twolayer_inputfile_ocean.py"
        code = (
            "import pace_simulator_twolayer_inputfile_ocean as ocean\n"
            "ocean.input_format = 'h5'\n"
            "from pathlib import Path\n"
            "assert not tuple(Path('.').iterdir()), 'import generated files'\n"
            "ocean.wind_vector = (0.5, 0.8660254)\n"
            "ocean.use_user_whitecap_fraction = True\n"
            "ocean.whitecap_fraction = 0.05\n"
            "ocean.ocean_input_writer(ocean.filestrbase, ocean.ipss, ocean.iocean, batch_id='sample', case_id=42)\n"
        )
        env = dict(os.environ)
        env["PYTHONPATH"] = str(scripts) + os.pathsep + str(Path(__file__).resolve().parents[1])
        subprocess.run([os.sys.executable, "-B", "-c", code], cwd=self.directory, env=env, check=True, capture_output=True, text=True)
        self.assertTrue((self.directory / "input_ps_sample_000042.h5").exists())
        self.assertFalse(tuple(self.directory.glob("*wind*")))
        self.assertTrue(source.is_file())

    def run_land_generator(self, code, surface_index=3):
        scripts = Path(os.environ.get("RTSOS_PACE_GENERATOR_DIR", Path(__file__).resolve().parents[2] / "test/PACE_Simulator/python_script"))
        source = scripts / "pace_simulator_twolayer_inputfile_land.py"
        setup = (
            "import ast, types\nfrom pathlib import Path\n"
            "before = set(Path('.').iterdir())\n"
            f"tree = ast.parse(Path({str(source)!r}).read_text())\n"
            "for node in tree.body:\n"
            "    if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == 'icase' for t in node.targets):\n"
            f"        node.value = ast.copy_location(ast.Constant({surface_index}), node.value)\n"
            "land = types.ModuleType('land_fixture')\n"
            f"land.__file__ = {str(source)!r}\n"
            f"exec(compile(tree, {str(source)!r}, 'exec'), land.__dict__)\n"
            "assert set(Path('.').iterdir()) == before, 'import generated files'\n"
        )
        env = dict(os.environ)
        env["PYTHONPATH"] = str(scripts) + os.pathsep + str(Path(__file__).resolve().parents[1])
        result = subprocess.run([os.sys.executable, "-B", "-c", setup + code], cwd=self.directory,
                                env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_land_generator_formats_and_surface_models(self):
        for fmt in ("h5", "nc"):
            for surface in range(4):
                with self.subTest(fmt=fmt, surface=surface):
                    directory = self.directory / f"{fmt}_{surface}"
                    self.run_land_generator(
                        f"land.input_format = {fmt!r}\n"
                        "import numpy as np, xarray as xr\n"
                        "infile = land.pace_land_input_writer(land.filestrbase, land.ipss, land.icase, "
                        f"batch_id='land_cases', case_id=42, output_dir={str(directory)!r})\n"
                        "scene = xr.load_dataset(infile)\n"
                        "assert scene.Case_ID.item() == '000042'\n"
                        "assert scene.Batch_ID.item() == 'land_cases'\n"
                        "from rtsos.pace_input import read_land_spectrum, land_spectrum_path\n"
                        "spectrum = read_land_spectrum(land_spectrum_path(scene))\n"
                        "for name, value in [('land_wavelength_nm', land.wavelength_land_ref), "
                        "('land_fiso', land.fiso), ('land_fvol', land.fvol), ('land_fgeo', land.fgeo), "
                        "('land_Bpol', land.Bpol), ('land_n_real', land.NMBRE), ('land_n_imag', land.NMBIM)]:\n"
                        "    assert name not in scene\n"
                        "    np.testing.assert_array_equal(spectrum[name], value, err_msg=name)\n",
                        surface_index=surface,
                    )
                    infile = directory / f"input_ps_land_cases_000042.{fmt}"
                    scene = xr.load_dataset(infile)
                    self.assertEqual(scene.OCEAN_CASE_SELECT.item(), (-200, -201, -202, -203)[surface])
                    self.assertEqual(scene.Config_SHA256.item(), configuration_sha256(scene))
                    self.assertEqual(scene.OUTFILE.item(), "output_ps_land_cases_000042.h5")
                    self.assertEqual(scene.land_ref_spectra_filename.item(),
                                     "input_ps_land_cases_000042.land.txt")
                    self.assertFalse(tuple(directory.glob("land_ref_spectra*")))
                    with (directory / "manifest_land_cases.csv").open(newline="") as stream:
                        rows = list(csv.DictReader(stream))
                    self.assertEqual(len(rows), 1)
                    self.assertEqual(rows[0]["fwc_mode"], "not-applicable")
                    self.assertEqual(rows[0]["fwc_requested"], "")
                    self.assertEqual(rows[0]["wind_speed_m_s"], "")
                    self.assertEqual(rows[0]["wind_direction_deg"], "")

    def test_land_surface_changes_require_another_id(self):
        self.run_land_generator(
            "land.input_format = 'h5'\n"
            "import csv, xarray as xr\n"
            "def write(case):\n"
            "    return Path(land.pace_land_input_writer(land.filestrbase, land.ipss, land.icase, batch_id='surface', case_id=case))\n"
            "infile = write(1)\n"
            "before = infile.read_bytes(), infile.stat().st_mtime_ns\n"
            "assert write(1) == infile\n"
            "assert (infile.read_bytes(), infile.stat().st_mtime_ns) == before\n"
            "land.fiso[0] += 0.01\n"
            "try:\n"
            "    write(1)\n"
            "except ValueError as error:\n"
            "    assert 'different settings' in str(error)\n"
            "else:\n"
            "    raise AssertionError('changed surface reused its old ID')\n"
            "second = write(2)\n"
            "assert xr.load_dataset(second).Config_SHA256.item() != xr.load_dataset(infile).Config_SHA256.item()\n"
            "assert (infile.read_bytes(), infile.stat().st_mtime_ns) == before\n"
            "with Path('manifest_surface.csv').open(newline='') as stream:\n"
            "    assert len(list(csv.DictReader(stream))) == 2\n"
        )

    def test_land_heritage_text_keeps_surface_sidecar(self):
        self.run_land_generator(
            "land.input_format = 'txt'\n"
            "land.pace_land_input_writer(land.filestrbase, land.ipss, land.icase)\n"
            "infile, = Path('.').glob('input_ps_LandCase_RossLi_*')\n"
            "lines = infile.read_text().splitlines()\n"
            "assert lines[-2] == 'land_ref_spectra_RossLi'\n"
            "assert lines[-1].startswith('output_ps_LandCase_RossLi_')\n"
            "assert Path(lines[-2]).is_file()\n"
            "assert not tuple(Path('.').glob('manifest_*'))\n"
        )

    @unittest.skipUnless(os.environ.get("RTSOS_PACE_EXECUTABLE") and os.environ.get("RTSOS_DATA_DIR"),
                         "Set RTSOS_PACE_EXECUTABLE and RTSOS_DATA_DIR for the land solver check")
    def test_land_solver_records_provenance(self):
        self.run_land_generator(
            "land.input_format = 'h5'\n"
            "import os\n"
            "land.aux_dir = str(Path(os.environ['RTSOS_DATA_DIR']).resolve()) + '/'\n"
            "land.gas_absorption_coeff_dir = str(Path(os.environ.get('RTSOS_GAS_DIR', os.environ['RTSOS_DATA_DIR'])).resolve()) + '/'\n"
            "land.Aerosol_Model = [10]\nland.iaerosol = 0\n"
            "land.ncolinput = 8\nland.nquadainput = 12\nland.nquadoinput = 16\n"
            "land.MAXMORDINPUT = 3\nland.NTHETAV = 6\nland.NPHIV = 3\n"
            "land.monochromatic_flag = 1\nland.gas_abs_flag = 0\nland.wv_seg_flag = 4\n"
            "land.pss_flag[land.ipss] = 0\n"
            "land.pace_land_input_writer(land.filestrbase, land.ipss, land.icase, batch_id='land_solver', case_id=1, simulator_version='land-regression')\n"
        )
        infile = self.directory / "input_ps_land_solver_000001.h5"
        outfile = self.directory / "output_ps_land_solver_000001.h5"
        with (self.directory / "land_solver.log").open("w") as log:
            result = subprocess.run([os.environ["RTSOS_PACE_EXECUTABLE"], str(infile)], cwd=self.directory,
                                    stdout=log, stderr=subprocess.STDOUT, timeout=180)
        self.assertTrue(result.returncode == 0 and outfile.exists(), (self.directory / "land_solver.log").read_text()[-5000:])
        scene = xr.load_dataset(infile)
        with Dataset(outfile) as output:
            self.assertEqual(output.getncattr("Batch_ID"), "land_solver")
            self.assertEqual(output.getncattr("Case_ID"), "000001")
            self.assertEqual(output.getncattr("Input_File"), str(infile))
            self.assertEqual(output.getncattr("Config_SHA256"), scene.Config_SHA256.item())
            self.assertEqual(output.getncattr("Simulator_Version"), "land-regression")
            self.assertEqual(int(output["Bottom_Case"][...]), -203)
        baseline = os.environ.get("RTSOS_PACE_BASELINE")
        if baseline:
            baseline_input = self.directory / "baseline_land.h5"
            baseline_output = self.directory / "baseline_land_output.h5"
            scene.assign_coords(OUTFILE=str(baseline_output)).to_netcdf(baseline_input, engine="netcdf4")
            with (self.directory / "baseline_land.log").open("w") as log:
                result = subprocess.run([baseline, str(baseline_input)], cwd=self.directory,
                                        stdout=log, stderr=subprocess.STDOUT, timeout=180)
            self.assertTrue(result.returncode == 0 and baseline_output.exists(), (self.directory / "baseline_land.log").read_text()[-5000:])
            import numpy as np
            with Dataset(outfile) as updated, Dataset(baseline_output) as previous:
                self.assertEqual(set(updated.variables), set(previous.variables))
                for name in previous.variables:
                    np.testing.assert_array_equal(updated[name][...], previous[name][...], err_msg=name)

    @unittest.skipUnless(os.environ.get("RTSOS_PACE_EXECUTABLE") and os.environ.get("RTSOS_DATA_DIR"),
                         "Set RTSOS_PACE_EXECUTABLE and RTSOS_DATA_DIR for the solver check")
    def test_rebuilt_solver_records_provenance(self):
        program = init()
        scene = program.defaults.isel({name: 0 for name in program.defaults.dims})
        scene = scene.assign_coords(
            Aux_Dir=str(Path(os.environ["RTSOS_DATA_DIR"]).resolve()) + "/",
            Atmos_Dir=str(Path(os.environ.get("RTSOS_GAS_DIR", os.environ["RTSOS_DATA_DIR"])).resolve()) + "/",
            OCEAN_CASE_SELECT=0, Wind_Speed=5.0, Solar_Zenith_Angle=45.0,
            Aerosol_Model=10, tau_ref_hi=0.05, ncolinput=8, nquadainput=12,
            nquadoinput=16, MAXMORDINPUT=3, NTHETAV=6, NPHIV=3,
            OCEAN_RAMAN_FLAG=0, OCEAN_FCHLA_FLAG=0, OCEAN_FCDOM_FLAG=0,
            MONOCHROMATIC_FLAG=1, gas_abs_flag=0, WAVEBAND_SEG_FLAG=4, pss_flag=0,
        )
        infile, outfile = write_batch_input(
            scene, batch_id="solver", case_id=7, output_dir=self.directory,
            wind_vector=(0.5, 0.8660254), use_user_whitecap_fraction=True,
            whitecap_fraction=0.05, simulator_version="regression-build",
        )
        with (self.directory / "solver.log").open("w") as log:
            result = subprocess.run([os.environ["RTSOS_PACE_EXECUTABLE"], str(infile)],
                                    cwd=self.directory, stdout=log, stderr=subprocess.STDOUT, timeout=180)
        self.assertTrue(result.returncode == 0 and outfile.exists(), (self.directory / "solver.log").read_text()[-5000:])
        checksum = xr.load_dataset(infile).Config_SHA256.item()
        with Dataset(outfile) as output:
            self.assertEqual(output.getncattr("Batch_ID"), "solver")
            self.assertEqual(output.getncattr("Case_ID"), "000007")
            self.assertEqual(output.getncattr("Config_SHA256"), checksum)
            self.assertEqual(output.getncattr("Input_File"), str(infile))
            self.assertEqual(output.getncattr("Simulator_Version"), "regression-build")
            self.assertAlmostEqual(float(output["Whitecap_Fraction_Used"][...]), 0.05, places=6)
            self.assertEqual(int(output["Use_User_Whitecap_Fraction"][...]), 1)
        baseline = os.environ.get("RTSOS_PACE_BASELINE")
        if baseline:
            baseline_input, baseline_output = write_batch_input(
                scene, batch_id="baseline", case_id=7, output_dir=self.directory,
                wind_vector=(0.5, 0.8660254), use_user_whitecap_fraction=True,
                whitecap_fraction=0.05, simulator_version="regression-build",
            )
            with (self.directory / "baseline.log").open("w") as log:
                subprocess.run([baseline, str(baseline_input)], cwd=self.directory,
                               stdout=log, stderr=subprocess.STDOUT, check=True, timeout=180)
            import numpy as np
            with Dataset(outfile) as updated, Dataset(baseline_output) as previous:
                self.assertEqual(set(updated.variables), set(previous.variables))
                for name in previous.variables:
                    np.testing.assert_array_equal(updated[name][...], previous[name][...], err_msg=name)
        before = outfile.read_bytes()
        with (self.directory / "repeat.log").open("w") as log:
            subprocess.run([os.environ["RTSOS_PACE_EXECUTABLE"], str(infile)], cwd=self.directory,
                           stdout=log, stderr=subprocess.STDOUT, timeout=30)
        self.assertEqual(outfile.read_bytes(), before)
        self.assertIn("output filename exist", (self.directory / "repeat.log").read_text())


if __name__ == "__main__":
    unittest.main()
