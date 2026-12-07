"""Regression checks for the RH interpolation in the compiled aerosol module.

From the repository root:
    python3 -m unittest discover -s src/checks -p test_hygroscopic_growth.py -v

Requires gfortran; all compiler outputs are confined to a temporary directory.
"""

import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


_COMPONENTS = ("dust", "water-soluble", "brown carbon", "SOOT", "sea salt")
_AFFECTED = (1, 2, 3)
_DRIVER = """program growth_probe
use aerosol_microphysical_model, only: hygroscopic_growth_emix
implicit none
integer :: status
double precision :: rh, dust, soluble, brown, soot, salt
do
  read(*,*,iostat=status) rh
  if (status /= 0) exit
  call hygroscopic_growth_emix(1d0,1d0,1d0,1d0,1d0,rh,dust,soluble,brown,soot,salt)
  write(*,'(6(es25.16,1x))') rh,dust,soluble,brown,soot,salt
end do
end program growth_probe
"""


@unittest.skipUnless(shutil.which("gfortran"), "gfortran is required for the compiled growth checks")
class HygroscopicGrowth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix="rtsos-growth-")
        cls.addClassCleanup(cls.temporary.cleanup)
        work = Path(cls.temporary.name)
        core = Path(__file__).resolve().parents[1] / "core"
        driver = work / "probe.f90"
        driver.write_text(_DRIVER)
        executable = work / "probe"
        command = [
            shutil.which("gfortran"), "-O0", "-fcheck=all",
            "-ffpe-trap=invalid,zero,overflow", "-o", str(executable),
            str(core / "aerosol_microphysical_model.f90"), str(core / "mathlib.f90"), str(driver),
        ]
        result = subprocess.run(command, cwd=work, capture_output=True, text=True, timeout=60)
        if result.returncode:
            raise RuntimeError("Growth module did not compile:\n" + result.stderr)
        cls.grid = tuple(index / 100000 for index in range(50000, 99001))
        boundary_probes = {index / 1000000 for index in (799999, 800001, 899999, 900001)}
        points = sorted(set(cls.grid) | boundary_probes)
        result = subprocess.run(
            [str(executable)], input="".join(f"{rh:.17g}\n" for rh in points),
            cwd=work, capture_output=True, text=True, timeout=60,
        )
        if result.returncode:
            raise RuntimeError("Growth evaluation failed:\n" + result.stderr)
        cls.growth = {}
        for line in result.stdout.splitlines():
            try:
                values = tuple(map(float, line.split()))
            except ValueError:
                continue
            if len(values) == 6:
                cls.growth[values[0]] = values[1:]
        if set(cls.growth) != set(points):
            raise RuntimeError("Missing growth evaluations in probe output")

    def test_soot_and_brown_carbon_table_knots_are_preserved(self):
        # SOOT agrees with hydrophilic BC in Chin et al. (2002), Table 3.
        # The routine applies the OC factors to BrC. The 98% values are extra
        # anchors in this code, retained here without changing their physics.
        knots = (0.5, 0.7, 0.8, 0.9, 0.95, 0.98, 0.99)
        soot = (1.0, 1.0, 1.2, 1.4, 1.5, 1.7, 1.9)
        brown = (1.2, 1.4, 1.5, 1.6, 1.8, 2.0, 2.2)
        for rh, expected_soot, expected_brown in zip(knots, soot, brown):
            with self.subTest(rh=rh):
                self.assertAlmostEqual(self.growth[rh][3], expected_soot, delta=1e-12)
                self.assertAlmostEqual(self.growth[rh][2], expected_brown, delta=1e-12)

    def test_growth_is_continuous_at_80_and_90_percent(self):
        for boundary in (800000, 900000):
            left = self.growth[(boundary - 1) / 1000000]
            right = self.growth[(boundary + 1) / 1000000]
            for column in _AFFECTED:
                with self.subTest(rh=boundary / 1000000, component=_COMPONENTS[column]):
                    self.assertLess(abs(right[column] - left[column]), 1e-5)

    def test_80_to_90_percent_stays_between_tabulated_endpoints(self):
        lower, upper = self.growth[0.8], self.growth[0.9]
        for column in _AFFECTED:
            values = [self.growth[rh][column] for rh in self.grid if 0.8 <= rh <= 0.9]
            with self.subTest(component=_COMPONENTS[column]):
                self.assertGreaterEqual(min(values), lower[column] - 1e-12)
                self.assertLessEqual(max(values), upper[column] + 1e-12)

    def test_growth_is_finite_and_monotone_over_the_table_range(self):
        for column, component in enumerate(_COMPONENTS):
            values = [self.growth[rh][column] for rh in self.grid]
            with self.subTest(component=component):
                self.assertTrue(all(math.isfinite(value) and value >= 1.0 for value in values))
                self.assertGreaterEqual(min(b - a for a, b in zip(values, values[1:])), -1e-12)
        self.assertTrue(all(self.growth[rh][0] == 1.0 for rh in self.grid))

    def test_reference_results_outside_the_affected_interval_are_unchanged(self):
        # Baseline outputs from the original routine, with unit dry radii.
        references = {
            0.5: (1.0, 1.2381065349757403, 1.2, 1.0, 1.6114393831428278),
            0.75: (1.0, 1.3956578550470873, 1.4453290090028759, 1.0816867415637414, 1.8880436265281635),
            0.8: (1.0, 1.4762039455479981, 1.5, 1.2, 1.9942990947405916),
            0.9: (1.0, 1.6666818740058045, 1.6, 1.4, 2.3885874544457515),
            0.95: (1.0, 1.9047792845780624, 1.8, 1.5, 2.9200195914396616),
            0.98: (1.0, 2.2857351414936748, 2.0, 1.7, 3.9085976527294122),
            0.99: (1.0, 2.5238325520659317, 2.2, 1.9, 4.9086043621265558),
        }
        for rh, expected in references.items():
            for column, value in enumerate(expected):
                with self.subTest(rh=rh, component=_COMPONENTS[column]):
                    self.assertAlmostEqual(self.growth[rh][column], value, delta=1e-12)


if __name__ == "__main__":
    unittest.main()
