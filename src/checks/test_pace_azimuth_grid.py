"""Compiled regression checks for the PACE viewing-azimuth grid (issue #13).

From the repository root:
    python3 -m unittest discover -s src/checks -p test_pace_azimuth_grid.py -v

Requires gfortran; no optical tables or Python scientific packages are needed.
The probe compiles the actual count expansion and MUPHIOUTASS from the PACE main.
"""

import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


@unittest.skipUnless(shutil.which("gfortran"), "gfortran is required for the compiled grid checks")
class PaceAzimuthGrid(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        source = (Path(__file__).resolve().parents[1] / "pace_simulator" /
                  "main_PACE_Simulator_DoubleK.f90").read_text()
        expansion = re.findall(r"^IF\(WIND_VECTOR_PRESENT\)NPHIOUT=.*$", source, re.MULTILINE)
        routine = re.findall(
            r"^SUBROUTINE MUPHIOUTASS\(.*?^ENDSUBROUTINE MUPHIOUTASS[ \t]*$",
            source, re.MULTILINE | re.DOTALL,
        )
        if len(expansion) != 1 or len(routine) != 1:
            raise RuntimeError("Could not isolate the PACE grid initializer")
        cls.temporary = tempfile.TemporaryDirectory(prefix="rtsos-azimuth-")
        cls.addClassCleanup(cls.temporary.cleanup)
        work = Path(cls.temporary.name)
        driver = work / "probe.f90"
        driver.write_text(f"""program grid_probe
implicit none
integer :: nphiout, i
logical :: wind_vector_present
double precision :: muout(6)
double precision, allocatable :: phiout(:)
read(*,*) nphiout, wind_vector_present
{expansion[0]}
allocate(phiout(nphiout))
call muphioutass(wind_vector_present,6,nphiout,muout,phiout)
write(*,'(i0)') nphiout
do i=1,nphiout
  write(*,'(es26.17)') phiout(i)
end do
end program grid_probe
{routine[0]}
""")
        executable = work / "probe"
        subprocess.run(
            [shutil.which("gfortran"), "-O0", "-fcheck=all",
             "-ffpe-trap=invalid,zero,overflow", str(driver), "-o", str(executable)],
            cwd=work, capture_output=True, text=True, timeout=60, check=True,
        )
        cls.grids = {}
        for count in (1, 2, 3, 19, 61):
            for directional in (False, True):
                result = subprocess.run(
                    [str(executable)], input=f"{count} {'T' if directional else 'F'}\n",
                    cwd=work, capture_output=True, text=True, timeout=10, check=True,
                )
                lines = result.stdout.splitlines()
                angles = tuple(map(float, lines[1:]))
                if len(angles) != int(lines[0]):
                    raise RuntimeError("Incomplete grid probe output")
                cls.grids[count, directional] = angles

    def test_isotropic_grid_retains_half_plane_sampling(self):
        for count in (1, 2, 3, 19, 61):
            angles = self.grids[count, False]
            with self.subTest(count=count):
                self.assertEqual(len(angles), count)
                for index, angle in enumerate(angles):
                    expected = 0.0 if count == 1 else index * math.pi / (count - 1)
                    self.assertAlmostEqual(angle, expected, delta=1e-15)

    def test_directional_grid_contains_all_isotropic_angles_exactly(self):
        for count in (1, 2, 3, 19, 61):
            with self.subTest(count=count):
                self.assertEqual(self.grids[count, True][:count], self.grids[count, False])

    def test_full_circle_preserves_spacing_and_excludes_duplicate_endpoint(self):
        for count in (2, 3, 19, 61):
            angles = self.grids[count, True]
            with self.subTest(count=count):
                self.assertEqual(len(angles), 2 * (count - 1))
                self.assertEqual(angles[0], 0.0)
                self.assertLess(angles[-1], 2 * math.pi)
                self.assertEqual(len(set(angles)), len(angles))
                for index, angle in enumerate(angles):
                    self.assertAlmostEqual(angle, index * math.pi / (count - 1), delta=2e-15)

    def test_single_input_azimuth_keeps_zero_and_180_degrees(self):
        self.assertEqual(self.grids[1, False], (0.0,))
        self.assertEqual(self.grids[1, True], (0.0, math.pi))


if __name__ == "__main__":
    unittest.main()
