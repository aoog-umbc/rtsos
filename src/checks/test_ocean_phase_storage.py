"""Ocean phase storage and numerical equivalence; needs only gfortran.

PYTHONPATH=src python -B -m unittest discover -s src/checks -p test_ocean_phase_storage.py -v
Compiles the actual allocation statements, XJSOALLO, GETPM and GETSPM with bounds
checking. Compare every retained matrix element with the original dense layout.
"""

import itertools
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


def extract(source, kind, name):
    start = re.search(rf'(?im)^\s*(?:DOUBLE PRECISION\s+)?{kind}\s+{name}\b', source)
    end = re.search(rf'(?im)^\s*END\s*{kind}\s+{name}\b', source[start.start():])
    return source[start.start():start.start() + end.end()] + '\n'


@unittest.skipUnless(shutil.which('gfortran'), 'gfortran is required')
class OceanPhaseStorage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix='rtsos-ocean-phase-')
        cls.addClassCleanup(cls.temporary.cleanup)
        work = Path(cls.temporary.name)
        core = Path(__file__).resolve().parents[1] / 'core'
        modules = (core/'rttype_sos_rao_dg.f90').read_text()
        kernels = (core/'rtsos_rao_dg.f90').read_text()
        phases = (core/'rtspecfunc.f90').read_text()
        allocations = []
        for name in ('PMO', 'PMOX'):
            allocations.append(re.search(
                rf'(?im)^\s*ALLOCATE\({name}\(.*\)\)\s*$', kernels,
            ).group(0).strip())
        selected = '\n'.join([
            modules[:modules.index('END MODULE RTUTILITY') + len('END MODULE RTUTILITY')],
            extract(phases, 'SUBROUTINE', 'GETPM'),
            extract(phases, 'SUBROUTINE', 'GETSPM'),
            extract(phases, 'SUBROUTINE', 'FRSNL_R2'),
            extract(kernels, 'SUBROUTINE', 'XJSOALLO'),
            extract(kernels, 'FUNCTION', 'FBTMAT'),
            extract((core/'mathlib.f90').read_text(), 'SUBROUTINE', 'gauss_legendre'),
            'subroutine allocate_ocean(NMUOUTSHFLO)\nuse RTTYPE\nuse RTUTILITY\n'
            'use PHASE_MATRIX_TRUNCATION\ninteger :: NMUOUTSHFLO\n' +
            allocations[0] + '\nif(RAD_MAP) ' + allocations[1] +
            '\nend subroutine allocate_ocean\n',
            # GETPM's dormant direct-integration branch is outside this check.
            'subroutine PHASE_MATRIX_CALC(a,b,c,d,i,matrix)\n'
            'double precision :: a,b,c,d,matrix(4,4)\ninteger :: i\n'
            'error stop "unexpected direct-integration branch"\nend subroutine\n',
            DRIVER,
        ])
        source = work/'check.f90'
        source.write_text(selected)
        cls.executable = work/'check'
        result = subprocess.run([
            shutil.which('gfortran'), '-O0', '-g', '-fcheck=all',
            '-ffpe-trap=invalid,zero,overflow', '-ffree-line-length-none',
            str(source), '-o', str(cls.executable),
        ], cwd=work, capture_output=True, text=True, timeout=60)
        if result.returncode:
            raise AssertionError(result.stdout + result.stderr)

    def test_dense_and_restricted_layouts_are_identical(self):
        for bounds, flat, scalar, mapped in itertools.product(
            [(9, 9), (6, 9), (1, 2)], [0, 1], [0, 1], [0, 1],
        ):
            with self.subTest(bounds=bounds, flat=flat, scalar=scalar, mapped=mapped):
                result = subprocess.run(
                    [str(self.executable), *map(str, (*bounds, flat, scalar, mapped))],
                    capture_output=True, text=True, timeout=30,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


DRIVER = '''program check_storage
use RTTYPE
use RTUTILITY
use PHASE_MATRIX_TRUNCATION
implicit none
integer :: lo,hi,flag,i,l,m,k,pass
character(len=20) :: arg
double precision :: views(2)=[-0.9d0,-0.4d0]
type(MATRIX44),allocatable :: reference(:,:,:,:),reference_x(:,:,:,:),reference_s(:,:,:,:)
call get_command_argument(1,arg)
read(arg,*)lo
call get_command_argument(2,arg)
read(arg,*)hi
call get_command_argument(3,arg)
read(arg,*)flag
FLATO=flag/=0
call get_command_argument(4,arg)
read(arg,*)flag
SCL=flag/=0
call get_command_argument(5,arg)
read(arg,*)flag
RAD_MAP=flag/=0
OCEAN=.true.
OCEAN_NO_TRAN=.false.
LAMB=.false.
VERBOSE_FLAG=.false.
NUMMIE=9
MAXLORD=3
MAXMORD=2
MAXSORD=2
NQUADA=2
NQUADO=2
NWRE=1.34d0
NWIM=0d0
NSQW=NWRE**2
SIGMASQ=0.03d0
allocate(OLYR(2))
OLYR(1)%IPT=lo
OLYR(2)%IPT=hi
allocate(BETAL(NUMMIE,0:MAXLORD),ALPHAL(NUMMIE,0:MAXLORD),ZETAL(NUMMIE,0:MAXLORD), &
         DELTAL(NUMMIE,0:MAXLORD),GAMMAL(NUMMIE,0:MAXLORD),EPSILONL(NUMMIE,0:MAXLORD))
do i=1,NUMMIE
  do l=0,MAXLORD
    BETAL(i,l)=0.1d0*i+0.02d0*l
  enddo
enddo
ALPHAL=BETAL*2d0
ZETAL=BETAL*3d0
DELTAL=BETAL*4d0
GAMMAL=BETAL*5d0
EPSILONL=BETAL*6d0
allocate(DML0A(0:MAXLORD,2,0:MAXMORD),DML2PA(0:MAXLORD,2,0:MAXMORD), &
         DML2NA(0:MAXLORD,2,0:MAXMORD),DML0O(0:MAXLORD,2,0:MAXMORD), &
         DML2PO(0:MAXLORD,2,0:MAXMORD),DML2NO(0:MAXLORD,2,0:MAXMORD), &
         DML0XA(0:MAXLORD,2,0:MAXMORD),DML2PXA(0:MAXLORD,2,0:MAXMORD), &
         DML2NXA(0:MAXLORD,2,0:MAXMORD),DML0XO(0:MAXLORD,2,0:MAXMORD), &
         DML2PXO(0:MAXLORD,2,0:MAXMORD),DML2NXO(0:MAXLORD,2,0:MAXMORD), &
         SDML0(0:MAXLORD,0:MAXMORD),SDML2P(0:MAXLORD,0:MAXMORD),SDML2N(0:MAXLORD,0:MAXMORD), &
         SRDML0(0:MAXLORD,0:MAXMORD),SRDML2P(0:MAXLORD,0:MAXMORD),SRDML2N(0:MAXLORD,0:MAXMORD))
do m=0,MAXMORD
  do i=1,2
    do l=0,MAXLORD
      DML0A(l,i,m)=0.01d0*(1+l+4*i+8*m)
    enddo
  enddo
enddo
DML2PA=DML0A*2d0
DML2NA=DML0A*3d0
DML0O=DML0A*4d0
DML2PO=DML0A*5d0
DML2NO=DML0A*6d0
DML0XA=DML0A*7d0
DML2PXA=DML0A*8d0
DML2NXA=DML0A*9d0
DML0XO=DML0A*10d0
DML2PXO=DML0A*11d0
DML2NXO=DML0A*12d0
SDML0=DML0A(:,1,:)
SDML2P=SDML0*2d0
SDML2N=SDML0*3d0
SRDML0=SDML0
SRDML2P=SDML2P
SRDML2N=SDML2N
allocate(PMA(2,2,NUMMIE,0:MAXMORD),PMAX(2,2,NUMMIE,0:MAXMORD),SPMA(2,NUMMIE,0:MAXMORD),SRPMA(2,NUMMIE,0:MAXMORD))
! Repeat allocations to check cleanup and non-unit bounds across calls.
do pass=1,3
  allocate(PMO(2,2,NUMMIE,0:MAXMORD))
  if(RAD_MAP)allocate(PMOX(2,2,NUMMIE,0:MAXMORD))
  call evaluate()
  reference=PMO
  if(RAD_MAP)reference_x=PMOX
  reference_s=SPMO
  call release_ocean()
  call allocate_ocean(2)
  if(lbound(PMO,3)/=lo .or. ubound(PMO,3)/=hi)error stop 'PMO bounds'
  if(size(PMO,3)/=hi-lo+1)error stop 'PMO storage'
  if(RAD_MAP)then
    if(lbound(PMOX,3)/=lo .or. ubound(PMOX,3)/=hi)error stop 'PMOX bounds'
  endif
  call evaluate()
  if(lbound(SPMO,3)/=lo .or. ubound(SPMO,3)/=hi)error stop 'SPMO bounds'
  do k=lo,hi
    do m=0,MAXMORD
      do i=1,2
        do l=1,2
          if(any(PMO(l,i,k,m)%PHMX/=reference(l,i,k,lbound(reference,4)+m)%PHMX))error stop 'PMO values'
          if(RAD_MAP)then
            if(any(PMOX(l,i,k,m)%PHMX/=reference_x(l,i,k,lbound(reference_x,4)+m)%PHMX))error stop 'PMOX values'
          endif
        enddo
        do l=1,NQUADSO
          if(any(SPMO(l,i,k,m)%PHMX/=reference_s(l,i,k,lbound(reference_s,4)+m)%PHMX))error stop 'SPMO values'
        enddo
      enddo
    enddo
  enddo
  call release_ocean()
enddo
contains
subroutine evaluate()
NQUADSO=2
call XJSOALLO(-0.8d0)
allocate(DML0SO(0:MAXLORD,NQUADSO,0:MAXMORD), &
         DML2PSO(0:MAXLORD,NQUADSO,0:MAXMORD),DML2NSO(0:MAXLORD,NQUADSO,0:MAXMORD))
DML0SO=DML0O(:,1:NQUADSO,:)
DML2PSO=DML0SO*2d0
DML2NSO=DML0SO*3d0
call GETPM(2,views,2,views)
call GETSPM()
end subroutine
subroutine release_ocean()
deallocate(PMO,SPMO,XJSO,WTSO,DML0SO,DML2PSO,DML2NSO)
if(allocated(SFRES_TRANA))deallocate(SFRES_TRANA)
if(allocated(PMOX))deallocate(PMOX)
end subroutine
end program
'''


if __name__ == '__main__':
    unittest.main()
