"""PACE output paths follow the input directory; absolute overrides remain valid.

PYTHONPATH=src python -B -m unittest discover -s src/checks -p test_pace_output_paths.py -v
Set RTSOS_PACE_EXECUTABLE, RTSOS_DATA_DIR and RTSOS_GAS_DIR for relocation checks.
"""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest

import xarray as xr

from rtsos.PACE_Simulator_DoubleK import init
from rtsos.pace_batch import configuration_sha256, write_batch_input
from rtsos.pace_input import prepare_pace_input, write_namelist_input


ROOT=Path(__file__).resolve().parents[2]


class OutputPathWriter(unittest.TestCase):
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory(prefix='rtsos-output-writer-')
        self.addCleanup(self.temporary.cleanup)
        self.directory=Path(self.temporary.name).resolve()
        self.parameters={'OCEAN_CASE_SELECT':0,'Wind_Speed':5.}

    def write(self,fmt):
        return write_batch_input(self.parameters,batch_id='paths',case_id=1,
                                 input_format=fmt,output_dir=self.directory/fmt)

    def test_generators_store_basename_for_all_named_formats(self):
        for fmt in ('h5','nc','nml'):
            with self.subTest(fmt=fmt):
                infile,outfile=self.write(fmt)
                self.assertEqual(outfile.parent,infile.parent)
                if fmt=='nml':
                    self.assertIn("OUTFILE = '"+outfile.name+"'",infile.read_text())
                    self.assertNotIn(str(outfile),infile.read_text())
                else:
                    self.assertEqual(xr.load_dataset(infile).OUTFILE.item(),outfile.name)

    def test_existing_absolute_hdf5_batch_reference_is_reused(self):
        for fmt in ('h5','nc'):
            with self.subTest(fmt=fmt):
                infile,outfile=self.write(fmt)
                stored=xr.load_dataset(infile).assign_coords(OUTFILE=str(outfile))
                stored.to_netcdf(infile,engine='netcdf4',format='NETCDF4')
                before=infile.read_bytes(),infile.stat().st_mtime_ns
                self.write(fmt)
                self.assertEqual((infile.read_bytes(),infile.stat().st_mtime_ns),before)

    def test_existing_absolute_namelist_batch_reference_is_reused(self):
        infile,outfile=self.write('nml')
        legacy=prepare_pace_input(self.parameters).assign_coords(Simulator_Version='unrecorded')
        checksum=configuration_sha256(legacy)
        legacy=legacy.assign_coords(Batch_ID='paths',Case_ID='000001',Input_File=str(infile),
                                   OUTFILE=str(outfile),Config_SHA256=checksum,Case_Description='')
        write_namelist_input(infile,legacy)
        # Reproduce the header written before input-relative output resolution.
        text=infile.read_text().replace(
            '! PACE input. Relative OUTFILE and land spectrum paths use the input directory.\n'
            '! Relative auxiliary paths use the process working directory.\n',
            '! PACE single-scene input. Relative paths use the process working directory.\n')
        infile.write_text(text)
        before=infile.read_bytes(),infile.stat().st_mtime_ns
        self.write('nml')
        self.assertEqual((infile.read_bytes(),infile.stat().st_mtime_ns),before)

    def test_different_output_destination_cannot_reuse_case(self):
        infile,_=self.write('h5')
        stored=xr.load_dataset(infile).assign_coords(OUTFILE='elsewhere/output.h5')
        stored.to_netcdf(infile,engine='netcdf4',format='NETCDF4')
        with self.assertRaisesRegex(ValueError,'Existing input differs'):
            self.write('h5')


@unittest.skipUnless(shutil.which('gfortran'),'gfortran is required for path resolution checks')
class OutputPathResolution(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary=tempfile.TemporaryDirectory(prefix='rtsos-output-probe-')
        cls.addClassCleanup(cls.temporary.cleanup)
        work=Path(cls.temporary.name)
        source=(ROOT/'src/pace_simulator/main_PACE_Simulator_DoubleK.f90').read_text()
        routines=[]
        for name in ('DEFAULT_PACE_OUTFILE','RESOLVE_PACE_OUTFILE'):
            match=re.search(r'^SUBROUTINE '+name+r'\(.*?^END SUBROUTINE '+name+r'\s*$',
                            source,re.MULTILINE|re.DOTALL)
            if match is None:raise RuntimeError('Cannot isolate '+name)
            routines.append(match.group())
        match=re.search(r'^LOGICAL FUNCTION PACE_PATH_IS_ABSOLUTE\(.*?^END FUNCTION PACE_PATH_IS_ABSOLUTE\s*$',
                        source,re.MULTILINE|re.DOTALL)
        if match is None:raise RuntimeError('Cannot isolate PACE_PATH_IS_ABSOLUTE')
        routines.append(match.group())
        driver=work/'probe.f90'
        driver.write_text('''program output_probe
implicit none
character(len=4096) :: filename
character(len=360) :: outfile
integer :: use_default
read(*,'(A)')filename
read(*,'(A)')outfile
read(*,*)use_default
if(use_default/=0)call default_pace_outfile(trim(filename))
call resolve_pace_outfile(trim(filename))
write(*,'(A)')trim(outfile)
contains
'''+ '\n'.join(routines)+'''
subroutine input_error(message)
character(len=*),intent(in) :: message
write(*,'(A)')trim(message)
error stop 1
end subroutine input_error
end program output_probe
''')
        cls.executable=work/'probe'
        subprocess.run([shutil.which('gfortran'),'-O0','-fcheck=all',str(driver),'-o',str(cls.executable)],
                       cwd=work,check=True,capture_output=True,text=True,timeout=60)

    def resolve(self,infile,outfile='',default=False,success=True):
        result=subprocess.run([str(self.executable)],input=f'{infile}\n{outfile}\n{int(default)}\n',
                              capture_output=True,text=True,timeout=10)
        if success:self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        else:self.assertNotEqual(result.returncode,0)
        return result.stdout.strip()

    def test_relative_paths_follow_input_directory(self):
        for infile,outfile,expected in [
                ('/data/scenes/input.nc','output.h5','/data/scenes/output.h5'),
                ('scenes/input.nml','output.h5','scenes/output.h5'),
                ('scenes/input.txt','results/output','scenes/results/output.h5'),
                ('input.h5','output','output.h5'),
                ('/data with spaces/input.nc','x','/data with spaces/x.h5')]:
            with self.subTest(infile=infile):
                self.assertEqual(self.resolve(infile,outfile),expected)

    def test_absolute_destinations_are_preserved(self):
        for destination in ['/other/output.h5',r'C:\other\output.h5',r'\\server\share\output.h5']:
            with self.subTest(destination=destination):
                self.assertEqual(self.resolve('/data/input.nml',destination),destination)

    def test_default_names_do_not_duplicate_input_directory(self):
        for infile,expected in [
                ('/data/scenes/input.nc','/data/scenes/input.outfile.h5'),
                ('scenes/input.nml','scenes/input.outfile.h5'),
                ('dir.with.dots/input','dir.with.dots/input.outfile.h5'),
                ('input.NML','input.outfile.h5')]:
            with self.subTest(infile=infile):
                self.assertEqual(self.resolve(infile,default=True),expected)

    def test_overlong_resolved_paths_are_rejected(self):
        message=self.resolve('/'+'a'*320+'/input.nc','b'*50,success=False)
        self.assertIn('too long',message)


@unittest.skipUnless(os.environ.get('RTSOS_PACE_EXECUTABLE') and os.environ.get('RTSOS_DATA_DIR'),
                     'Set RTSOS_PACE_EXECUTABLE and RTSOS_DATA_DIR for solver checks')
class OutputPathSolver(unittest.TestCase):
    def test_relocated_inputs_write_outputs_beside_input_from_another_working_directory(self):
        with tempfile.TemporaryDirectory(prefix='rtsos-output-relocation-') as temporary:
            directory=Path(temporary).resolve()
            program=init()
            scene=program.defaults.isel({name:0 for name in program.defaults.dims}).assign_coords(
                Aux_Dir=str(Path(os.environ['RTSOS_DATA_DIR']).resolve())+'/',
                Atmos_Dir=str(Path(os.environ.get('RTSOS_GAS_DIR',os.environ['RTSOS_DATA_DIR'])).resolve())+'/',
                OCEAN_CASE_SELECT=0,Aerosol_Model=10,tau_ref_hi=.05,ncolinput=8,
                nquadainput=12,nquadoinput=16,MAXMORDINPUT=3,NTHETAV=6,NPHIV=3,
                OCEAN_RAMAN_FLAG=0,OCEAN_FCHLA_FLAG=0,OCEAN_FCDOM_FLAG=0,
                MONOCHROMATIC_FLAG=1,gas_abs_flag=0,WAVEBAND_SEG_FLAG=4,pss_flag=0,
            )
            for fmt in ('h5','nc','nml','txt'):
                with self.subTest(fmt=fmt):
                    original=directory/fmt/'original'
                    moved=directory/fmt/'moved'
                    launch=directory/fmt/'launch'
                    for path in (original,moved,launch):path.mkdir(parents=True)
                    if fmt=='txt':
                        inname,outname=program.infile(original,scene,input_format='txt')
                        infile=original/inname
                        output_name=outname.name
                        lines=infile.read_text().splitlines()
                        lines[-1]=output_name
                        infile.write_text('\n'.join(lines)+'\n')
                    else:
                        infile,outfile=write_batch_input(scene,batch_id='relocation',case_id=1,
                                                        input_format=fmt,output_dir=original)
                        output_name=outfile.name
                    relocated=moved/infile.name
                    shutil.move(infile,relocated)
                    argument=os.path.relpath(relocated,launch) if fmt in ('nc','txt') else str(relocated)
                    log=launch/'run.log'
                    with log.open('w') as stream:
                        result=subprocess.run([os.environ['RTSOS_PACE_EXECUTABLE'],argument],cwd=launch,
                            stdout=stream,stderr=subprocess.STDOUT,timeout=180)
                    self.assertTrue(result.returncode==0 and (moved/output_name).exists(),log.read_text()[-5000:])
                    self.assertFalse((launch/output_name).exists())
                    self.assertFalse((original/output_name).exists())


if __name__=='__main__':unittest.main()
