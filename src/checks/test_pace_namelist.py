"""PACE NAMELIST reader/writer and optional HDF5-equivalence regressions.

PYTHONPATH=src python -B -m unittest discover -s src/checks -p test_pace_namelist.py -v
Requires gfortran and the normal rtsos Python dependencies. Set RTSOS_PACE_EXECUTABLE,
RTSOS_DATA_DIR and RTSOS_GAS_DIR to enable full executable checks. All outputs are temporary.
"""

import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest

from netCDF4 import Dataset
import numpy as np

from rtsos.PACE_Simulator_DoubleK import init
from rtsos.pace_batch import write_batch_input
from rtsos.pace_input import (
    NAMELIST_FIELDS, input_filename, read_land_spectrum, write_namelist_input,
)


ROOT = Path(__file__).resolve().parents[2]


def scalar_scene():
    program = init()
    return program.defaults.isel({name: 0 for name in program.defaults.dims})


def land_scene():
    scene = scalar_scene().assign_coords(OCEAN_CASE_SELECT=-200)
    scene = scene.assign_coords(land_wavelength_nm=('land_wavelength_nm', [350., 1000.]))
    for name, value in [('land_fiso', .1), ('land_fvol', .2), ('land_fgeo', 0.),
                        ('land_Bpol', 0.), ('land_n_real', 1.4), ('land_n_imag', 0.)]:
        scene[name] = ('land_wavelength_nm', [value, value])
    return scene


@unittest.skipUnless(shutil.which('gfortran'), 'gfortran is required for NAMELIST checks')
class NamelistInputs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory(prefix='rtsos-namelist-probe-')
        cls.addClassCleanup(cls.temporary.cleanup)
        work = Path(cls.temporary.name)
        driver = work / 'probe.f90'
        driver.write_text('''program probe
use pace_namelist_input
implicit none
type(pace_namelist_config) :: config
character(len=4096) :: filename
namelist /parsed/ config
call get_command_argument(1,filename)
call read_pace_namelist_file(trim(filename),config)
write(*,nml=parsed)
end program probe
''')
        cls.executable = work / 'probe'
        subprocess.run(
            [shutil.which('gfortran'), '-O0', '-fcheck=all', '-ffpe-trap=invalid,zero,overflow',
             str(ROOT/'src/pace_simulator/PACE_Namelist_Input.f90'), str(driver),
             '-o', str(cls.executable)],
            cwd=work, capture_output=True, text=True, check=True, timeout=60,
        )

    def setUp(self):
        self.temporary_case = tempfile.TemporaryDirectory(prefix='rtsos-namelist-')
        self.addCleanup(self.temporary_case.cleanup)
        self.directory = Path(self.temporary_case.name).resolve()

    def parse(self, text=None, path=None, success=True):
        if path is None:
            path = self.directory/'scene.nml'
            path.write_text(text)
        result = subprocess.run([str(self.executable), str(path)], cwd=self.directory,
                                capture_output=True, text=True, timeout=10)
        if success:
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout+result.stderr)
            self.assertIn('PACE INPUT ERROR:', result.stdout)
        return result.stdout

    def number(self, dump, name):
        value = re.search(r'CONFIG%'+name.upper()+r'\s*=\s*([^,\s]+)', dump).group(1)
        return float(value.replace('D', 'e'))

    def test_order_case_comments_and_quoted_paths(self):
        a=self.parse("""&RTSOS_INPUT
Aux_Dir='./Data with spaces/it''s here/', Wind_Speed=7, NPHIV=61
ncolinput=20, OUTFILE='output # !.h5'
/
""")
        b=self.parse("""&rtsos_input
outfile='output # !.h5' ! a comment
NCOLINPUT=20, nphiv=61, WIND_SPEED=7d0
aux_dir='./Data with spaces/it''s here/'
/
""")
        self.assertEqual(a,b)
        self.assertEqual(self.number(a,'NPHIV'),61)

    def test_documented_template_matches_reader_defaults(self):
        defaults = self.parse('&RTSOS_INPUT /\n')
        template = ROOT/'Documentation/pace_input_example.nml'
        example = self.parse(path=template)
        self.assertEqual(defaults,example)
        documented = set(re.findall(r'^\s*(?:!\s*)?([A-Za-z0-9_]+)\s*=',
                                   template.read_text(), re.MULTILINE))
        metadata = {'Batch_ID','Case_ID','Input_File','Config_SHA256',
                    'Simulator_Version','Case_Description','Wind_X','Wind_Y'}
        self.assertEqual(documented,NAMELIST_FIELDS-metadata)
        self.assertEqual(self.number(defaults,'NTHETAV'),36)
        self.assertEqual(self.number(defaults,'NPHIV'),19)
        self.assertTrue(math.isnan(self.number(defaults,'Wind_Direction')))

    def test_writer_preserves_values_and_optional_wind_whitecaps(self):
        scene=scalar_scene().assign_coords(Wind_Direction=60.,
                    Use_User_Whitecap_Fraction=1, Whitecap_Fraction=.005)
        path=self.directory/'scene.nml'
        write_namelist_input(path,scene)
        text=path.read_text()
        self.assertIn('&RTSOS_INPUT',text)
        dump=self.parse(path=path)
        self.assertEqual(self.number(dump,'Wind_Direction'),60.)
        self.assertEqual(self.number(dump,'Use_User_Whitecap_Fraction'),1)
        self.assertEqual(self.number(dump,'Whitecap_Fraction'),.005)
        self.assertEqual(self.number(dump,'Relative_Humidity'),scene.Relative_Humidity.item())
        write_namelist_input(path,scalar_scene())
        self.assertNotIn('  Wind_Direction =',path.read_text())

    def test_invalid_names_types_flags_and_nonfinite_values_are_rejected(self):
        for assignment in ['Wrong_Name=2', 'ncolinput="twenty"', 'gas_abs_flag=2',
                           'Wind_Speed=NaN', 'Whitecap_Fraction=Inf',
                           'Wind_Direction=Inf', 'Input_Format_Version=99',
                           "Aux_Dir='"+'a'*361+"'"]:
            with self.subTest(assignment=assignment[:60]):
                self.parse('&RTSOS_INPUT '+assignment+' /\n',success=False)
        self.parse('&SOME_OTHER_GROUP Wind_Speed=7 /\n',success=False)
        self.parse('&RTSOS_INPUT Wind_Speed=7\n',success=False)

    def test_python_writer_rejects_unknown_fields_sweeps_and_unsafe_strings(self):
        program=init()
        for scene in [scalar_scene().assign_coords(Unknown_Parameter=1), program.defaults,
                      scalar_scene().assign_coords(Aux_Dir='line1\nline2')]:
            with self.subTest(scene=str(list(scene.coords))[-80:]), self.assertRaises(ValueError):
                write_namelist_input(self.directory/'bad.nml',scene)
        self.assertFalse((self.directory/'bad.nml').exists())

    def test_writer_schema_matches_native_reader(self):
        dump=self.parse('&RTSOS_INPUT /\n')
        names=set(re.findall(r'CONFIG%([A-Z0-9_]+)\s*=',dump))
        self.assertEqual(names,{name.upper() for name in NAMELIST_FIELDS})

    def test_wrapper_exports_namelist_for_ocean_and_land(self):
        program=init()
        for scene in [scalar_scene(),land_scene()]:
            infile,outfile=program.infile(self.directory,scene,input_format='nml')
            self.assertEqual(infile.suffix,'.nml')
            self.assertEqual(outfile.suffix,'.h5')
            self.parse(path=self.directory/infile)

    def test_batch_naming_provenance_reuse_and_manual_edits(self):
        def write():
            return write_batch_input(scalar_scene(),batch_id='nml',case_id=7,
                      input_format='nml',output_dir=self.directory,
                      wind_vector=(.5,math.sqrt(3)/2),use_user_whitecap_fraction=True,
                      whitecap_fraction=.005,simulator_version='test-build')
        infile,outfile=write()
        self.assertEqual(infile.name,'input_ps_nml_000007.nml')
        self.assertEqual(outfile.name,'output_ps_nml_000007.h5')
        before=infile.stat().st_mtime_ns
        write()
        self.assertEqual(infile.stat().st_mtime_ns,before)
        self.parse(path=infile)
        with (self.directory/'manifest_nml.csv').open(newline='') as stream:
            rows=list(csv.DictReader(stream))
        self.assertEqual(len(rows),1)
        self.assertEqual(rows[0]['fwc_mode'],'prescribed')
        infile.write_text(infile.read_text().replace('Wind_Speed =','Wind_Speed = 7 !'))
        with self.assertRaisesRegex(ValueError,'Existing input differs'):
            write()

    def test_land_companion_table_roundtrip_and_reuse(self):
        def write():
            return write_batch_input(land_scene(),batch_id='land_nml',case_id=1,
                         input_format='nml',output_dir=self.directory)
        infile,_=write()
        sidecar=infile.with_suffix('.land.txt')
        self.assertTrue(sidecar.exists())
        self.assertIn(sidecar.name,self.parse(path=infile))
        arrays=read_land_spectrum(sidecar)
        np.testing.assert_array_equal(arrays['land_wavelength_nm'],[350.,1000.])
        before=sidecar.stat().st_mtime_ns
        write()
        self.assertEqual(sidecar.stat().st_mtime_ns,before)
        sidecar.write_text(sidecar.read_text()+'\n')
        with self.assertRaisesRegex(ValueError,'Existing input differs'):
            write()

    def test_all_standalone_generators_export_namelist(self):
        scripts=ROOT/'test/PACE_Simulator/python_script'
        for name in ('ocean','land','halton'):
            directory=self.directory/name
            directory.mkdir()
            if name=='halton':
                # The Halton script retains its existing sampling workflow.
                code="""import ast
from pathlib import Path
p=Path(SCRIPTS)/'synthetic_Holton_sequence_inputfiles.py'
tree=ast.parse(p.read_text())
tree.body=[node for node in tree.body if isinstance(node,(ast.Import,ast.ImportFrom,ast.FunctionDef,ast.Assign))
           and not (isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='hs' for t in node.targets))]
ns={}
exec(compile(tree,str(p),'exec'),ns)
ns['input_format']='nml'
ns['input_writer']('halton_check',.3,4,0,60.,.1)
"""
            else:
                module='pace_simulator_twolayer_inputfile_'+name
                method='ocean_input_writer(g.filestrbase,g.ipss,g.iocean)' if name=='ocean' else 'pace_land_input_writer(g.filestrbase,g.ipss,g.icase)'
                code=f'import {module} as g\ng.input_format="nml"\ng.{method}\n'
            code='SCRIPTS='+repr(str(scripts))+'\n'+code
            env=dict(os.environ,PYTHONPATH=str(scripts)+os.pathsep+str(ROOT/'src'))
            result=subprocess.run([os.sys.executable,'-B','-c',code],cwd=directory,env=env,
                                  capture_output=True,text=True,timeout=60)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            files=list(directory.glob('*.nml'))
            self.assertEqual(len(files),1)
            self.parse(path=files[0])


@unittest.skipUnless(os.environ.get('RTSOS_PACE_EXECUTABLE') and os.environ.get('RTSOS_DATA_DIR'),
                     'Set RTSOS_PACE_EXECUTABLE and RTSOS_DATA_DIR for solver checks')
class NamelistSolver(unittest.TestCase):
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory(prefix='rtsos-namelist-solver-')
        self.addCleanup(self.temporary.cleanup)
        self.directory=Path(self.temporary.name).resolve()

    def scene(self):
        return scalar_scene().assign_coords(
            Aux_Dir=str(Path(os.environ['RTSOS_DATA_DIR']).resolve())+'/',
            Atmos_Dir=str(Path(os.environ.get('RTSOS_GAS_DIR',os.environ['RTSOS_DATA_DIR'])).resolve())+'/',
            Wind_Speed=7.,Solar_Zenith_Angle=30.,Aerosol_Model=10,tau_ref_hi=.05,
            ncolinput=8,nquadainput=12,nquadoinput=16,MAXMORDINPUT=3,NTHETAV=6,NPHIV=3,
            OCEAN_RAMAN_FLAG=0,OCEAN_FCHLA_FLAG=0,OCEAN_FCDOM_FLAG=0,
            MONOCHROMATIC_FLAG=1,gas_abs_flag=0,WAVEBAND_SEG_FLAG=4,pss_flag=0,
        )

    def run_solver(self,infile):
        log=infile.with_suffix('.log')
        with log.open('w') as stream:
            result=subprocess.run([os.environ['RTSOS_PACE_EXECUTABLE'],str(infile)],
                cwd=self.directory,stdout=stream,stderr=subprocess.STDOUT,timeout=180)
        return result,log.read_text()

    def test_ocean_and_land_outputs_equal_hdf5(self):
        for case,scene in [('isotropic',self.scene().assign_coords(OCEAN_CASE_SELECT=0)),
                ('wind_fwc',self.scene().assign_coords(OCEAN_CASE_SELECT=0,Wind_Direction=60.,
                                     Use_User_Whitecap_Fraction=1,Whitecap_Fraction=.005)),
                ('coupled',self.scene().assign_coords(OCEAN_CASE_SELECT=1,water_depth_max=1.,Wind_Direction=60.)),
                ('land',land_scene().assign_coords(self.scene().coords).assign_coords(OCEAN_CASE_SELECT=-200))]:
            with self.subTest(case=case):
                outputs=[]
                for fmt in ('h5','nml'):
                    infile,outfile=write_batch_input(scene,batch_id='equivalence',case_id=case,
                           input_format=fmt,output_dir=self.directory/case/fmt,simulator_version='regression-build')
                    result,log=self.run_solver(infile)
                    self.assertTrue(result.returncode==0 and outfile.exists(),log[-6000:])
                    outputs.append(outfile)
                with Dataset(outputs[0]) as a,Dataset(outputs[1]) as b:
                    self.assertEqual(set(a.variables),set(b.variables))
                    for name in a.variables:
                        np.testing.assert_array_equal(a[name][...],b[name][...],err_msg=case+': '+name)
                    for name in ('Batch_ID','Case_ID','Config_SHA256','Simulator_Version'):
                        self.assertEqual(a.getncattr(name),b.getncattr(name))

    def test_invalid_controls_fail_before_data_loading(self):
        for assignment in ['NPHIV=0','Wind_Speed=-1','Wind_X=1',
                           'Wind_X=0,Wind_Y=0','Wind_X=1,Wind_Y=0,Wind_Direction=60',
                           'Use_User_Whitecap_Fraction=1,Whitecap_Fraction=1.01',
                           'OCEAN_CASE_SELECT=-200,Use_User_Whitecap_Fraction=1',
                           'OCEAN_CASE_SELECT=-200']:
            with self.subTest(assignment=assignment):
                infile=self.directory/'invalid.NML'
                infile.write_text('&RTSOS_INPUT '+assignment+' /\n')
                result,log=self.run_solver(infile)
                self.assertNotEqual(result.returncode,0)
                self.assertIn('PACE INPUT ERROR:',log)

    def test_default_output_name_short_stem_and_directory_separators(self):
        scene=self.scene().assign_coords(
            OCEAN_CASE_SELECT=0,
            Aux_Dir=str(Path(os.environ['RTSOS_DATA_DIR']).resolve()),
            Atmos_Dir=str(Path(os.environ.get('RTSOS_GAS_DIR',os.environ['RTSOS_DATA_DIR'])).resolve()),
        )
        for name,settings,expected in [
                ('default.NML',scene,self.directory/'default.outfile.h5'),
                ('short.nml',scene.assign_coords(OUTFILE='x'),self.directory/'x.h5')]:
            with self.subTest(name=name):
                infile=self.directory/name
                write_namelist_input(infile,settings)
                result,log=self.run_solver(infile)
                self.assertTrue(result.returncode==0 and expected.exists(),log[-6000:])


if __name__=='__main__':
    unittest.main()
