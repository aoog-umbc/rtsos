"""External PACE land spectra, fingerprints, archival and solver compatibility.

PYTHONPATH=src python -B -m unittest discover -s src/checks -p test_pace_land_input.py -v
RTSOS_PACE_EXECUTABLE, RTSOS_DATA_DIR and RTSOS_GAS_DIR enable solver comparisons.
All generated files are confined to temporary directories.
"""

import os
import shutil
from pathlib import Path
import subprocess
import tempfile
import unittest

from netCDF4 import Dataset
import numpy as np
import xarray as xr

from rtsos.PACE_Simulator_DoubleK import init
from rtsos.pace_batch import configuration_sha256, write_batch_input
from rtsos.pace_input import (
    LAND_SPECTRAL_DIM, LAND_SPECTRAL_NAMES, embed_land_spectrum, prepare_pace_input,
    read_land_spectrum, write_land_spectrum_text, write_pace_input, land_spectrum_path,
)


def land_scene():
    program=init()
    scene=program.defaults.isel({name: 0 for name in program.defaults.dims})
    scene=scene.assign_coords(OCEAN_CASE_SELECT=-200,
                            land_wavelength_nm=(LAND_SPECTRAL_DIM,[350.,1000.]))
    for name,value in [('land_fiso',.1),('land_fvol',.2),('land_fgeo',0.),
                       ('land_Bpol',0.),('land_n_real',1.4),('land_n_imag',0.)]:
        scene[name]=(LAND_SPECTRAL_DIM,[value,value])
    return prepare_pace_input(scene)


class LandInputs(unittest.TestCase):
    def setUp(self):
        self.temporary=tempfile.TemporaryDirectory(prefix='rtsos-land-input-')
        self.addCleanup(self.temporary.cleanup)
        self.directory=Path(self.temporary.name).resolve()
        self.scene=land_scene()

    def test_all_named_formats_use_the_same_filename_and_table(self):
        expected=self.directory/'scene.land.txt'
        contents=[]
        for fmt in ('h5','nc','nml'):
            with self.subTest(fmt=fmt):
                infile=self.directory/('scene.'+fmt)
                write_pace_input(infile,self.scene)
                self.assertTrue(expected.exists())
                contents.append(expected.read_bytes())
                if fmt=='nml':
                    self.assertIn(expected.name,infile.read_text())
                else:
                    stored=xr.load_dataset(infile)
                    self.assertEqual(stored.land_ref_spectra_filename.item(),expected.name)
                    self.assertFalse(set(stored.variables)&set(LAND_SPECTRAL_NAMES))
                    self.assertEqual(configuration_sha256(stored),configuration_sha256(self.scene))
                actual=read_land_spectrum(expected)
                for name in LAND_SPECTRAL_NAMES:
                    np.testing.assert_array_equal(actual[name],self.scene[name])
        self.assertEqual(contents[0],contents[1])
        self.assertEqual(contents[1],contents[2])

    def test_explicit_table_is_shared_and_never_rewritten(self):
        source=self.directory/'shared_surface.txt'
        write_land_spectrum_text(source,self.scene)
        original=source.read_bytes(),source.stat().st_mtime_ns
        referenced=self.scene.drop_dims(LAND_SPECTRAL_DIM).assign_coords(
            land_ref_spectra_filename=str(source))
        for fmt in ('h5','nc','nml'):
            infile=self.directory/('shared.'+fmt)
            write_pace_input(infile,referenced)
            if fmt=='nml':
                self.assertIn(source.name,infile.read_text())
            else:
                self.assertEqual(xr.load_dataset(infile).land_ref_spectra_filename.item(),source.name)
        self.assertEqual((source.read_bytes(),source.stat().st_mtime_ns),original)
        self.assertFalse(list(self.directory.glob('*.land.txt')))

    def test_fingerprint_tracks_referenced_values_and_ignores_reference_path(self):
        paths=[self.directory/name for name in ('first.txt','second.txt')]
        scenes=[]
        for path in paths:
            write_land_spectrum_text(path,self.scene)
            scenes.append(self.scene.drop_dims(LAND_SPECTRAL_DIM).assign_coords(
                          land_ref_spectra_filename=str(path)))
        original=configuration_sha256(scenes[0])
        self.assertEqual(original,configuration_sha256(scenes[1]))
        self.assertEqual(original,configuration_sha256(self.scene))
        changed=self.scene.copy(deep=True)
        changed['land_fiso'][0]=.11
        write_land_spectrum_text(paths[0],changed)
        self.assertNotEqual(original,configuration_sha256(scenes[0]))

    def test_external_source_is_copied_and_loaded_pairs_remain_portable(self):
        source_dir=self.directory/'source'
        source_dir.mkdir()
        source=source_dir/'shared.txt'
        write_land_spectrum_text(source,self.scene)
        original=source.read_bytes()
        referenced=self.scene.drop_dims(LAND_SPECTRAL_DIM).assign_coords(land_ref_spectra_filename=str(source))
        pairs=self.directory/'pairs'
        pairs.mkdir()
        for fmt in ('h5','nc','nml'):
            infile=pairs/('scene.'+fmt)
            write_pace_input(infile,referenced)
            self.assertTrue(infile.with_suffix('.land.txt').exists())
            if fmt=='nml':
                self.assertIn("land_ref_spectra_filename = 'scene.land.txt'",infile.read_text())
            else:
                self.assertEqual(xr.load_dataset(infile).land_ref_spectra_filename.item(),'scene.land.txt')
        self.assertEqual(source.read_bytes(),original)
        moved=self.directory/'moved'
        shutil.move(pairs,moved)
        source.unlink()
        expected=configuration_sha256(self.scene)
        for fmt in ('h5','nc'):
            loaded=xr.load_dataset(moved/('scene.'+fmt))
            self.assertEqual(land_spectrum_path(loaded),moved/'scene.land.txt')
            self.assertEqual(configuration_sha256(loaded),expected)
            rewritten=self.directory/('rewritten_'+fmt)
            rewritten.mkdir()
            write_pace_input(rewritten/'input.h5',loaded)
            saved=xr.load_dataset(rewritten/'input.h5')
            self.assertEqual(saved.land_ref_spectra_filename.item(),'input.land.txt')
            self.assertTrue((rewritten/'input.land.txt').exists())
            self.assertEqual(configuration_sha256(saved),expected)

    def test_conflicting_arrays_and_explicit_table_are_rejected(self):
        source=self.directory/'surface.txt'
        write_land_spectrum_text(source,self.scene)
        conflicting=self.scene.copy(deep=True).assign_coords(land_ref_spectra_filename=str(source))
        conflicting['land_fiso'][0]=.11
        for fmt in ('h5','nc','nml'):
            with self.subTest(fmt=fmt),self.assertRaisesRegex(ValueError,'conflict'):
                write_pace_input(self.directory/('bad.'+fmt),conflicting)

    def test_batch_reuse_checks_the_external_table(self):
        for fmt in ('h5','nc','nml'):
            with self.subTest(fmt=fmt):
                directory=self.directory/fmt
                def write():
                    return write_batch_input(self.scene,batch_id='land',case_id=1,
                                            output_dir=directory,input_format=fmt)
                infile,_=write()
                table=infile.with_suffix('.land.txt')
                before=infile.read_bytes(),infile.stat().st_mtime_ns,table.stat().st_mtime_ns
                write()
                self.assertEqual((infile.read_bytes(),infile.stat().st_mtime_ns,table.stat().st_mtime_ns),before)
                changed=self.scene.copy(deep=True)
                changed['land_fiso'][0]=.11
                write_land_spectrum_text(table,changed)
                with self.assertRaisesRegex(ValueError,'Existing input differs'):
                    write()
                self.assertEqual(infile.read_bytes(),before[0])

    def test_shared_table_edit_prevents_case_id_reuse(self):
        source=self.directory/'shared.txt'
        write_land_spectrum_text(source,self.scene)
        referenced=self.scene.drop_dims(LAND_SPECTRAL_DIM).assign_coords(land_ref_spectra_filename=str(source))
        def write():
            return write_batch_input(referenced,batch_id='shared',case_id=1,output_dir=self.directory)
        write()
        changed=self.scene.copy(deep=True)
        changed['land_fiso'][0]=.11
        write_land_spectrum_text(source,changed)
        with self.assertRaisesRegex(ValueError,'different settings'):
            write()

    def test_existing_embedded_batch_input_is_reused_without_rewriting(self):
        def write():
            return write_batch_input(self.scene,batch_id='legacy',case_id=1,output_dir=self.directory)
        infile,_=write()
        embedded=embed_land_spectrum(xr.load_dataset(infile))
        embedded.to_netcdf(infile,engine='netcdf4',format='NETCDF4')
        infile.with_suffix('.land.txt').unlink()
        before=infile.read_bytes(),infile.stat().st_mtime_ns
        write()
        self.assertEqual((infile.read_bytes(),infile.stat().st_mtime_ns),before)
        self.assertFalse(infile.with_suffix('.land.txt').exists())

    def test_wrapper_dry_run_archives_a_persistent_input_and_spectrum(self):
        program=init()
        outdir=self.directory/'saved'
        work=self.directory/'temporary'
        work.mkdir()
        program.run(self.scene,outdir/'combined.nc',work,dry=True)
        infile,=outdir.glob('*.infile.h5')
        saved=xr.load_dataset(infile)
        table=land_spectrum_path(saved)
        self.assertEqual(table.parent,outdir)
        self.assertTrue(table.exists())
        self.assertFalse(list(work.iterdir()))
        self.assertEqual(Path(saved.OUTFILE.item()).parent,outdir)
        self.assertEqual(configuration_sha256(saved),configuration_sha256(program.scene_input(self.scene)))
        self.assertFalse(set(saved.variables)&set(LAND_SPECTRAL_NAMES))


@unittest.skipUnless(os.environ.get('RTSOS_PACE_EXECUTABLE') and os.environ.get('RTSOS_DATA_DIR'),
                     'Set RTSOS_PACE_EXECUTABLE and RTSOS_DATA_DIR for solver checks')
class LandInputSolver(unittest.TestCase):
    def test_external_formats_and_archived_input_match_embedded_results(self):
        with tempfile.TemporaryDirectory(prefix='rtsos-land-solver-') as temporary:
            directory=Path(temporary)
            scene=land_scene().assign_coords(
                Aux_Dir=str(Path(os.environ['RTSOS_DATA_DIR']).resolve())+'/',
                Atmos_Dir=str(Path(os.environ.get('RTSOS_GAS_DIR',os.environ['RTSOS_DATA_DIR'])).resolve())+'/',
                Aerosol_Model=10,tau_ref_hi=.05,ncolinput=8,nquadainput=12,nquadoinput=16,
                MAXMORDINPUT=3,NTHETAV=6,NPHIV=3,MONOCHROMATIC_FLAG=1,gas_abs_flag=0,
                WAVEBAND_SEG_FLAG=4,pss_flag=0,
            )
            for surface in (-200,-203):
                current=scene.assign_coords(OCEAN_CASE_SELECT=surface)
                results=[]
                for fmt in ('embedded','h5','nc','nml','archived'):
                    with self.subTest(surface=surface,fmt=fmt):
                        label=str(-surface)+'_'+fmt
                        infile=directory/(label+('.nml' if fmt=='nml' else '.nc' if fmt=='nc' else '.h5'))
                        outfile=directory/(label+'_output.h5')
                        settings=current.assign_coords(OUTFILE=str(outfile))
                        if fmt=='embedded':
                            embed_land_spectrum(prepare_pace_input(settings)).to_netcdf(
                                infile,engine='netcdf4',format='NETCDF4')
                        elif fmt=='archived':
                            saved=directory/label
                            saved.mkdir()
                            original=directory/(label+'_temporary.h5')
                            write_pace_input(original,settings)
                            init().archive_input(original,saved)
                            original.with_suffix('.land.txt').unlink()
                            original.unlink()
                            infile=saved/original.name
                            outfile=Path(xr.load_dataset(infile).OUTFILE.item())
                        else:
                            write_pace_input(infile,settings.assign_coords(OUTFILE=outfile.name))
                            moved=directory/label
                            moved.mkdir()
                            table=infile.with_suffix('.land.txt')
                            shutil.move(table,moved/table.name)
                            shutil.move(infile,moved/infile.name)
                            infile=moved/infile.name
                            outfile=moved/outfile.name
                        log=directory/(label+'.log')
                        with log.open('w') as stream:
                            result=subprocess.run([os.environ['RTSOS_PACE_EXECUTABLE'],str(infile)],
                                cwd=directory,stdout=stream,stderr=subprocess.STDOUT,timeout=180)
                        self.assertTrue(result.returncode==0 and outfile.exists(),log.read_text()[-5000:])
                        with Dataset(outfile) as output:
                            results.append({name:output[name][...] for name in output.variables})
                        self.assertEqual(set(results[0]),set(results[-1]))
                        for name in results[0]:
                            np.testing.assert_array_equal(results[0][name],results[-1][name],err_msg=label+': '+name)


if __name__=='__main__':
    unittest.main()
