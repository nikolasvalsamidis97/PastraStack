"""Check the shipped executable from outside the checkout, with no Python PATH."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from astropy.io import fits


def main():
    bundle = Path(sys.argv[1]).expanduser().resolve()
    executable = (bundle/'PastraStackWorker.exe' if sys.platform == 'win32'
                  else bundle/'Contents/MacOS/PastraStack')
    system_path = str(Path(os.environ['SystemRoot'])/'System32') if sys.platform == 'win32' else '/usr/bin:/bin'
    environment = dict(os.environ, PATH=system_path, PYTHONPATH='', PYTHONNOUSERSITE='1', PYTHONUTF8='1')
    environment.pop('PYTHONHOME', None)
    environment.pop('VIRTUAL_ENV', None)
    with tempfile.TemporaryDirectory(prefix='PastraStack space é test ') as temporary:
        folder = Path(temporary)
        def worker(job):
            completed = subprocess.run([str(executable), '--pastrastack-worker'],
                                       input=json.dumps(job), text=True, encoding='utf-8', capture_output=True,
                                       cwd=folder, env=environment, timeout=120,
                                       creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0)
            if completed.returncode:
                raise RuntimeError(completed.stdout + completed.stderr)
            responses = [line.removeprefix('PASTRA_GUI_RESULT ') for line in completed.stdout.splitlines()
                         if line.startswith('PASTRA_GUI_RESULT ')]
            assert len(responses) == 1, completed.stdout + completed.stderr
            return json.loads(responses[0])
        yy,xx = np.indices((64,64))
        cube = np.stack([100+2000*np.exp(-((xx-32-i*.12)**2+(yy-32+i*.08)**2)/(2*(1.5+i*.05)**2))
                         for i in range(10)])
        source = folder/'science.fits'
        fits.writeto(source, cube)
        result = worker({'action':'preview', 'source':str(source), 'index':2,
                         'preview_path':str(folder/'preview.npy')})
        assert result['count'] == 10 and result['index'] == 2
        np.testing.assert_allclose(np.load(result['path']), cube[2])
        print('Bundled FITS preview: passed', flush=True)
        # A real binary SER header/payload, independent of the installed reader.
        import struct
        ser_source = folder/'recording.ser'
        ser_pixels = np.round(cube).astype('<u2')
        ser_header = struct.pack('<14s7I40s40s40sQQ', b'LUCAM-RECORDER', 0, 0, 0,
                                 64, 64, 16, 10, b'', b'Test camera', b'', 0, 0)
        ser_source.write_bytes(ser_header+ser_pixels.tobytes())
        for index in (0, 9):
            preview = worker({'action':'preview', 'source':str(ser_source), 'index':index,
                              'preview_path':str(folder/'ser_preview.npy')})
            assert preview['count']==10 and preview['index']==index
            np.testing.assert_array_equal(np.load(preview['path']),ser_pixels[index])
        ser_result = worker({'action':'stack', 'source':str(ser_source), 'groups':'10',
                             'options':{'output_dir':str(folder/'ser_result'), 'method':'mean',
                                        'alignment':'core', 'core':{}, 'reference_index':0,
                                        'processing':{'bad_pixels':False}}})
        assert ser_result['accepted']==10 and ser_result['images'][0]['frames']==1
        reopened = worker({'action':'open', 'path':str(folder/'ser_result'),
                           'groups':'50, auto', 'create_groups':True})
        assert reopened['images'][0]['frames']==5
        automatic = reopened['images'][1]
        assert automatic['auto_summary'] and 1 <= automatic['frames'] <= 10
        assert fits.getheader(automatic['path'])['NCOMBINE'] == automatic['frames']
        assert not list((folder/'ser_result/data').glob('*.npy'))
        print('Bundled SER preview, direct stacking and compact group replay: passed', flush=True)
        empty_calibration = folder/'empty_calibration'
        empty_calibration.mkdir()
        for method in ('mean', ['drizzle',.8,.5]):
            name = method if isinstance(method,str) else method[0]
            result = worker({'action':'stack', 'source':str(source), 'groups':'5,30,100',
                             'options':{'output_dir':str(folder/name), 'method':method, 'storage':'cached',
                                        'calibration':str(empty_calibration),
                                        'alignment':'core', 'core':{}, 'reference_index':0,
                                        'processing':{'bad_pixels':False}}})
            assert result['accepted'] == 10
            assert sum(result['diagnostics']['histogram']) == 10
            assert len(result['comparison']['images']) == 2
            assert [image['frames'] for image in result['images']] == [1,3,10]
            data,header = fits.getdata(result['images'][-1]['path'], header=True, memmap=False)
            assert np.isfinite(data).any()
            assert header['OUTSCALE'] == (1 if name == 'mean' else .5)
            metadata = json.loads((folder/name/'data/processing.json').read_text())
            assert metadata['calibration'] is None
            print(f'Bundled {name} stacking with empty calibration folder: passed', flush=True)
        fits.writeto(empty_calibration/'Other_Bias.fits', np.ones((16,16)), fits.Header({'IMAGETYP':'BIAS'}))
        result = worker({'action':'stack', 'source':str(source), 'groups':'100',
                         'automatic_calibration':True,
                         'options':{'output_dir':str(folder/'unrelated'), 'method':'mean',
                                    'calibration':str(empty_calibration), 'alignment':'core', 'core':{},
                                    'reference_index':0, 'processing':{'bad_pixels':False}}})
        assert result['accepted'] == 10
        assert json.loads((folder/'unrelated/data/processing.json').read_text())['calibration'] is None
        print('Automatic discovery ignores unrelated incompatible calibration: passed', flush=True)
        filtered = worker({'action':'stack', 'source':str(source), 'groups':'100',
                           'options':{'output_dir':str(folder/'optics'), 'method':'mean',
                                      'alignment':'core', 'core':{'optics_filter':True, 'aperture_radius':12},
                                      'instrument':{'diameter_m':2.2, 'obscuration':.3,
                                                    'pixel_scale_arcsec':.05, 'wavelength_nm':800},
                                      'reference_index':0, 'processing':{'bad_pixels':False}}})
        assert filtered['quality'] == 'filtered_peak_ratio'
        assert filtered['accepted'] == 10
        print('Bundled experimental PSF Fourier measurements: passed', flush=True)
        compact = worker({'action':'stack', 'source':str(source), 'groups':'1,5',
                          'options':{'output_dir':str(folder/'compact'), 'method':['drizzle',.8,.5],
                                     'alignment':'core', 'core':{}, 'reference_index':0,
                                     'processing':{'bad_pixels':False}}})
        assert compact['storage'] == 'compact'
        assert sorted(p.name for p in (folder/'compact/data').glob('stack_*.fits')) == ['stack_0_1.fits','stack_0_5.fits']
        assert not (folder/'compact/data/unaligned.fits').exists()
        assert not list((folder/'compact/data').glob('*.npy'))
        compact = worker({'action':'open', 'path':str(folder/'compact'), 'groups':'43', 'create_groups':True})
        cached = worker({'action':'open', 'path':str(folder/'drizzle'), 'groups':'43', 'create_groups':True})
        with fits.open(compact['images'][0]['path']) as a, fits.open(cached['images'][0]['path']) as b:
            for ext in (0, 'WEIGHT', 'COVERAGE', 'REJECTED'):
                np.testing.assert_array_equal(a[ext].data, b[ext].data)
        source.unlink()
        worker({'action':'open', 'path':str(folder/'compact'), 'groups':'lucky,43'})
        print('Compact bundled resampling matches cached pixels; saved groups open without source: passed', flush=True)
        result = worker({'action':'open', 'path':str(folder/'drizzle'), 'groups':'lucky,43,100'})
        assert [image['frames'] for image in result['images']] == [1,5,10]
        print('Reopening and new percentile selection without source FITS: passed', flush=True)

        # Exercise the shipped radius-8 detector and optimized multi-star path,
        # rather than checking only the separate single-star core matcher.
        yy,xx=np.indices((128,128))
        frames=[]
        for i in range(10):
            frame=np.full((128,128),100.)
            for x,y,amplitude in ((24,24,2000),(96,26,1600),(30,99,1300),(99,95,1000)):
                frame+=amplitude*np.exp(-((xx-x-i*.12)**2+(yy-y+i*.08)**2)/(2*1.5**2))
            frames.append(frame)
        rigid_source=folder/'four_stars.fits'
        fits.writeto(rigid_source,np.asarray(frames))
        for method in ('mean',['drizzle',.8,.5]):
            name=method if isinstance(method,str) else method[0]
            result=worker({'action':'stack','source':str(rigid_source),'groups':'5,100',
                'options':{'output_dir':str(folder/('rigid_'+name)),'method':method,
                           'alignment':'rigid','core':{'aperture_radius':8},'reference_index':0,
                           'processing':{'bad_pixels':False}}})
            assert result['accepted']==10
            assert [image['frames'] for image in result['images']]==[1,10]
            assert np.isfinite(fits.getdata(result['images'][-1]['path'])).any()
            metadata=json.loads((folder/('rigid_'+name)/'data/processing.json').read_text())
            assert metadata['config']['detection']['centroid_radius']==8
            print(f'Bundled multi-star {name} alignment and stacking: passed',flush=True)


        # Exercise the actual shipped Gaia solver, including Gaia/TLS imports, without making release tests depend on an external service.
        from astropy.table import Table
        from astropy.wcs import WCS
        from pastrastack.gaia import COLUMNS
        points=np.array([[15.,20.],[85.,22.],[26.,92.],[96.,103.],[65.,68.]])
        w=WCS(naxis=2)
        w.wcs.crpix=[64,64];w.wcs.crval=[202.,47.]
        w.wcs.ctype=['RA---TAN','DEC--TAN'];w.wcs.cdelt=[-.4/3600,.4/3600]
        sky=w.pixel_to_world(points[:,0],points[:,1])
        catalogue=Table()
        for key in COLUMNS.split(','):catalogue[key]=np.zeros(len(points))
        catalogue['source_id']=np.arange(len(points),dtype=np.int64)+6000000000000000000
        catalogue['ra'],catalogue['dec']=sky.ra.deg,sky.dec.deg
        catalogue['ref_epoch']=np.full(len(points),2016.)
        catalogue['ruwe']=np.ones(len(points))
        for key in catalogue.colnames:
            if key.endswith('_error'):catalogue[key]=np.full(len(points),.1)
        catalogue_path=folder/'gaia.ecsv';catalogue.write(catalogue_path,format='ascii.ecsv')
        astrometric_image=folder/'astrometric_input.fits'
        fits.writeto(astrometric_image,np.ones((128,128),dtype=np.float32))
        calibrated=folder/'calibrated.fits'
        calibration=worker({'action':'astrometry','source':str(astrometric_image),
                            'field':'202, 47','date':'2026-03-20','points':points.tolist(),
                            'catalogue_path':str(catalogue_path),'save_to':str(calibrated)})
        assert calibration['matched']==5
        assert abs(calibration['scale_arcsec']-.4)<1e-5
        assert calibrated.is_file() and fits.getheader(calibrated)['ASTNMAT']==5
        print('Bundled Gaia astrometric matching and calibrated FITS export: passed',flush=True)

        yy, xx = np.indices((210, 230))
        points = np.array([[63.35, 72.62], [69.72, 76.14]])
        reference = [156.23, 149.65]
        image = np.full(xx.shape, 80.)
        for (x, y), amplitude in zip([*points, reference], [2400, 800, 4000]):
            image += amplitude*np.exp(-((xx-x)**2/5+(yy-y)**2/8))
        binary_path = folder/'binary.fits'; fits.writeto(binary_path, image)
        binary = worker({'action': 'binary_psf', 'path': str(binary_path),
                         'components': (points+.3).tolist(), 'psf_xy': reference,
                         'options': {'radius': 16}})
        np.testing.assert_allclose(binary['positions'], points, atol=.005)
        assert abs(binary['amplitudes'][1]/binary['amplitudes'][0]-1/3) < .001
        auto_fit = worker({'action': 'binary_psf', 'path': str(binary_path),
                           'components': (points+.3).tolist(), 'psf_xy': reference,
                           'options': {'automatic': True}})
        np.testing.assert_allclose(auto_fit['positions'], points, atol=.01)
        assert auto_fit['fit_quality'] == 'Good', auto_fit
        print('Bundled manual and automatic binary PSF fitting passed', flush=True)

        # A mixed classified batch must export one combined pair of CSVs.
        fits.setval(binary_path, 'CTYPE1', value='RA---TAN')
        fits.setval(binary_path, 'CTYPE2', value='DEC--TAN')
        fits.setval(binary_path, 'CRVAL1', value=20.)
        fits.setval(binary_path, 'CRVAL2', value=30.)
        fits.setval(binary_path, 'CDELT1', value=-.05/3600)
        fits.setval(binary_path, 'CDELT2', value=.05/3600)
        yy, xx = np.indices((240, 260))
        wide_points = np.array([[60.3, 70.7], [145.6, 135.2]])
        wide = np.full(xx.shape, 80.)
        for (x, y), amplitude in zip(wide_points, [2400, 800]):
            wide += amplitude*np.exp(-((xx-x)**2+(yy-y)**2)/8)
        wide_path = folder/'wide.fits'
        fits.writeto(wide_path, wide, fits.getheader(binary_path))
        jobs = []
        for name, path, xy in [('close', binary_path, points), ('wide', wide_path, wide_points)]:
            jobs.append(dict(system_id=name, source_file=str(path), system_type=name+'_binary',
                x1=xy[0, 0], y1=xy[0, 1], x2=xy[1, 0], y2=xy[1, 1], psf_x=reference[0], psf_y=reference[1], psf_radius=16))
        saved = folder/'combined_measurements'
        batch = worker({'action': 'measurement_batch', 'jobs': jobs, 'output_dir': str(saved)})
        assert [r['status'] for r in batch['statuses']] == ['ok', 'ok'], batch
        assert batch['measurement_rows'] == 2
        assert sorted(p.name for p in saved.iterdir()) == ['binary_measurements.csv', 'reference_stars.csv']
        print('Bundled classified close/wide batch and combined CSV export: passed', flush=True)


if __name__ == '__main__':
    main()
