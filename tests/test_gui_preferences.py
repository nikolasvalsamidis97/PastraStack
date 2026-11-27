import numpy as np
from astropy.io import fits

from pastrastack.gui_preferences import DialogHistory
from pastrastack.gui_preview import calibration_context


def test_dialog_history_survives_restart_and_save_starts_beside_data(tmp_path):
    data = tmp_path/'Test_files'/'Zorro'
    data.mkdir(parents=True)
    settings = tmp_path/'preferences.json'
    history = DialogHistory(settings)
    history.source(data)
    assert history.start('output') == str(data.parent)
    assert history.start('input') == str(data.parent)
    saved = tmp_path/'my_results'
    saved.mkdir()
    history.remember('result', saved)
    reopened = DialogHistory(settings)
    assert reopened.start('result') == str(saved)
    assert reopened.start('output') == str(data.parent)
    reopened.source(data/'cube.fits')
    assert reopened.start('input') == str(data)
    assert reopened.start('output') == str(data.parent)
    assert reopened.start('result') == str(saved)


def test_history_recovers_from_missing_folder_and_invalid_preferences(tmp_path):
    path = tmp_path/'prefs.json'
    path.write_text('not JSON')
    history = DialogHistory(path)
    history.remember('result', tmp_path/'removed'/'child')
    assert DialogHistory(path).start('result') == str(tmp_path)


def test_calibration_discovery_from_science_file_stays_in_its_night(tmp_path):
    for night in ('night1','night2'):
        (tmp_path/night/'science'/'target').mkdir(parents=True)
        (tmp_path/night/'calibration').mkdir()
    fits.writeto(tmp_path/'night2'/'calibration'/'bias.fits', np.ones((16,16)), fits.Header({'IMAGETYP':'bias'}))
    science = tmp_path/'night1'/'science'/'target'/'cube.fits'
    fits.writeto(science, np.ones((2,16,16)))
    assert calibration_context(str(science))['folder'] is None
    fits.writeto(tmp_path/'night1'/'calibration'/'bias.fits', np.ones((16,16)), fits.Header({'IMAGETYP':'bias'}))
    info = calibration_context(str(science))
    assert info['folder'] == str(tmp_path/'night1')
    assert info['count'] == 1
    assert calibration_context(str(science.parent)) == info


def test_preview_reports_no_compatible_calibration_in_mixed_collection(tmp_path):
    science = tmp_path/'target.fits'
    fits.writeto(science, np.ones((2,64,64)))
    (tmp_path/'unrelated_night').mkdir()
    fits.writeto(tmp_path/'unrelated_night'/'MASTERBIAS.fits', np.ones((16,16)))
    info = calibration_context(str(science), science_header=fits.Header(),
                               science_shape=(64,64), science_source=str(science))
    assert info['count'] == 1 and info['compatible_count'] == 0
    assert 'continue without calibration' in info['message']
