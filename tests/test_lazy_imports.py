"""Keep the launch path lightweight without breaking the public Python API."""
import subprocess
import sys


def test_desktop_and_protocol_do_not_import_scientific_engines():
    subprocess.run([sys.executable, '-c', '''
import sys
import pastrastack.desktop
from pastrastack.gui_worker import parse_groups
assert parse_groups('5,30,100') == ['5','30','100']
assert not {'numpy','scipy','astropy','matplotlib'} & sys.modules.keys()
'''], check=True, timeout=15)


def test_all_public_exports_still_resolve_to_original_objects():
    import pastrastack
    from importlib import import_module
    for name in pastrastack.__all__:
        assert name in dir(pastrastack)
        assert getattr(pastrastack, name) is getattr(
            import_module('pastrastack.'+pastrastack._EXPORTS[name]), name)
    try:
        pastrastack.nonexistent
    except AttributeError:
        pass
    else:
        raise AssertionError('Unknown names must raise AttributeError')
