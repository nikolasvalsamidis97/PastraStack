"""Exercise the native folder-open binding on Tk 8 and Tk 9."""
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter, sleep
import tkinter as tk
from unittest.mock import patch

from pastrastack.gui import PastraStackApp
from pastrastack.gui_preferences import DialogHistory


def main():
    with TemporaryDirectory() as temporary:
        folder = Path(temporary).resolve()
        targets = [folder/'first', folder/'second']
        for target in targets:
            target.mkdir()
            (target/'frame.fits').touch()
        with patch('pastrastack.gui.DialogHistory', lambda: DialogHistory(folder/'prefs.json')):
            root = tk.Tk()
            app = PastraStackApp(root)
        errors = []
        root.report_callback_exception = lambda t, e, tb: errors.append(str(e))

        def wait_until(predicate):
            deadline = perf_counter()+5
            while not predicate():
                assert perf_counter() < deadline, 'Folder remained at Loading…'
                root.update()
                assert not errors, errors
                sleep(.005)

        try:
            browser = app.browser
            browser.navigate(folder)
            wait_until(lambda: all(browser.tree.exists(str(p)) for p in targets))
            times = []
            for index, target in enumerate(targets):
                # Arrow clicks need not select/focus the row they expand on
                # Tk 9. Exercise its native binding, not expand_folder directly.
                browser.tree.focus('' if index == 0 else str(targets[0]))
                start = perf_counter()
                browser.tree.tk.call('ttk::treeview::OpenItem', browser.tree._w, str(target))
                wait_until(lambda: browser.tree.exists(str(target/'frame.fits')))
                times.append((perf_counter()-start)*1000)
                assert browser.tree.item(str(target), 'open')
                assert browser.directory == folder
                assert str(target) in browser.loaded_folders
            # Reopening an already populated branch must not rescan the disk.
            browser.tree.selection_set(str(targets[1]))
            browser.activate()
            with patch('pastrastack.gui_browser.list_directory', side_effect=AssertionError('Rescanned cached branch')):
                browser.activate()
                root.update()
            assert browser.tree.item(str(targets[1]), 'open')
            assert not errors, errors
            print(f'Tk {root.tk.call("info", "patchlevel")}: native arrow expansion with empty/different focus passed; '
                  f'folder display times {times[0]:.1f}/{times[1]:.1f} ms; cached reopening passed.')
        finally:
            app.close()


if __name__ == '__main__':
    main()
