"""Exercise real Tk controls and theme transitions with isolated preferences."""
from pathlib import Path
import tempfile
import tkinter as tk
from tkinter import ttk
from unittest.mock import patch

import numpy as np
from matplotlib.colors import to_rgba
from pastrastack.gui import PastraStackApp, entry
from pastrastack.gui_preferences import DialogHistory
from pastrastack.gui_theme import LIGHT, DARK, RED


def main():
    with tempfile.TemporaryDirectory(prefix='pastrastack_themes_') as folder:
        preference=Path(folder)/'gui.json'
        with patch('pastrastack.gui.DialogHistory',lambda:DialogHistory(preference)):
            root=tk.Tk(); app=PastraStackApp(root)
        failures=[]
        root.report_callback_exception=lambda t,v,tb:failures.append(str(v))
        try:
            root.update()
            assert app.theme.mode=='dark'
            assert not app.dark_switch.winfo_manager()
            assert len(app.shell.buttons)==3
            assert app.shell.buttons[1][0].instate(['disabled'])
            app.workspaces.tab(app.astrometry_workspace,state='normal')
            app.shell.refresh_navigation()
            app.shell.buttons[1][0].invoke();root.update()
            assert app.workspaces.select()==str(app.astrometry_workspace)
            assert app.shell.title.cget('text')=='Astrometric calibration'
            app.shell.buttons[0][0].invoke();root.update()
            assert app.workspaces.select()==str(app.align_workspace)
            assert app.shell.title.cget('text')=='Align and stack'
            app.dark_switch.invoke();root.update()  # Archived light palette remains reversible.
            raw=np.arange(3600,dtype=float).reshape(60,60)
            app.figure.clear(); ax=app.figure.add_subplot()
            artist=ax.imshow(raw,origin='lower',cmap='gray')
            ax.set_title('Test image'); ax.set_xlabel('x'); ax.set_ylabel('y')
            line,=ax.plot([12,32],[17,28],color='green',marker='o',mfc='none')
            app.arrays=[np.ma.masked_invalid(raw)]; app.artists=[artist]
            app.reset_display(); root.update()
            original=raw.copy(); limits=(ax.get_xlim(),ax.get_ylim())
            sizes=(app.browser.choose_folder_button.winfo_reqwidth(),app.browser.choose_folder_button.winfo_reqheight())
            for _ in range(3):
                app.dark_switch.invoke(); root.update()
                assert app.theme.mode=='dark' and not app.theme.enabled
                # Active-state changes must retain panel-coloured corner backing.
                for workspace in (app.astrometry, app.binary):
                    for action in ('Pan', 'Zoom'):
                        button = workspace.navigation_buttons[action]
                        button.invoke()
                        assert button.cget('style') == 'Panel.Active.TButton'
                        assert app.theme.style.lookup(button.cget('style'),'background') == DARK['surface']
                        button.invoke()
                        assert button.cget('style') == 'Panel.TButton'
                assert app.browser.result_name_entry.cget('background')==DARK['field']
                assert app.browser.result_name_entry.cget('insertbackground')==DARK['fg']
                assert artist.get_cmap().name=='gray'
                assert to_rgba(ax.xaxis.label.get_color())==to_rgba(DARK['fg'])
                app.theme_switch.invoke(); root.update()
                assert app.theme.enabled and app.dark_switch.instate(['disabled'])
                assert artist.get_cmap().name=='pastrastack_observation'
                app.theme_switch.invoke(); root.update()
                assert app.theme.mode=='dark' and not app.dark_switch.instate(['disabled'])
                assert artist.get_cmap().name=='gray' and line.get_color()=='green'
                assert line.get_markerfacecolor()=='none'
                app.dark_switch.invoke(); root.update()
                assert app.theme.mode=='light'
                assert app.browser.result_name_entry.cget('background')==LIGHT['field']
                assert (app.browser.choose_folder_button.winfo_reqwidth(),app.browser.choose_folder_button.winfo_reqheight())==sizes
                np.testing.assert_array_equal(raw,original)
                assert (ax.get_xlim(),ax.get_ylim())==limits
            # Display actions must remain inside the narrower viewer.
            right=app.display_controls.winfo_rootx()+app.display_controls.winfo_width()
            for widget in app.display_controls.winfo_children():
                assert widget.winfo_rootx()+widget.winfo_width()<=right, 'Display control clipped'
            # Sliders must expose a movable hit-testable thumb, not just draw one.
            def descendants(widget):
                for child in widget.winfo_children():
                    yield child
                    yield from descendants(child)
            edge=app.settings_scroller.winfo_rootx()+app.settings_scroller.winfo_width()
            for box in descendants(app.new_settings_panel):
                if isinstance(box,ttk.Combobox):
                    assert box.winfo_rootx()+box.winfo_width()<=edge, 'Settings dropdown clipped'
            slider=next(w for w in descendants(app.display_controls) if isinstance(w,ttk.Scale))
            def thumb():
                y=slider.winfo_height()//2
                return [x for x in range(slider.winfo_width()) if 'slider' in slider.identify(x,y)]
            app.brightness.set(-1); root.update(); left=thumb()
            app.brightness.set(1); root.update(); right=thumb()
            assert left and right and min(right)>max(left),(left,right)
            start=int(np.mean(right)); target=slider.winfo_width()//2; y=slider.winfo_height()//2
            slider.event_generate('<ButtonPress-1>',x=start,y=y)
            slider.event_generate('<B1-Motion>',x=target,y=y)
            slider.event_generate('<ButtonRelease-1>',x=target,y=y)
            root.update()
            assert abs(app.brightness.get())<.2,app.brightness.get()
            app.reset_display()
            # Newly created dialogs/fields and tooltip/popdown windows follow dark mode.
            app.dark_switch.invoke(); root.update()
            dialog=tk.Toplevel(root); field=entry(dialog); field.pack()
            box=ttk.Combobox(dialog,values=['one','two']);box.pack()
            app.theme.apply_widgets(dialog)
            assert field.cget('background')==DARK['field']
            popup=box.tk.call('ttk::combobox::PopdownWindow',str(box))
            assert box.tk.call(str(popup)+'.f.l','cget','-background')==DARK['field']
            dialog.destroy()
            tip=app.theme_switch.help_tip;tip.show()
            assert tip.window.winfo_children()[0].cget('background')==DARK['field']
            tip.hide()
            assert DialogHistory(preference).locations['appearance']=='dark'
            # Keep red and dark independent across restarts.
            app.theme_switch.invoke();root.update()
            saved=DialogHistory(preference).locations
            assert saved['appearance']=='observation' and saved['base_appearance']=='dark'
            app.theme_switch.invoke();root.update()
            assert app.theme.mode=='dark'
            assert not app.log.winfo_ismapped()
            app.log_button.invoke();root.update();assert app.log.winfo_ismapped()
            app.log_button.invoke();root.update();assert not app.log.winfo_ismapped()
            assert not failures,failures
        finally:
            app.close()
    print('Light/dark/red transitions, actual slider dragging, cursor, tooltips, dropdowns, persistence and unchanged pixels: passed')


if __name__=='__main__':main()
