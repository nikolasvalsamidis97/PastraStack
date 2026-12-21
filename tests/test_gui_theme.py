"""Theme switches must preserve scientific rendering and semantic overlay colours."""
from weakref import WeakKeyDictionary
import numpy as np
import pytest
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap, to_rgba, to_rgb
from pastrastack.gui_theme import ObservationTheme, LIGHT, DARK


def theme():
    value=ObservationTheme.__new__(ObservationTheme)
    value.artists=WeakKeyDictionary()
    from types import SimpleNamespace
    value.root = SimpleNamespace(ui_font_scale=1.)
    value.font_sizes = WeakKeyDictionary()
    value.tick_font_sizes = WeakKeyDictionary()
    from pastrastack.gui_theme import PALETTES
    value.palettes = PALETTES
    value.text_colors=WeakKeyDictionary()
    value.mode='light';value.enabled=False
    value.cmap=LinearSegmentedColormap.from_list('pastrastack_observation',['black','red'])
    return value


def test_plot_themes_keep_pixels_norms_camera_and_colormaps():
    t=theme();fig=Figure(); ax=fig.add_subplot(121); surface=fig.add_subplot(122,projection='3d')
    data=np.arange(100,dtype=float).reshape(10,10)
    image=ax.imshow(data,cmap='magma',vmin=10,vmax=90)
    line,=ax.plot([1,5],[2,7],color='green',marker='o',mfc='none')
    ax.set_xlabel('x');ax.set_ylabel('y');ax.set_title('Image')
    y,x=np.indices((10,10));mesh=surface.plot_surface(x,y,data-50,cmap='coolwarm',vmin=-50,vmax=50)
    surface.view_init(32,54)
    for mode in ('light','dark','observation','dark','light','observation','light'):
        t.mode=mode;t.enabled=mode=='observation';t.figure(fig)
        np.testing.assert_array_equal(image.get_array(),data)
        assert image.get_clim()==(10,90) and mesh.get_clim()==(-50,50)
        assert (surface.elev,surface.azim)==(32,54)
        if mode=='observation':
            assert image.get_cmap().name=='pastrastack_observation'
        else:
            assert image.get_cmap().name=='magma' and mesh.get_cmap().name=='coolwarm'
            assert line.get_color()=='green' and line.get_markerfacecolor()=='none'
            assert to_rgba(ax.xaxis.label.get_color())==to_rgba(t.colors['fg'])
            assert to_rgba(surface.zaxis.label.get_color())==to_rgba(t.colors['fg'])


@pytest.mark.parametrize('palette',[LIGHT,DARK])
def test_normal_text_has_readable_contrast(palette):
    def luminance(color):
        c=np.array(to_rgb(color))
        c=np.where(c<=.04045,c/12.92,((c+.055)/1.055)**2.4)
        return c@[.2126,.7152,.0722]
    for text in ('fg','muted'):
        a,b=sorted([luminance(palette[text]),luminance(palette['bg'])])
        assert (b+.05)/(a+.05)>=4.5


def test_residual_surface_preserves_neighbouring_opposite_spikes():
    from matplotlib.figure import Figure
    import numpy as np
    from pastrastack.gui_plot_controls import plot_residual_surface
    z = np.zeros((62, 57))
    z[31, 27:29] = [60, -60]
    z[:2] = np.nan
    original = z.copy()
    mesh = plot_residual_surface(Figure().add_subplot(projection='3d'), z, 60)
    values = mesh.get_array()
    assert values.max() > 40 and values.min() < -40
    assert mesh.get_clim() == (-60, 60)
    np.testing.assert_array_equal(z, original)


def test_model_surface_preserves_faint_companion_and_signed_heights_on_bounded_mesh():
    from unittest.mock import patch
    from pastrastack.gui_plot_controls import plot_model_surface
    z = np.zeros((615, 803))
    z[:3] = np.nan
    z[291, 322] = 570.
    z[294, 321] = -38.
    z[341, 398] = 2.
    original = z.copy()
    ax = Figure().add_subplot(projection='3d')
    with patch.object(ax, 'plot_surface') as surface:
        plot_model_surface(ax, z, np.array([[322., 291.], [398.3, 340.9]]))
    xx, yy, heights = surface.call_args.args
    assert max(heights.shape) <= 81
    assert {570., -38., 2.}.issubset(heights.ravel())
    np.testing.assert_array_equal(heights, z[yy, xx])
    np.testing.assert_array_equal(z, original)
