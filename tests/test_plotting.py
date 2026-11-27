import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pytest

from pastrastack import pastraPlot


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close('all')


def test_shared_controls_preserve_data_masks_and_zoom_and_reset():
    data = np.arange(120., dtype=float).reshape(10, 12)-60
    data[0, 0] = np.nan
    original = data.copy()
    axes = pastraPlot(data, data*2, show=False, titles=['First', 'Second'])
    fig = axes[0].figure
    controller = fig._pastrastack_controls
    original_norm = axes[0].images[0].norm
    axes[0].set_xlim(2, 5)
    axes[0].set_ylim(3, 8)
    colorbar = fig.colorbar(axes[0].images[0], ax=list(axes))
    for scale in range(4):
        controller.scale.set_active(scale)
        controller.levels.set_val((-30, 30))
        controller.brightness.set_val(.2)
        controller.contrast.set_val(2)
        fig.canvas.draw()
        norm = axes[0].images[0].norm
        assert axes[1].images[0].norm is norm
        assert colorbar.norm is norm
        assert np.isfinite(norm(np.array([-50., 0., 50.]))).all()
        np.testing.assert_allclose(axes[0].get_xlim(), (2, 5))
        np.testing.assert_allclose(axes[0].get_ylim(), (3, 8))
        np.testing.assert_equal(data, original)
        np.testing.assert_equal(axes[0].images[0].get_array().filled(np.nan), original)
    controller.restore()
    assert all(ax.images[0].norm is original_norm for ax in axes)
    assert controller.brightness.val == 0
    assert controller.contrast.val == 1


def test_list_with_different_shapes_and_multirow_layout():
    images = [np.ones((i+2, 6))*i for i in range(5)]
    axes = pastraPlot(images, ncols=3, controls=False, show=False)
    assert axes.shape == (5,)
    assert len(axes[0].figure.axes) == 5
    assert all(ax.images[0].norm is axes[0].images[0].norm for ax in axes)
    for ax, data in zip(axes, images):
        np.testing.assert_array_equal(ax.images[0].get_array(), data)


def test_single_array_list_and_existing_axes_remain_supported():
    ax = pastraPlot([[1, 2], [3, 4]], show=False)
    assert hasattr(ax, 'imshow')
    fig, target = plt.subplots()
    assert pastraPlot(np.ones((3, 3)), ax=target, show=False) is target
    assert len(fig.axes) == 1
    assert not hasattr(fig, '_pastrastack_controls')


def test_constant_and_masked_data_display():
    data = np.ma.array(np.ones((3, 4)), mask=False)
    data.mask[1, 1] = True
    ax = pastraPlot(data, show=False)
    controller = ax.figure._pastrastack_controls
    controller.levels.set_val((1, 1))
    controller.scale.set_active(1)
    ax.figure.canvas.draw()
    assert ax.images[0].get_array().mask[1, 1]


@pytest.mark.parametrize('images', [[], np.empty((0, 3, 3)), np.full((3, 3), np.nan), [1, 2]])
def test_invalid_images_fail_before_creating_figure(images):
    with pytest.raises(ValueError):
        pastraPlot(images, show=False)
    assert not plt.get_fignums()
