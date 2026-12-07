import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord

from pastrastack.astrometry import _wcs
from pastrastack.gui_orientation import north_up_transform


@pytest.mark.parametrize('parity', [-1, 1])
@pytest.mark.parametrize('angle', [0, 28, 90, 177, 270])
def test_north_up_keeps_all_pixels_and_roundtrips_with_either_parity(parity, angle):
    centre = np.array([159.5, 119.5])
    theta = np.deg2rad(angle)
    wcs = _wcs(np.array([.4*np.cos(theta), .4*np.sin(theta), 0., 0.]),
               centre, parity, SkyCoord(359.99*u.deg, -25*u.deg))
    transform, bounds = north_up_transform(wcs, (240, 320))
    sky = wcs.pixel_to_world(*centre)
    view_centre = transform.transform(centre)
    north = transform.transform(wcs.world_to_pixel(sky.directional_offset_by(0*u.deg, 1*u.arcsec))) - view_centre
    east = transform.transform(wcs.world_to_pixel(sky.directional_offset_by(90*u.deg, 1*u.arcsec))) - view_centre
    assert abs(north[0]) < 1e-8 and north[1] > 0
    assert abs(east[1]) < 1e-6 and east[0] < 0
    corners = np.array([[-.5, -.5], [319.5, -.5], [319.5, 239.5], [-.5, 239.5]])
    viewed = transform.transform(corners)
    np.testing.assert_allclose(viewed.min(axis=0), [bounds[0], bounds[2]], atol=1e-12)
    np.testing.assert_allclose(viewed.max(axis=0), [bounds[1], bounds[3]], atol=1e-12)
    np.testing.assert_allclose(transform.inverted().transform(viewed), corners, atol=1e-12)
    # No scaling, shear, or loss of distances in the display transform.
    matrix = transform.get_matrix()[:2, :2]
    np.testing.assert_allclose(matrix @ matrix.T, np.eye(2), atol=1e-12)
