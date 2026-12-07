"""Display-only sky orientation; science pixels stay in their original grid."""

import numpy as np


def north_up_transform(wcs, shape):
    """Return a rigid pixel-to-view transform and bounds (north up, east left).

    Orientation is local to the image centre. Reflection is included when the
    detector has opposite parity. This is not a reprojection of a distorted WCS.
    """
    from astropy import units as u
    from matplotlib.transforms import Affine2D

    height, width = shape
    centre = np.array([(width-1)/2, (height-1)/2])
    sky = wcs.pixel_to_world(*centre)
    north = np.array(wcs.world_to_pixel(sky.directional_offset_by(0*u.deg, 1*u.arcsec))) - centre
    east = np.array(wcs.world_to_pixel(sky.directional_offset_by(90*u.deg, 1*u.arcsec))) - centre
    if not np.isfinite([north, east]).all() or min(np.linalg.norm(north), np.linalg.norm(east)) == 0:
        raise ValueError('The celestial WCS does not define a finite north direction.')
    north /= np.linalg.norm(north)
    right = np.array([north[1], -north[0]])
    if np.dot(right, east) > 0:
        right *= -1
    matrix = np.eye(3)
    matrix[:2, :2] = [right, north]
    corners = np.array([[-.5, -.5], [width-.5, -.5],
                        [width-.5, height-.5], [-.5, height-.5]])
    rotated = corners @ matrix[:2, :2].T
    lower, upper = rotated.min(axis=0), rotated.max(axis=0)
    matrix[:2, 2] = -.5-lower
    return Affine2D(matrix), (-.5, upper[0]-lower[0]-.5, -.5, upper[1]-lower[1]-.5)
