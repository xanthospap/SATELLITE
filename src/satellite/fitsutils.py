#! /usr/bin/python

from astropy.io import fits
import numpy as np
from scipy.ndimage import rotate, affine_transform
import sys

"""
Transform a (row, column) index to a (x, y) index, given the shape of a matrix.
Index (0,0) is at the top left.
"""


def rc2car(r, c):
    return c, r


def car2rc(x, y):
    return y, x


def loadFitsImageData(fn: str):
    """
    Dead-simple loading of FITS image data to a numpy 2D array

    No information is extracted; Also, we suppose we are only interested in
    the first HDU (in case more than one exist).
    """
    with fits.open(fn) as hdul:
        return hdul[0].data


def getVerticalSlit(mat, row: int, col: int, width: int, height: int, logger):
    """WARNING
    Keep this function consistent with
    def _slit_box_in_rotated_rc(row, col, width, height)
    defined below
    """
    n, m = mat.shape
    if row < 0 or row >= n or col < 0 or col >= m:
        raise RuntimeError(
            "[ERROR] Base coordinates of slit requested are out of image (dim:{:}x{:} requested:({:},{:}))!\n".format(
                n, m, row, col
            )
        )
    if width <= 0 or height <= 0:
        raise ValueError("Slit width and height must be positive")
    if width % 2 == 0:
        if logger:
            logger.warning(
                "Slit width requested ({:} pixels) is even; truncating to nearest odd number (i.e. {:})".format(
                    width, width + 1
                )
            )
        width = width + 1
    w = width // 2
    if col - w < 0 or col + w >= m:
        if logger:
            logger.error(
                "Invalid slit width! Requested width {:} centered at {:} but matrix width is {:}".format(
                    width, col, m
                )
            )
        raise RuntimeError(
            "[ERROR] Invalid slit width! The slit requested would fall outside the image\n"
        )
    h = height // 2
    if row - h < 0 or row + h >= n:
        if logger:
            logger.error(
                "Invalid slit height! Requested height {:} centered at {:} but matrix height is {:}".format(
                    height, row, n
                )
            )
        raise RuntimeError(
            "[ERROR] Invalid slit height! The slit requested would fall outside the image\n"
        )
    l, r = (col - w, col + w + 1)
    t, b = (row - h, row + h + 1)
    return mat[t:b, l:r].flatten() if (width <= 1 or height <= 1) else mat[t:b, l:r]


def getVerticalSlitPolygon(mat, row: int, col: int, width: int, height: int, logger):
    n, m = mat.shape
    if row >= n or col >= m:
        raise RuntimeError(
            "[ERROR] Base coordinates of slit requested are out of image (dim:{:}x{:} requested:({:},{:}))!\n".format(
                n, m, row, col
            )
        )
    if width % 2 == 0:
        if logger:
            logger.warning(
                "Slit width requested ({:} pixels) is even; truncating to nearest odd number (i.e. {:})".format(
                    width, width + 1
                )
            )
        width = width + 1
    w = width // 2
    if (w != 1) and (col - w < 0 or col + w >= m):
        if logger:
            logger.error(
                "Invalid slit width! Requested width {:} centered at {:} but matrix width is {:}".format(
                    width, col, m
                )
            )
        raise RuntimeError(
            "[ERROR] Invalid slit width! The slit requested would fall outside the image\n"
        )
    h = height // 2
    if (h != 1) and (row - h < 0 or col + h >= n):
        if logger:
            logger.error(
                "Invalid slit height! Requested height {:} centered at {:} but matrix height is {:}".format(
                    height, row, n
                )
            )
        raise RuntimeError(
            "[ERROR] Invalid slit height! The slit requested would fall outside the image\n"
        )
    l, r = (col - w, col + w + 1)
    t, b = (row - h, row + h + 1)
    # return mat[t:b, l:r].flatten() if (width <= 1 or height <= 1) else mat[t:b, l:r]
    return (row, col), (t, l), (t, r - 1), (b - 1, l), (b - 1, r - 1)


def setCenterPixel(mat, row: int, col: int, rectangular=False, missing_vals=0):
    """
    Given a matrix of dimensions nxm and index of one pixel, i.e. (row, col),
    the function will return a new matrix, of size kxl, such that the pixel
    (row, col) is placed exactly at the center of the new matrix.

    The new (returned) matrix, will most probably be of larger dimensions than
    the input matrix.

    Parameters:
        mat: Original 2d-array (matrix) of dimensions (n,m)
        row: Row of central pixel, in range [0,n)
        col: Column of central pixel [0,m)
        rectangular: If set to true, the resulting matrix will be rectangular
        missing_vals: Set value for elements of the resulting matrix to be added

    Returns:
        A 2D-array (matrix) of dimensions (k,l), where k>=n and l>=m, with the
        centered around the pixel (row, col) of the original matrix.
    """
    n, m = mat.shape
    k, l = 2 * max(row, n - row - 1) + 1, 2 * max(col, m - col - 1) + 1
    if rectangular:
        k = l = max(k, l)
    zer = np.full((k, l), missing_vals)
    tl = (k // 2 - row, l // 2 - col)
    zer[tl[0] : tl[0] + n, tl[1] : tl[1] + m] = mat
    return zer


#  rotate around (0,0) in counterclockwise fashion by angle angle_deg
def rotate2d_00(array, angle_deg):
    return rotate(
        array, angle=angle_deg, reshape=True
    )  # reshape=True preserves full content


def _rotation_matrix(angle_deg):
    a = np.deg2rad(angle_deg)
    ca, sa = np.cos(a), np.sin(a)
    # Row/col convention: vectors are [row, col]
    return np.array([[ca, -sa], [sa, ca]], dtype=float)


def rotate2d(array, angle_deg, centerx=0, centery=0):
    """Rotate/resample a FITS image around (row, column), retaining its shape.

    ``scipy.ndimage.affine_transform`` maps each OUTPUT pixel to an INPUT
    coordinate. Its matrix R(angle_deg) is therefore also the transformation
    used to map slit corners and sampling locations back to the original FITS.
    """
    R = _rotation_matrix(angle_deg)
    center = np.asarray([centerx, centery], dtype=float)
    offset = center - R @ center
    return affine_transform(
        array, R, offset=offset, order=1, mode="constant", cval=0.0,
    )


def _slit_box_in_rotated_rc(row, col, width, height):
    """Outer pixel-edge corners of getVerticalSlit's actual crop.

    Corners are in (row, col), order TL/TR/BR/BL. Both even requested
    dimensions effectively become odd: width is increased explicitly, and
    height uses 2*(height//2)+1 rows. Pixel cells extend +/-0.5 from centers.
    """
    if width <= 0 or height <= 0:
        raise ValueError("Slit width and height must be positive")
    w = (width + (width % 2 == 0)) // 2
    h = height // 2
    top, bottom = row - h - 0.5, row + h + 0.5
    left, right = col - w - 0.5, col + w + 0.5
    return np.array(
        [[top, left], [top, right], [bottom, right], [bottom, left]],
        dtype=float,
    )


def corners_in_original_from_rotated(corners_rc_rot, center_rc, angle_used_deg):
    """Map rotated output coordinates to the original FITS input coordinates.

    This is the OUTPUT-to-INPUT transform passed to affine_transform in
    rotate2d. It uses R(angle_used_deg), NOT its inverse.
    """
    C = np.asarray(center_rc, dtype=float)
    R = _rotation_matrix(angle_used_deg)
    return (np.asarray(corners_rc_rot, dtype=float) - C) @ R.T + C


def slit_rotation_angle(slit):
    """Angle actually passed to rotate2d by slit analysis (not sky WCS PA)."""
    return -float(slit["PA"])


def slit_corners(slit):
    """Return rotated and original pixel-edge corners for an analysis slit."""
    center_rc = np.array([slit["y"] - 1, slit["x"] - 1], dtype=float)
    corners_rot = _slit_box_in_rotated_rc(
        center_rc[0], center_rc[1], slit["w"], slit["h"]
    )
    corners_orig = corners_in_original_from_rotated(
        corners_rot, center_rc, slit_rotation_angle(slit)
    )
    return corners_rot, corners_orig


def slit_sample_centers_original(slit):
    """Sample positions in original pixels for every extracted slit pixel.

    The analysis obtains the corresponding values by bilinear interpolation
    (with constant zero outside the original image bounds).
    """
    row0, col0 = slit["y"] - 1, slit["x"] - 1
    width, height = int(slit["w"]), int(slit["h"])
    if width <= 0 or height <= 0:
        raise ValueError("Slit width and height must be positive")
    w = (width + (width % 2 == 0)) // 2
    h = height // 2
    rows, cols = np.meshgrid(
        np.arange(row0 - h, row0 + h + 1),
        np.arange(col0 - w, col0 + w + 1),
        indexing="ij",
    )
    coords = np.stack((rows, cols), axis=-1).astype(float)
    C = np.array([row0, col0], dtype=float)
    mapped = (coords - C) @ _rotation_matrix(slit_rotation_angle(slit)).T + C
    return mapped[..., 0], mapped[..., 1]


def testGetVerticalSlit(fits_fn, slit):
    def getFitsSlit(fits_fn, slit):
        mat = rotate2d(
            loadFitsImageData(fits_fn), slit["PA"], slit["y"] - 1, slit["x"] - 1
        )
        c, tl, tr, bl, br = getVerticalSlitPolygon(
            mat, slit["y"] - 1, slit["x"] - 1, slit["w"], slit["h"], None
        )
        return c, tl, tr, bl, br, mat

    c, tl, tr, bl, br, mat = getFitsSlit(fits_fn, slit)
    mark_value = np.max(mat) * 1.2
    for p in [c, tl, tr, bl, br]:
        mat[p[0], p[1]] = mark_value

    # Create a Primary HDU (Header/Data Unit)
    hdu = fits.PrimaryHDU(mat)

    # Create an HDU list and write to a new FITS file
    hdu.writeto("test_rotated.fits", overwrite=True)

    # rotate back
    mat = rotate2d(mat, -slit["PA"], slit["y"] - 1, slit["x"] - 1)
    hdu = fits.PrimaryHDU(mat)
    hdu.writeto("test_rotated_and_reset.fits", overwrite=True)
