"""Rigid star-pattern registration and explicit translation-only registration."""

from itertools import combinations

import numpy as np
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree


def rigid_fit(source, target):
    """Least-squares proper rotation: target = source @ R.T + t (no scale)."""
    a, b = source.mean(axis=0), target.mean(axis=0)
    u, _, vt = np.linalg.svd((source - a).T @ (target - b))
    correction = np.eye(2)
    correction[-1, -1] = np.linalg.det(vt.T @ u.T)
    rotation = vt.T @ correction @ u.T
    matrix = np.eye(3)
    matrix[:2, :2] = rotation
    matrix[:2, 2] = b - rotation @ a
    return matrix


def transform_points(xy, matrix):
    return xy @ matrix[:2, :2].T + matrix[:2, 2]


def rotation_degrees(matrix):
    return float(np.degrees(np.arctan2(matrix[1, 0], matrix[0, 0])))


def _matches(moving, reference_tree, matrix, tolerance):
    distances, target_indices = reference_tree.query(transform_points(moving, matrix))
    source_indices, targets, used = [], [], set()
    for i in np.argsort(distances):
        j = int(target_indices[i])
        if distances[i] <= tolerance and j not in used:
            source_indices.append(i)
            targets.append(j)
            used.add(j)
    return np.asarray(source_indices, dtype=int), np.asarray(targets, dtype=int)


def match_rigid(moving, reference, *, min_matches, tolerance, max_rms, max_rotation):
    """Generate pair hypotheses, score one-to-one consensus, refit inliers.

    Exhaustive pair hypotheses are deterministic for these small catalogs.
    Additional matched stars reject spurious pairs in the same way as RANSAC
    consensus, without a random sampling dependency.
    """
    if min(len(moving), len(reference)) < min_matches:
        raise ValueError(f"Need at least {min_matches} detected stars in both frames")
    tree = cKDTree(reference.xy)
    ref_pairs = np.array(list(combinations(range(len(reference)), 2)))
    ref_lengths = np.linalg.norm(reference.xy[ref_pairs[:, 1]] - reference.xy[ref_pairs[:, 0]], axis=1)
    best = None
    refinements = {}
    for i, j in combinations(range(len(moving)), 2):
        length = np.linalg.norm(moving.xy[j] - moving.xy[i])
        for pair in ref_pairs[np.abs(ref_lengths - length) <= 2 * tolerance]:
            for a, b in (pair, pair[::-1]):
                matrix = rigid_fit(moving.xy[[i, j]], reference.xy[[a, b]])
                if abs(rotation_degrees(matrix)) > max_rotation:
                    continue
                si, ri = _matches(moving.xy, tree, matrix, tolerance)
                if len(si) < min_matches:
                    continue
                matrix = rigid_fit(moving.xy[si], reference.xy[ri])
                si, ri = _matches(moving.xy, tree, matrix, tolerance)
                if len(si) < min_matches:
                    continue
                # The remaining fits depend only on these ordered pairs.
                # Preserving order also preserves floating-point summation.
                # Cache failures too; the cache belongs to this frame pair only.
                key = (tuple(si), tuple(ri))
                if key not in refinements:
                    for _ in range(2):
                        matrix = rigid_fit(moving.xy[si], reference.xy[ri])
                        si, ri = _matches(moving.xy, tree, matrix, tolerance)
                        if len(si) < min_matches:
                            break
                    value = None
                    if len(si) >= min_matches:
                        matrix = rigid_fit(moving.xy[si], reference.xy[ri])
                        residuals = np.linalg.norm(transform_points(moving.xy[si], matrix) - reference.xy[ri], axis=1)
                        rms = float(np.sqrt(np.mean(residuals**2)))
                        if rms <= max_rms and abs(rotation_degrees(matrix)) <= max_rotation:
                            # Brightness helps resolve pair permutations without
                            # making a two-star fit independently checked.
                            ratios = np.log(moving.flux[si] / reference.flux[ri])
                            flux_scatter = float(np.std(ratios))
                            score = (len(si), -(rms + 0.2 * flux_scatter))
                            value = (score, matrix, si, ri, rms)
                    refinements[key] = value
                value = refinements[key]
                if value is not None and (best is None or value[0] > best[0]):
                    best = value
    if best is None:
        raise ValueError("No consistent rotation/translation fit within matching tolerances")
    _, matrix, si, ri, rms = best
    return matrix, si, ri, rms


def match_translation(moving, reference, moving_background, reference_background, min_correlation):
    """Full linear correlation, followed by a local parabolic peak refinement.

    Unlike circular FFT correlation, the full correlation has no wrapped shift
    ambiguity. This model explicitly assumes zero rotation.
    """
    a = np.where(np.isfinite(reference), reference - reference_background, 0.0)
    b = np.where(np.isfinite(moving), moving - moving_background, 0.0)
    denominator = np.linalg.norm(a) * np.linalg.norm(b)
    if not np.isfinite(denominator) or denominator <= 0:
        raise ValueError("Insufficient signal for translation correlation")
    correlation = fftconvolve(a, b[::-1, ::-1], mode="full")
    peak = np.unravel_index(np.argmax(correlation), correlation.shape)
    score = float(correlation[peak] / denominator)
    if score < min_correlation:
        raise ValueError(f"Weak translation correlation ({score:.3f})")
    shift_yx = np.array(peak, dtype=float) - (np.array(moving.shape) - 1)
    for axis in range(2):
        k = peak[axis]
        if 0 < k < correlation.shape[axis] - 1:
            left, right = list(peak), list(peak)
            left[axis] -= 1
            right[axis] += 1
            l, c, r = correlation[tuple(left)], correlation[peak], correlation[tuple(right)]
            curvature = l - 2 * c + r
            if curvature < 0:
                shift_yx[axis] += np.clip(0.5 * (l-r) / curvature, -0.5, 0.5)
    matrix = np.eye(3)
    matrix[:2, 2] = shift_yx[::-1]
    return matrix, score
