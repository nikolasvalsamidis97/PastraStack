"""Frozen rigid matcher from 7188a12 for optimization equivalence tests only."""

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
                for _ in range(3):
                    matrix = rigid_fit(moving.xy[si], reference.xy[ri])
                    si, ri = _matches(moving.xy, tree, matrix, tolerance)
                    if len(si) < min_matches:
                        break
                if len(si) < min_matches:
                    continue
                matrix = rigid_fit(moving.xy[si], reference.xy[ri])
                residuals = np.linalg.norm(transform_points(moving.xy[si], matrix) - reference.xy[ri], axis=1)
                rms = float(np.sqrt(np.mean(residuals**2)))
                if rms > max_rms or abs(rotation_degrees(matrix)) > max_rotation:
                    continue
                # Relative brightness helps resolve pair permutations, but it
                # does not turn a two-star match into an independently checked fit.
                ratios = np.log(moving.flux[si] / reference.flux[ri])
                flux_scatter = float(np.std(ratios))
                score = (len(si), -(rms + 0.2 * flux_scatter))
                if best is None or score > best[0]:
                    best = (score, matrix, si, ri, rms)
    if best is None:
        raise ValueError("No consistent rotation/translation fit within matching tolerances")
    _, matrix, si, ri, rms = best
    return matrix, si, ri, rms


