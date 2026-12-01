"""Atom assignments and overlap transformations for population analyses."""

import numpy as np


def basis_indices_per_atom(cgfs, nuclei):
    """Group functions by the nucleus shared by their nonzero primitives."""
    positions = np.asarray([position for position, _ in nuclei]).reshape(-1, 3)
    groups = [[] for _ in nuclei]
    for i, cgf in enumerate(cgfs):
        centers = {tuple(gto.p) for gto in cgf.gtos if gto.c != 0}
        if len(centers) != 1:
            raise ValueError(f"Basis function {i} must have a single primitive center for "
                             "atom-resolved analysis. Use an atom-centered basis.")
        center, = centers
        matches = np.flatnonzero(np.linalg.norm(positions - center, axis=1) < 1e-3)
        if matches.size != 1:
            raise ValueError(f"Basis function {i} must match exactly one nucleus for atom-resolved analysis.")
        groups[matches[0]].append(i)
    return groups


def overlap_sqrt(overlap):
    """Compute the symmetric square root of a positive semidefinite overlap."""
    values, vectors = np.linalg.eigh(overlap)
    # A zero eigenvalue can shift by order n * eps * ||S|| in eigh.
    tolerance = values.size * np.finfo(values.dtype).eps * np.max(np.abs(values), initial=0)
    if np.any(values < -tolerance):
        raise ValueError(f"Overlap matrix must be positive semidefinite (lowest eigenvalue {values[0]:.3g}).")
    return (vectors * np.sqrt(np.maximum(values, 0))) @ vectors.T
