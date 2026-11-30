# -*- coding: utf-8 -*-

"""
Pipek-Mezey orbital localization.

This module implements the Pipek-Mezey procedure for constructing
localized molecular orbitals from canonical Hartree-Fock orbitals. Where
Foster-Boys makes the orbitals compact in space, Pipek-Mezey places each
orbital on as few atoms as possible, as measured by atomic (Mulliken or
Löwdin) populations. A notable consequence is that Pipek-Mezey preserves
the separation of sigma and pi orbitals, whereas Foster-Boys mixes these
into equivalent "bent" (banana) bonds.

Both restricted (RHF) and unrestricted (UHF) results are supported; for
the latter, the alpha and beta orbitals are localized independently.

Reference: J. Pipek, P. G. Mezey, J. Chem. Phys. 90, 4916 (1989).
"""

from __future__ import annotations

from typing import Dict, Any, List, Optional

import numpy as np
import numpy.typing as npt

from .spin import get_spin_channel, is_unrestricted


Vec = npt.NDArray[np.float64]
Mat = npt.NDArray[np.float64]


class PipekMezey:
    """
    Pipek-Mezey orbital localization procedure.

    The occupied orbitals are rotated among themselves such that the
    functional

        P = sum_i sum_A (Q_A^i)^2

    is maximized, wherein Q_A^i is the population of orbital i on atom A.
    The maximization proceeds by sweeps of 2x2 (Jacobi) rotations, each of
    which is solved analytically.

    This class is *stateful* and intended for one localization task.
    Users should interact only via `run()`.
    """

    def __init__(
        self,
        hf_result: Dict[str, Any],
        *,
        population: str = 'mulliken',
        frozen_core: bool = False,
        seed: Optional[int] = None,
        maxiter: int = 1000,
        tolerance: float = 1e-10,
    ) -> None:
        """
        Parameters
        ----------
        hf_result
            Result dictionary returned by the Hartree-Fock procedure.
        population
            Atomic populations entering the functional: 'mulliken'
            (default, as in the original formulation) or 'lowdin'.
        frozen_core
            Keep the core orbitals (the lowest canonical orbitals, one per
            core shell of each atom) as they are and only localize the
            valence orbitals. A core orbital and a lone pair on the same
            atom both reside fully on that atom, such that the functional
            does not distinguish between their mixtures; freezing the core
            avoids arbitrary core/lone-pair mixtures.
        seed
            Random seed for reproducibility.
        maxiter
            Maximum number of sweeps over all orbital pairs.
        tolerance
            Convergence threshold on the change of the functional per sweep.
        """
        if population not in ('mulliken', 'lowdin'):
            raise ValueError(
                "The 'population' argument must be either 'mulliken' or "
                "'lowdin'."
            )

        self._res = hf_result
        self._unrestricted: bool = is_unrestricted(hf_result)

        # Canonical HF quantities shared by all spin channels (read-only)
        self._mol = hf_result["mol"]
        self._nuclei = hf_result["nuclei"]
        self._nelec: int = hf_result["nelec"]
        self._cgfs = hf_result["cgfs"]
        self._overlap: Mat = hf_result["overlap"]

        # Algorithm parameters
        self._population = population
        self._ncore: int = self._count_core_orbitals() if frozen_core else 0
        self._maxiter: int = maxiter
        self._tolerance: float = tolerance
        self._rng = np.random.default_rng(seed)

        # Basis functions belonging to each atom
        self._atoms: List[List[int]] = self._basis_indices_per_atom()

        # Löwdin populations use the symmetric orthogonalization S^(1/2)
        if population == 'lowdin':
            s, U = np.linalg.eigh(self._overlap)
            self._sqrt_overlap: Mat = U @ np.diag(np.sqrt(s)) @ U.T

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def run(self, nr_runners: int = 1) -> Dict[str, Any]:
        """
        Run the Pipek-Mezey localization.

        Multiple random initializations can be used to reduce the
        probability of converging to a local maximum.

        Parameters
        ----------
        nr_runners
            Number of independent random initializations.

        Returns
        -------
        dict
            Localization result. For RHF input, the keys 'orbc', 'orbe',
            'fock', 'nriter', 'pmstart' and 'pmfinal' are provided. For UHF
            input, these keys carry an '_alpha' or '_beta' suffix, mirroring
            the output of the UHF procedure.
        """
        result: Dict[str, Any] = {
            "overlap": self._overlap,
            "mol": self._mol,
            "nelec": self._nelec,
            "cgfs": self._cgfs,
            "nuclei": self._nuclei,
            "density": self._res["density"],
        }

        if not self._unrestricted:
            result.update(self._localize_channel(None, nr_runners))
            return result

        for spin in ("alpha", "beta"):
            channel = self._localize_channel(spin, nr_runners)
            for key, value in channel.items():
                result[key + "_" + spin] = value

        for key in ("nalpha", "nbeta", "multiplicity"):
            result[key] = self._res[key]

        return result

    def functional(self, C: Mat, nocc: int) -> float:
        """
        Evaluate the Pipek-Mezey functional sum_i sum_A (Q_A^i)^2 over the
        first `nocc` orbitals of the coefficient matrix C.
        """
        L, R = self._population_factors(C[:, :nocc])
        return float(sum(np.sum(np.einsum('mi,mi->i', L[idx], R[idx])**2)
                         for idx in self._atoms))

    # ------------------------------------------------------------------
    # Core algorithm
    # ------------------------------------------------------------------

    def _localize_channel(self, spin: Optional[str],
                          nr_runners: int) -> Dict[str, Any]:
        """
        Localize the occupied orbitals of a single spin channel, retaining
        the best result out of `nr_runners` random initializations.
        """
        channel = get_spin_channel(self._res, spin)
        C0: Mat = channel["orbc"]
        F: Mat = channel["fock"]
        nocc: int = channel["nocc"]

        if self._ncore > nocc:
            raise ValueError("More core orbitals than occupied orbitals.")

        best_result: Optional[Dict[str, Any]] = None
        best_pm: float = -np.inf

        for _ in range(nr_runners):
            result = self._single_runner(C0, F, nocc)
            if result["pmfinal"] > best_pm:
                best_pm = result["pmfinal"]
                best_result = result

        assert best_result is not None
        best_result["density"] = channel["density"]
        return best_result

    def _single_runner(self, C0: Mat, F: Mat, nocc: int) -> Dict[str, Any]:
        """
        Execute one Pipek-Mezey optimization run.
        """
        # with fewer than two (valence) orbitals, there is nothing to rotate
        if nocc - self._ncore < 2:
            C = C0
            niter = -1
        else:
            C = self._random_orthogonal_initial_guess(C0, nocc)

            pm_old = self.functional(C, nocc)
            for niter in range(self._maxiter):
                C = self._sweep(C, nocc)
                pm_new = self.functional(C, nocc)
                if abs(pm_new - pm_old) < self._tolerance:
                    break
                pm_old = pm_new
            else:
                raise RuntimeError("Pipek-Mezey localization did not converge.")

        orbe, orbc = self._compute_orbital_energies(C, F)

        return {
            "orbe": orbe,
            "orbc": orbc,
            "fock": F,
            "nriter": niter + 1,
            "ncore": self._ncore,
            "pmstart": self.functional(C0, nocc),
            "pmfinal": self.functional(orbc, nocc),
        }

    def _sweep(self, C: Mat, nocc: int) -> Mat:
        """
        Perform one sweep of analytic 2x2 rotations over all pairs of
        occupied orbitals.

        For a rotation by an angle g of orbitals s and t, the functional
        changes as A (1 - cos 4g) + B sin 4g, with

            A = sum_A [ (Q_A^st)^2 - (Q_A^ss - Q_A^tt)^2 / 4 ]
            B = sum_A Q_A^st (Q_A^ss - Q_A^tt)

        which is maximal for cos 4g = -A / sqrt(A^2 + B^2) and
        sin 4g = B / sqrt(A^2 + B^2).
        """
        C = C.copy()
        L, R = self._population_factors(C[:, :nocc])

        for s in range(self._ncore, nocc):
            for t in range(s + 1, nocc):
                A = 0.0
                B = 0.0
                for idx in self._atoms:
                    Ls, Lt = L[idx, s], L[idx, t]
                    Rs, Rt = R[idx, s], R[idx, t]
                    qst = 0.5 * (Ls @ Rt + Lt @ Rs)
                    dq = Ls @ Rs - Lt @ Rt
                    A += qst**2 - 0.25 * dq**2
                    B += qst * dq

                norm = np.hypot(A, B)
                if norm < 1e-14:
                    continue

                gamma = 0.25 * np.arctan2(B, -A)
                if abs(gamma) < 1e-12:
                    continue

                # the population factors are linear in the orbitals and
                # are thus rotated along with them
                for M in (C, L, R):
                    ms = M[:, s].copy()
                    mt = M[:, t].copy()
                    M[:, s] = np.cos(gamma) * ms + np.sin(gamma) * mt
                    M[:, t] = -np.sin(gamma) * ms + np.cos(gamma) * mt

        return C

    def _population_factors(self, C: Mat) -> tuple[Mat, Mat]:
        """
        Factors L and R such that the population of orbital i on atom A is
        sum_{mu in A} L_mu,i R_mu,i: L = C and R = SC for Mulliken
        populations, L = R = S^(1/2) C for Löwdin populations.
        """
        if self._population == 'mulliken':
            return C.copy(), self._overlap @ C

        X = self._sqrt_overlap @ C
        return X, X.copy()

    def _random_orthogonal_initial_guess(self, C: Mat, nocc: int,
                                         nops: int = 100) -> Mat:
        """
        Generate a randomized orthogonal transformation of occupied orbitals.
        """
        C = C.copy()
        for _ in range(nops):
            i, j = self._ncore + self._rng.choice(nocc - self._ncore, size=2,
                                                  replace=False)
            angle = self._rng.uniform(0.0, 2.0 * np.pi)
            ci = C[:, i].copy()
            cj = C[:, j].copy()
            C[:, i] = np.cos(angle) * ci + np.sin(angle) * cj
            C[:, j] = -np.sin(angle) * ci + np.cos(angle) * cj
        return C

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _basis_indices_per_atom(self) -> List[List[int]]:
        """
        Assign the basis functions to the atoms on which they are centered.
        """
        return [[i for i, cgf in enumerate(self._cgfs)
                 if np.linalg.norm(cgf.p - nuc[0]) < 1e-3]
                for nuc in self._nuclei]

    def _count_core_orbitals(self) -> int:
        """
        Number of core orbitals (closed shells below the valence shell) of
        the molecule, summed over the atoms.
        """
        # (highest atomic number, number of core orbitals) per row
        rows = ((2, 0), (10, 1), (18, 5), (30, 9), (36, 14), (48, 18),
                (54, 23))
        ncore = 0
        for _, charge in self._nuclei:
            for zmax, n in rows:
                if charge <= zmax:
                    ncore += n
                    break
            else:
                raise NotImplementedError(
                    "Frozen core is only available up to xenon."
                )
        return ncore

    def _compute_orbital_energies(self, C: Mat, F: Mat) -> tuple[Vec, Mat]:
        """
        Compute MO energies in the localized basis.
        """
        energies = np.array([C[:, i] @ F @ C[:, i] for i in range(C.shape[1])])
        idx = np.argsort(energies)
        return energies[idx], C[:, idx]
