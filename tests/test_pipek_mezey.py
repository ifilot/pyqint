import unittest
from pyqint import Molecule, HF, PipekMezey, FosterBoys, PopulationAnalysis
import numpy as np

class TestPipekMezey(unittest.TestCase):

    @staticmethod
    def _n2():
        d = 1.0977
        mol = Molecule()
        mol.add_atom('N', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('N', 0.0, 0.0,  d/2, unit='angstrom')
        return HF(mol, 'sto3g').rhf(tolerance=1e-12)

    @staticmethod
    def _pi_share(res, k):
        """
        Fraction of |c|^2 of orbital k on basis functions that are odd in
        x or y (i.e. pi-type for a molecule along the z-axis)
        """
        w = np.array([1.0 if (g.gtos[0].l % 2 or g.gtos[0].m % 2) else 0.0
                      for g in res['cgfs']])
        c = res['orbc'][:, k]
        return np.sum(w * c**2) / np.sum(c**2)

    @staticmethod
    def _co():
        d = 1.145414
        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('O', 0.0, 0.0,  d/2, unit='angstrom')
        return HF(mol, 'sto3g').rhf(tolerance=1e-12)

    def test_sigma_pi_separation_co(self):
        """
        Pipek-Mezey preserves the sigma/pi separation of the triple bond of
        CO (one sigma and two pi bonds), whereas Foster-Boys mixes these into
        three equivalent bent bonds
        """
        res = self._co()
        nocc = res['nelec'] // 2

        res_pm = PipekMezey(res, seed=0).run(nr_runners=3)
        res_fb = FosterBoys(res, seed=0).run(nr_runners=3)

        pi_pm = sorted(self._pi_share(res_pm, k) for k in range(nocc))
        pi_fb = sorted(self._pi_share(res_fb, k) for k in range(nocc))

        # Pipek-Mezey: five pure sigma and two pure pi orbitals
        np.testing.assert_almost_equal(pi_pm, [0, 0, 0, 0, 0, 1, 1],
                                       decimal=4)

        # Foster-Boys: three bent bonds, each about two-thirds pi
        np.testing.assert_almost_equal(pi_fb[-3:], [2/3] * 3, decimal=1)

        # the two pi bonds are equivalent
        mobi = PopulationAnalysis(res_pm).mobi(0, 1)
        pi = [k for k in range(nocc) if self._pi_share(res_pm, k) > 0.5]
        np.testing.assert_almost_equal(mobi[pi[0]], mobi[pi[1]], decimal=6)

        # each procedure is best at its own functional
        pm = PipekMezey(res)
        self.assertGreater(pm.functional(res_pm['orbc'], nocc),
                           pm.functional(res_fb['orbc'], nocc))
        self.assertGreater(res_fb['r2final'],
                           FosterBoys(res)._compute_r2(res_pm['orbc'], nocc))

    def test_degenerate_maximum_n2(self):
        """
        In a homonuclear diatomic, any mixture of the sigma and pi bond
        orbitals is shared equally by both atoms. The Pipek-Mezey functional
        is therefore flat in this subspace: random initializations reach the
        same maximum, but with different sigma/pi mixtures
        """
        res = self._n2()
        nocc = res['nelec'] // 2

        results = [PipekMezey(res, seed=seed).run() for seed in (0, 1, 2)]
        values = [r['pmfinal'] for r in results]
        np.testing.assert_almost_equal(values, [values[0]] * 3, decimal=6)

        # the pure sigma/pi set (canonical start) is on the same maximum
        pm = PipekMezey(res)
        C = res['orbc'].copy()
        for _ in range(100):
            C_new = pm._sweep(C, nocc)
            if np.allclose(C_new, C, atol=1e-12):
                break
            C = C_new
        np.testing.assert_almost_equal(pm.functional(C, nocc), values[0],
                                       decimal=6)

    def test_unitary_transformation(self):
        """
        The localized orbitals are orthonormal, span the occupied space
        (the density matrix is unchanged) and leave the virtual orbitals
        untouched
        """
        res = self._n2()
        nocc = res['nelec'] // 2
        S = res['overlap']
        # Reordering input virtuals leaves the occupied state unchanged and
        # makes an accidental energy sort observable even without degeneracy.
        res['orbc'][:, nocc:] = res['orbc'][:, nocc:][:, ::-1].copy()
        res['orbe'][nocc:] = res['orbe'][nocc:][::-1].copy()

        for population in ('mulliken', 'lowdin'):
            res_pm = PipekMezey(res, population=population,
                                seed=1).run(nr_runners=2)
            C = res_pm['orbc']
            np.testing.assert_almost_equal(C.T @ S @ C, np.identity(len(C)),
                                           decimal=8)
            P = 2.0 * C[:, :nocc] @ C[:, :nocc].T
            np.testing.assert_almost_equal(P, res['density'], decimal=8)
            np.testing.assert_array_equal(C[:, nocc:], res['orbc'][:, nocc:])
            np.testing.assert_allclose(res_pm['orbe'][nocc:], res['orbe'][nocc:], atol=1e-8)
            self.assertGreater(res_pm['pmfinal'], res_pm['pmstart'])

    def testCH4(self):
        """
        Four equivalent C-H bond orbitals for methane
        """
        mol = Molecule()
        dist = 1.78/2
        mol.add_atom('C', 0.0, 0.0, 0.0, unit='angstrom')
        mol.add_atom('H', dist, dist, dist, unit='angstrom')
        mol.add_atom('H', -dist, -dist, dist, unit='angstrom')
        mol.add_atom('H', -dist, dist, -dist, unit='angstrom')
        mol.add_atom('H', dist, -dist, -dist, unit='angstrom')

        res = HF(mol, 'sto3g').rhf()
        res_pm = PipekMezey(res, seed=0).run(nr_runners=2)

        np.testing.assert_almost_equal(res_pm['orbe'][1:5],
                                       [res_pm['orbe'][1]] * 4, decimal=4)

    def testCH3UHF(self):
        """
        For UHF results, both spin channels are localized independently and
        the spin densities are preserved
        """
        R = 2.039
        sqrt3 = np.sqrt(3.0)
        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, 0.0)
        mol.add_atom('H',  R, 0.0, 0.0)
        mol.add_atom('H', -0.5 * R,  0.5 * sqrt3 * R, 0.0)
        mol.add_atom('H', -0.5 * R, -0.5 * sqrt3 * R, 0.0)

        res = HF(mol, 'sto3g').uhf(multiplicity=2, tolerance=1e-10)
        res_pm = PipekMezey(res, seed=0).run(nr_runners=2)

        for spin in ('alpha', 'beta'):
            nocc = res['n' + spin]
            C = res_pm['orbc_' + spin][:, :nocc]
            np.testing.assert_almost_equal(C @ C.T, res['density_' + spin],
                                           decimal=8)
            self.assertIn('pmfinal_' + spin, res_pm)

    def test_frozen_core(self):
        """
        With a frozen core, the 1s orbitals of CO remain the canonical ones
        and only the valence orbitals are localized
        """
        res = self._co()
        res_pm = PipekMezey(res, frozen_core=True, seed=0).run(nr_runners=2)

        self.assertEqual(res_pm['ncore'], 2)
        np.testing.assert_allclose(res_pm['orbe'][:2], res['orbe'][:2],
                                   atol=1e-5)
        # the frozen orbitals keep their order and sign
        np.testing.assert_array_equal(res_pm['orbc'][:, :2],
                                      res['orbc'][:, :2])

        nocc = res['nelec'] // 2
        pi = sorted(self._pi_share(res_pm, k) for k in range(nocc))
        np.testing.assert_almost_equal(pi, [0, 0, 0, 0, 0, 1, 1], decimal=4)

        # without a frozen core, the 1s orbitals mix with the lone pairs
        res_free = PipekMezey(res, seed=0).run(nr_runners=2)
        self.assertGreater(abs(res_free['orbe'][0] - res['orbe'][0]), 0.1)

    def test_population_argument(self):
        """
        Test that the population argument is validated
        """
        res = self._n2()
        with self.assertRaises(ValueError):
            PipekMezey(res, population='hirshfeld')

if __name__ == '__main__':
    unittest.main()
