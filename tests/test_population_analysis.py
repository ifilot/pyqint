import unittest
from pyqint import Molecule, HF, PopulationAnalysis, MoleculeBuilder, PipekMezey, CGF
import numpy as np

class TestMOPA(unittest.TestCase):

    def test_lowdin_with_redundant_h2_basis(self):
        mol = MoleculeBuilder.from_name("h2")
        aos, _ = mol.build_basis("sto3g")
        result = HF(mol, aos + [aos[0], aos[0]]).rhf()
        self.assertTrue(result["converged"])
        analysis = PopulationAnalysis(result)
        populations = np.array([1 - analysis.lowdin(i) for i in range(2)])
        np.testing.assert_allclose(populations.sum(), 2)
        bond_index = analysis.mobi(0, 1, method="lowdin")[0]
        self.assertAlmostEqual(bond_index, populations.prod())
        localized = PipekMezey(result, population="lowdin").run()
        self.assertAlmostEqual(localized["pmfinal"], np.sum((populations / 2) ** 2))

    def test_lowdin_overlap_eigenvalue_tolerance(self):
        mol = MoleculeBuilder.from_name("h2")
        result = HF(mol, "sto3g").rhf()
        result["overlap"] = np.diag([1., -np.finfo(float).eps])
        self.assertTrue(np.isfinite(PopulationAnalysis(result).lowdin(0)))
        self.assertTrue(np.isfinite(PipekMezey(result, population="lowdin").run()["pmfinal"]))

        result["overlap"][1, 1] = -1e-4
        with self.assertRaisesRegex(ValueError, "positive semidefinite"):
            PopulationAnalysis(result).lowdin(0)
        with self.assertRaisesRegex(ValueError, "positive semidefinite"):
            PipekMezey(result, population="lowdin")

    def test_floating_basis_function_is_rejected(self):
        mol = MoleculeBuilder.from_name("h2")
        aos, _ = mol.build_basis("sto3g")
        floating = CGF([0., 0., 0.])
        floating.add_gto(1., 0.8, 0, 0, 0)
        result = HF(mol, aos + [floating]).rhf()
        for analysis in (PopulationAnalysis, PipekMezey):
            with self.subTest(analysis=analysis), self.assertRaisesRegex(ValueError, "exactly one nucleus"):
                analysis(result)

    def test_population_analysis_CO(self):
        """
        Test population analysis for CO
        """
        d = 1.145414
        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('O', 0.0, 0.0,  d/2, unit='angstrom')

        res = HF(mol, 'sto3g').rhf()

        #
        # Molecular orbital hamilton population analysis
        #
        pa = PopulationAnalysis(res)
        coeff = pa.mohp(0, 1)

        coeff_ref = np.array([
            0.0399,
            0.0104,
           -0.4365,
            0.2051,
           -0.2918,
           -0.2918,
            0.1098,
            0.5029,
            0.5029,
            6.4827
        ])

        # note that Foster-Boys optimization is somewhat random and thus
        # we use relatively loose testing criteria
        np.testing.assert_almost_equal(coeff,
                                       coeff_ref,
                                       decimal=4)

        #
        # Molecular orbital overlap population analysis
        #
        coeff = pa.moop(0, 1)

        coeff_ref = np.array([
            -2.1775e-03,
            -1.0086e-03,
            3.0634e-01,
            -6.6286e-02,
            1.7070e-01,
            1.7070e-01,
            -5.5375e-02,
            -2.9420e-01,
            -2.9420e-01,
            -3.2478e+00,
        ])

        # note that Foster-Boys optimization is somewhat random and thus
        # we use relatively loose testing criteria
        np.testing.assert_almost_equal(coeff,
                                       coeff_ref,
                                       decimal=4)

        #
        # Molecular orbital bond index analysis (Mayer, the default)
        #
        coeff = pa.mobi(0, 1)

        coeff_ref = np.array([
            -2.4974e-03,
            -4.2831e-04,
            5.5881e-01,
            1.9493e-01,
            8.1326e-01,
            8.1326e-01,
            1.3717e-01,
            -8.1326e-01,
            -8.1326e-01,
            -8.8799e-01,
        ])

        np.testing.assert_almost_equal(coeff,
                                       coeff_ref,
                                       decimal=4)

        #
        # Molecular orbital bond index analysis (Wiberg, Löwdin basis)
        #
        coeff = pa.mobi(0, 1, method='lowdin')

        coeff_ref = np.array([
            1.4749e-03,
            1.5997e-03,
            7.1440e-01,
            1.3074e-01,
            8.2412e-01,
            8.2412e-01,
            1.0852e-01,
            -8.2412e-01,
            -8.2412e-01,
            -9.5674e-01,
        ])

        np.testing.assert_almost_equal(coeff,
                                       coeff_ref,
                                       decimal=4)

        #
        # Charge Analyses
        #
        charges_mulliken = [pa.mulliken(n) for n in range(len(mol))]
        charges_lowdin =   [pa.lowdin(n) for n in range(len(mol))]

        v = 0.198
        np.testing.assert_almost_equal(charges_mulliken,
                                       [v, -v],
                                       decimal=3)

        v = 0.047
        np.testing.assert_almost_equal(charges_lowdin,
                                       [v, -v],
                                       decimal=3)

    def test_population_analysis_methane(self):
        """
        Test charge analysis for methane
        """
        mol = MoleculeBuilder.from_name('CH4')
        res = HF(mol, 'sto3g').rhf()
        pa = PopulationAnalysis(res)

        charges_mulliken = [pa.mulliken(n) for n in range(len(mol))]
        charges_lowdin =   [pa.lowdin(n) for n in range(len(mol))]

        v = -0.248559
        np.testing.assert_almost_equal(charges_mulliken,
                                       [v, -v/4, -v/4, -v/4, -v/4],
                                       decimal=3)

        v = -0.134084
        np.testing.assert_almost_equal(charges_lowdin,
                                       [v, -v/4, -v/4, -v/4, -v/4],
                                       decimal=3)

    def test_population_analysis_uhf_closed_shell(self):
        """
        For a closed-shell system, the alpha and beta contributions of a
        UHF calculation should sum to the RHF result
        """
        d = 1.145414
        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('O', 0.0, 0.0,  d/2, unit='angstrom')

        res_rhf = HF(mol, 'sto3g').rhf(tolerance=1e-12)
        res_uhf = HF(mol, 'sto3g').uhf(multiplicity=1, tolerance=1e-12)

        pa_rhf = PopulationAnalysis(res_rhf)
        pa_uhf = PopulationAnalysis(res_uhf)

        for method in ('moop', 'mohp', 'mobi'):
            coeff_rhf = getattr(pa_rhf, method)(0, 1)
            coeff_uhf = getattr(pa_uhf, method)(0, 1, spin='alpha') + \
                        getattr(pa_uhf, method)(0, 1, spin='beta')
            np.testing.assert_almost_equal(coeff_uhf, coeff_rhf, decimal=4)

        coeff_rhf = pa_rhf.mobi(0, 1, method='lowdin')
        coeff_uhf = pa_uhf.mobi(0, 1, spin='alpha', method='lowdin') + \
                    pa_uhf.mobi(0, 1, spin='beta', method='lowdin')
        np.testing.assert_almost_equal(coeff_uhf, coeff_rhf, decimal=4)

        for n in range(len(mol)):
            np.testing.assert_almost_equal(pa_uhf.mulliken(n),
                                           pa_rhf.mulliken(n), decimal=4)
            np.testing.assert_almost_equal(pa_uhf.lowdin(n),
                                           pa_rhf.lowdin(n), decimal=4)
            np.testing.assert_almost_equal(pa_uhf.mulliken_spin(n), 0.0,
                                           decimal=4)
            self.assertEqual(pa_rhf.mulliken_spin(n), 0.0)

    def test_population_analysis_uhf_ch3(self):
        """
        Test charge and spin population analysis for the methyl radical
        """
        R = 2.039
        sqrt3 = np.sqrt(3.0)

        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, 0.0)
        mol.add_atom('H',  R, 0.0, 0.0)
        mol.add_atom('H', -0.5 * R,  0.5 * sqrt3 * R, 0.0)
        mol.add_atom('H', -0.5 * R, -0.5 * sqrt3 * R, 0.0)

        res = HF(mol, 'sto3g').uhf(multiplicity=2, tolerance=1e-12)
        pa = PopulationAnalysis(res)

        # charges sum to the total charge of the (neutral) molecule
        for method in (pa.mulliken, pa.lowdin):
            charges = [method(n) for n in range(len(mol))]
            np.testing.assert_almost_equal(np.sum(charges), 0.0, decimal=6)
            np.testing.assert_almost_equal(charges[1:],
                                           [charges[1]] * 3, decimal=4)

        # spin populations sum to N_alpha - N_beta, with the unpaired
        # electron residing on the carbon atom
        for method in (pa.mulliken_spin, pa.lowdin_spin):
            spins = [method(n) for n in range(len(mol))]
            np.testing.assert_almost_equal(np.sum(spins),
                                           res['nalpha'] - res['nbeta'],
                                           decimal=6)
            self.assertGreater(spins[0], 1.0)
            np.testing.assert_almost_equal(spins[1:], [spins[1]] * 3,
                                           decimal=4)

        # alpha and beta channels differ for an open-shell system
        coeff_alpha = pa.mohp(0, 1, spin='alpha')
        coeff_beta = pa.mohp(0, 1, spin='beta')
        self.assertEqual(coeff_alpha.shape, (len(res['cgfs']),))
        self.assertFalse(np.allclose(coeff_alpha, coeff_beta))

    def test_population_analysis_spin_argument(self):
        """
        Test that the spin argument is validated
        """
        mol = MoleculeBuilder.from_name('CH4')
        res_rhf = HF(mol, 'sto3g').rhf()
        res_uhf = HF(mol, 'sto3g').uhf(multiplicity=1)

        with self.assertRaises(ValueError):
            PopulationAnalysis(res_rhf).moop(0, 1, spin='alpha')

        for spin in (None, 'up'):
            with self.assertRaises(ValueError):
                PopulationAnalysis(res_uhf).moop(0, 1, spin=spin)

    @staticmethod
    def _bond_indices(res, n1, n2):
        """
        Reference Mayer and Wiberg-Löwdin bond indices, evaluated directly
        from the density matrices (open-shell forms for UHF results)
        """
        pa = PopulationAnalysis(res)
        A, B = pa._basis_indices_for_atoms(n1, n2)
        S = res['overlap']
        s, U = np.linalg.eigh(S)
        X = U @ np.diag(np.sqrt(s)) @ U.T

        if 'density_alpha' in res:
            Ps = [2.0 * res['density_alpha'], 2.0 * res['density_beta']]
            w = 0.5
        else:
            Ps = [res['density']]
            w = 1.0

        mayer = 0.0
        wiberg = 0.0
        for P in Ps:
            PS = P @ S
            Pp = X @ P @ X
            mayer += w * np.sum(PS[np.ix_(A, B)] * PS[np.ix_(B, A)].T)
            wiberg += w * np.sum(Pp[np.ix_(A, B)]**2)

        return mayer, wiberg

    def test_mobi_bond_index_n2(self):
        """
        The MOBI values of the occupied orbitals sum to the Mayer bond index
        (default) or to the Wiberg bond index in the Löwdin basis; for N2 in
        a minimal basis set, both equal three
        """
        d = 1.0977
        mol = Molecule()
        mol.add_atom('N', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('N', 0.0, 0.0,  d/2, unit='angstrom')

        res = HF(mol, 'sto3g').rhf(tolerance=1e-12)
        pa = PopulationAnalysis(res)
        nocc = res['nelec'] // 2
        mayer, wiberg = self._bond_indices(res, 0, 1)

        np.testing.assert_almost_equal(np.sum(pa.mobi(0, 1)[:nocc]),
                                       mayer, decimal=8)
        np.testing.assert_almost_equal(
            np.sum(pa.mobi(0, 1, method='lowdin')[:nocc]), wiberg, decimal=8)
        np.testing.assert_almost_equal(mayer, 3.0, decimal=2)
        np.testing.assert_almost_equal(wiberg, 3.0, decimal=2)

        # the core orbitals do not contribute
        np.testing.assert_almost_equal(pa.mobi(0, 1)[:2], [0.0, 0.0],
                                       decimal=1)

    def test_mobi_unitary_invariance(self):
        """
        Individual MOBI values change under a rotation of the occupied
        orbitals, but their sum over the occupied orbitals does not
        """
        d = 1.145414
        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('O', 0.0, 0.0,  d/2, unit='angstrom')

        res = HF(mol, 'p631').rhf(tolerance=1e-12)
        nocc = res['nelec'] // 2

        rng = np.random.default_rng(42)
        Q, _ = np.linalg.qr(rng.normal(size=(nocc, nocc)))
        res_rot = dict(res)
        res_rot['orbc'] = res['orbc'].copy()
        res_rot['orbc'][:, :nocc] = res['orbc'][:, :nocc] @ Q

        pa = PopulationAnalysis(res)
        pa_rot = PopulationAnalysis(res_rot)

        for method in ('mayer', 'lowdin'):
            b = pa.mobi(0, 1, method=method)[:nocc]
            b_rot = pa_rot.mobi(0, 1, method=method)[:nocc]
            self.assertFalse(np.allclose(b, b_rot))
            np.testing.assert_almost_equal(np.sum(b_rot), np.sum(b),
                                           decimal=8)

    def test_mobi_uhf_open_shell(self):
        """
        For an open-shell system, the occupied alpha and beta MOBI values
        together sum to the open-shell Mayer (or Wiberg-Löwdin) bond index
        """
        R = 2.039
        sqrt3 = np.sqrt(3.0)

        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, 0.0)
        mol.add_atom('H',  R, 0.0, 0.0)
        mol.add_atom('H', -0.5 * R,  0.5 * sqrt3 * R, 0.0)
        mol.add_atom('H', -0.5 * R, -0.5 * sqrt3 * R, 0.0)

        res = HF(mol, 'sto3g').uhf(multiplicity=2, tolerance=1e-12)
        pa = PopulationAnalysis(res)
        mayer, wiberg = self._bond_indices(res, 0, 1)

        for method, ref in (('mayer', mayer), ('lowdin', wiberg)):
            total = sum(np.sum(pa.mobi(0, 1, spin=spin,
                                       method=method)[:res['n' + spin]])
                        for spin in ('alpha', 'beta'))
            np.testing.assert_almost_equal(total, ref, decimal=8)

        # a C-H single bond
        np.testing.assert_almost_equal(mayer, 1.0, decimal=1)

    def test_mobi_method_argument(self):
        """
        Test that the method argument is validated
        """
        mol = MoleculeBuilder.from_name('CH4')
        res = HF(mol, 'sto3g').rhf()
        with self.assertRaises(ValueError):
            PopulationAnalysis(res).mobi(0, 1, method='wiberg')

if __name__ == '__main__':
    unittest.main()
