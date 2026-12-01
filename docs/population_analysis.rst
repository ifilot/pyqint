.. index:: population-analysis

Population Analysis
===================

.. contents:: Table of Contents
    :depth: 3

.. note::

    Population analysis supports both restricted (RHF) and unrestricted (UHF)
    Hartree-Fock results. The specifics for UHF are discussed in
    :ref:`population_analysis_uhf`.

Single Atom Population Analysis
-------------------------------

Single-atom population analysis aims to assign an effective electronic
population (and corresponding atomic charge) to each atom in a molecule by
partitioning the total electron density among atom-centered basis functions.
While such atomic charges are not quantum-mechanical observables, they are
widely used as qualitative indicators of charge transfer, polarity, and
chemical bonding.

In :program:`PyQInt`, two closely related single-atom population analysis
techniques are implemented:

* **Mulliken Population Analysis**
* **Löwdin Population Analysis**

Both methods operate on the one-particle density matrix expressed in a
localized atomic orbital basis.

.. note::

    Every basis function has to be centered on exactly one nucleus.
    :code:`PopulationAnalysis` raises a :code:`ValueError` for multicenter
    functions (such as symmetry-adapted combinations spanning several atoms)
    and for floating or bond-centered functions, because their electrons
    cannot be assigned to an atom.

Mulliken Population Analysis
****************************

In Mulliken population analysis, the electronic population associated with
atom :math:`A` is obtained by summing the diagonal elements of the
*overlap-weighted density matrix* corresponding to basis functions centered on
that atom.

The overlap-weighted density matrix is defined as

.. math::

    \mathbf{P}^{(\mathrm{M})} = \mathbf{P}\mathbf{S}

where :math:`\mathbf{P}` is the density matrix and :math:`\mathbf{S}` is the
overlap matrix.

The Mulliken population of atom :math:`A` is then given by

.. math::

    N_A^{(\mathrm{M})} =
    \sum_{i \in A} P^{(\mathrm{M})}_{ii}

and the corresponding Mulliken atomic charge is

.. math::

    q_A^{(\mathrm{M})} = Z_A - N_A^{(\mathrm{M})}

where :math:`Z_A` is the nuclear charge of atom :math:`A`.

Mulliken population analysis is straightforward to compute but is known to be
highly sensitive to the choice of basis set, particularly in the presence of
diffuse or highly overlapping basis functions.

Löwdin Population Analysis
**************************

Löwdin population analysis mitigates some of the basis-set dependence of
Mulliken analysis by first transforming the density matrix into an
orthonormalized basis using Löwdin symmetric orthogonalization.

The Löwdin orthogonalization matrix is defined as

.. math::

    \mathbf{X} = \mathbf{S}^{-1/2}

where :math:`\mathbf{S}` is the overlap matrix. The density matrix in the
orthonormalized basis is then given by

.. math::

    \mathbf{P}' = \mathbf{X}\mathbf{P}\mathbf{X}

The Löwdin population of atom :math:`A` is obtained as

.. math::

    N_A^{(\mathrm{L})} =
    \sum_{i \in A} P'_{ii}

with the corresponding Löwdin atomic charge

.. math::

    q_A^{(\mathrm{L})} = Z_A - N_A^{(\mathrm{L})}

Because the Löwdin transformation produces an orthonormal basis, Löwdin
populations are generally more stable with respect to basis-set variations and
are often regarded as more physically meaningful than Mulliken populations.

Example: Atomic Charge Analysis
*******************************

The following example demonstrates Mulliken and Löwdin atomic charge analysis
for methane (CH\ :sub:`4`) using a minimal STO-3G basis set.

.. code-block:: python

    from pyqint import MoleculeBuilder, HF, PopulationAnalysis

    mol = MoleculeBuilder.from_name('CH4')
    res = HF(mol, 'sto3g').rhf()
    pa = PopulationAnalysis(res)

    charges_mulliken = [pa.mulliken(n) for n in range(len(mol))]
    charges_lowdin   = [pa.lowdin(n)   for n in range(len(mol))]

    print('Symbol  Lowdin        Mulliken')
    for a, cl, cm in zip(mol, charges_lowdin, charges_mulliken):
        print('%2s  %12.6f  %12.6f' % (a[0], cl, cm))

Example output::

    Symbol  Lowdin        Mulliken
     C     -0.134084     -0.248559
     H      0.033521      0.062140
     H      0.033521      0.062140
     H      0.033521      0.062140
     H      0.033521      0.062140

In both population analysis schemes, carbon carries a net negative charge,
while the four hydrogen atoms carry equal positive charges, reflecting the
tetrahedral symmetry of the molecule. The Löwdin charges are smaller in
magnitude than the Mulliken charges, consistent with the reduced basis-set
sensitivity of Löwdin population analysis.

For neutral molecules, the sum of all atomic charges obtained from either scheme
is exactly zero. 

Molecular Orbital Hamilton and Overlap Population and Bond Index Analysis
-------------------------------------------------------------------------

.. note::

    In earlier versions of :program:`PyQInt`, this functionality was
    erroneously referred to as *Crystal Orbital Hamilton Population* (COHP).
    While the underlying idea is closely related, COHP is formally defined
    for *crystal orbitals* (Bloch functions) in periodic systems.

Background of MOHP, MOOP, and MOBI
**********************************

Within the scope of chemical bonding analysis, molecular orbitals can be
classified as bonding, antibonding, or non-bonding with respect to any given
pair of atoms. When working with localized basis functions, this classification
can be made explicit by projecting molecular orbitals onto atomic subspaces.

Two closely related population analysis techniques are implemented in *pyqint*:

* **MOHP** - Molecular Orbital *Hamilton* Population
* **MOOP** - Molecular Orbital *Overlap* Population
* **MOBI** - Molecular Orbital *Bond* Index

All three analyses quantify the contribution of a given molecular orbital to the
interaction between two atoms.

In a localized basis representation, the **MOHP coefficient** of molecular
orbital :math:`k` with respect to atoms :math:`A` and :math:`B` is defined as

.. math::

    \mathrm{MOHP}_k =
    2 \sum_{i \in A} \sum_{j \in B}
    C_{ik} \, H_{ij} \, C_{jk}

where:

- :math:`C_{ik}` and :math:`C_{jk}` are elements of the molecular orbital
  coefficient matrix :math:`\mathbf{C}`
- :math:`H_{ij}` is an element of the Fock (Hamiltonian) matrix
- the factor of 2 accounts for spin degeneracy in restricted Hartree-Fock theory
  (for unrestricted Hartree-Fock, see
  :ref:`population_analysis_uhf`)

Analogously, the **MOOP coefficient** is defined as

.. math::

    \mathrm{MOOP}_k =
    2 \sum_{i \in A} \sum_{j \in B}
    C_{ik} \, S_{ij} \, C_{jk}

where :math:`S_{ij}` is an element of the overlap matrix :math:`\mathbf{S}`.

Lastly, the **MOBI coefficient** resolves a bond index into contributions of
the individual molecular orbitals, such that the sum over the occupied orbitals
gives the bond index between atoms :math:`A` and :math:`B`. Two bond indices are
available via the :code:`method` argument of :code:`mobi()`.

By default (:code:`method='mayer'`), MOBI resolves the Mayer bond index

.. math::

    B_{AB} = \sum_{i \in A} \sum_{j \in B} (\mathbf{PS})_{ij} \, (\mathbf{PS})_{ji},

which accounts for the non-orthogonality of the atomic orbital basis. Writing
:math:`(\mathbf{PS})_{ij} = \sum_k n_k C_{ik} (\mathbf{SC})_{jk}`, with
:math:`n_k = 2` the occupation of orbital :math:`k`, and symmetrizing in
:math:`A` and :math:`B` gives

.. math::

    \mathrm{MOBI}_k =
    \sum_{i \in A} \sum_{j \in B}
    \left[ C_{ik} \, (\mathbf{SC})_{jk} \, (\mathbf{PS})_{ji}
         + C_{jk} \, (\mathbf{SC})_{ik} \, (\mathbf{PS})_{ij} \right].

This definition uses the same (Mulliken-type) partitioning of the atomic orbital
basis over the atoms as MOHP and MOOP.

Alternatively (:code:`method='lowdin'`), MOBI resolves the Wiberg bond index in
the Löwdin-orthogonalized basis, with :math:`\mathbf{C}' = \mathbf{S}^{1/2}\mathbf{C}`
and :math:`\mathbf{P}' = \mathbf{S}^{1/2}\mathbf{P}\mathbf{S}^{1/2}`:

.. math::

    \mathrm{MOBI}_k =
    2 \sum_{i \in A} \sum_{j \in B}
    C'_{ik} \, P'_{ij} \, C'_{jk},
    \qquad
    \sum_{k}^{\mathrm{occ}} \mathrm{MOBI}_k = \sum_{i \in A} \sum_{j \in B} \left(P'_{ij}\right)^2 .

This variant is the molecular analogue of the Crystal Orbital Bond Index
(COBI), which is likewise defined in an orthonormal local basis.

.. note::

    Bond indices, like Mulliken and Löwdin charges, depend on how the basis
    functions are assigned to the atoms. They do not converge with increasing
    basis set size, and diffuse (augmented) basis functions make them
    erratic. Basis sets without diffuse functions are recommended.

.. note::

    MOHP, MOOP, and MOBI can be evaluated for virtual (unoccupied) orbitals.
    However, the interpretation of such values should be made with caution,
    as virtual orbitals do not correspond to occupied electronic states. For
    MOBI, only the occupied orbitals contribute to the bond index; the value
    of a virtual orbital is the contribution it would make if it were
    occupied, with the density matrix kept fixed.

Procedure of MOHP, MOOP, and MOBI
*********************************

MOHP, MOOP, and MOBI calculations are performed using the `PopulationAnalysis` class, 
which takes the output of a Hartree-Fock calculation as input.

The example below demonstrates MOHP, MOOP, and MOBI analysis for the CO molecule.

.. code-block:: python

    from pyqint import MoleculeBuilder, HF, PopulationAnalysis

    mol = MoleculeBuilder.from_name('CO')
    res = HF(mol, 'sto3g').rhf()
    mopa = PopulationAnalysis(res)

    mohp = mopa.mohp(0, 1)
    moop = mopa.moop(0, 1)
    mobi = mopa.mobi(0, 1)

    print('MOHP, MOOP, and MOBI values of canonical Hartree-Fock orbitals')
    for i, (e, h, o, b) in enumerate(zip(res['orbe'], mohp, moop, mobi)):
        print('%3i %12.4f %12.4f %12.4f %12.4f' % (i+1, e, h, o, b))

Example output::

  MOHP, MOOP, and MOBI values of canonical Hartree-Fock orbitals
    1     -20.3914       0.0319      -0.0017      -0.0019
    2     -11.0902       0.0094      -0.0009      -0.0004
    3      -1.4047      -0.4347       0.2937       0.5177
    4      -0.6899       0.1977      -0.0663       0.2075
    5      -0.5094      -0.2736       0.1562       0.8001
    6      -0.5094      -0.2736       0.1562       0.8001
    7      -0.4409       0.0813      -0.0375       0.1858
    8       0.2865       0.4489      -0.2562      -0.8001
    9       0.2865       0.4489      -0.2562      -0.8001
   10       0.9253       5.1204      -2.6744      -0.9087

MOHP, MOOP, and MOBI analysis of Foster-Boys localized orbitals
***************************************************************

It is often insightful to perform population analysis on *localized*
molecular orbitals. Since Foster-Boys localization corresponds to a unitary
transformation of the occupied orbital subspace, the output of a
Foster-Boys localization can be passed directly to the `PopulationAnalysis` class.

The example below compares MOHP values obtained from canonical and
Foster-Boys localized orbitals.

.. code-block:: python

    from pyqint import MoleculeBuilder, HF, FosterBoys, PopulationAnalysis
    import numpy as np

    mol = MoleculeBuilder.from_name('CO')
    res = HF(mol, 'sto3g').rhf()
    mopa = PopulationAnalysis(res)
    mohp = mopa.mohp(0, 1)
    moop = mopa.moop(0, 1)
    mobi = mopa.mobi(0, 1)

    res_fb = FosterBoys(res).run()
    mopa_fb = PopulationAnalysis(res_fb)
    mohp_fb = mopa_fb.mohp(0, 1)
    moop_fb = mopa_fb.moop(0, 1)
    mobi_fb = mopa_fb.mobi(0, 1)

    print('Sum of MOHP (canonical orbitals):',
          np.sum(mohp[:7]))
    print('Sum of MOHP (Foster-Boys orbitals):',
          np.sum(mohp_fb[:7]))

    print('Sum of MOOP (canonical orbitals):',
          np.sum(moop[:7]))
    print('Sum of MOOP (Foster-Boys orbitals):',
          np.sum(moop_fb[:7]))

    print('Sum of MOBI (canonical orbitals):',
          np.sum(mobi[:7]))
    print('Sum of MOBI (Foster-Boys orbitals):',
          np.sum(mobi_fb[:7]))

Example output::

    Sum of MOHP (canonical orbitals): -0.6617486641766972
    Sum of MOHP (Foster-Boys orbitals): -0.6617486641766972
    Sum of MOOP (canonical orbitals): 0.49960515685531653
    Sum of MOOP (Foster-Boys orbitals): 0.49960515685531626
    Sum of MOBI (canonical orbitals): 2.5088677898731264
    Sum of MOBI (Foster-Boys orbitals): 2.5088677898731286

The results demonstrate that while individual MOHP, MOOP, and MOBI contributions may
differ significantly between canonical and localized orbitals, the **sum over
the occupied subspace is invariant under unitary transformations**. This
invariance reflects the fact that the total bonding character, electron density,
and total energy of the system are preserved under orbital localization
procedures.

.. _population_analysis_uhf:

Unrestricted Hartree-Fock
-------------------------

The :code:`PopulationAnalysis` class accepts the output of an unrestricted
Hartree-Fock calculation (or of a Foster-Boys localization thereof) as well.

Charges and spin populations
****************************

The Mulliken and Löwdin atomic charges are evaluated from the total density
matrix :math:`\mathbf{P} = \mathbf{P}^{\alpha} + \mathbf{P}^{\beta}` and
are thus obtained in exactly the same way as for RHF.

For open-shell systems it is additionally insightful to determine where the
unpaired electrons reside. This is captured by the *spin population*, which
is obtained by applying the same partitioning to the spin density matrix
:math:`\mathbf{P}^{\alpha} - \mathbf{P}^{\beta}`. For example, the Mulliken
spin population of atom :math:`A` reads

.. math::

    \rho_A^{(\mathrm{M})} =
    \sum_{i \in A} \left[(\mathbf{P}^{\alpha} - \mathbf{P}^{\beta})\mathbf{S}\right]_{ii}

The spin populations sum to :math:`N_{\alpha} - N_{\beta}`. They are
available via the :code:`mulliken_spin` and :code:`lowdin_spin` methods. For
RHF results, these methods return zero.

.. code-block:: python

    from pyqint import Molecule, HF, PopulationAnalysis
    import numpy as np

    # planar methyl radical (doublet)
    R = 2.039
    sqrt3 = np.sqrt(3.0)
    mol = Molecule()
    mol.add_atom('C', 0.0, 0.0, 0.0)
    mol.add_atom('H',  R, 0.0, 0.0)
    mol.add_atom('H', -0.5 * R,  0.5 * sqrt3 * R, 0.0)
    mol.add_atom('H', -0.5 * R, -0.5 * sqrt3 * R, 0.0)

    res = HF(mol, 'sto3g').uhf(multiplicity=2)
    pa = PopulationAnalysis(res)

    print('Atom   Charge (M)   Spin (M)   Charge (L)   Spin (L)')
    for n, atom in enumerate(mol):
        print('%2s  %12.6f %10.6f %12.6f %10.6f' % (atom[0],
              pa.mulliken(n), pa.mulliken_spin(n),
              pa.lowdin(n), pa.lowdin_spin(n)))

Example output::

    Atom   Charge (M)   Spin (M)   Charge (L)   Spin (L)
     C     -0.176093   1.287492    -0.093135   1.206127
     H      0.058698  -0.095831     0.031045  -0.068709
     H      0.058698  -0.095831     0.031045  -0.068709
     H      0.058698  -0.095831     0.031045  -0.068709

The unpaired electron resides on the carbon atom. The small negative spin
populations on the hydrogen atoms are a consequence of spin polarization,
which compensates for a carbon spin population exceeding unity.

MOHP, MOOP, and MOBI
********************

For UHF results, the orbital-resolved analyses are performed per spin channel,
which is selected via the :code:`spin` argument (:code:`'alpha'` or
:code:`'beta'`). This argument is mandatory for UHF results and not allowed
for RHF results. As each spin orbital holds a single electron, the factor of 2
in the definitions of MOHP and MOOP is dropped, and the spin-specific Fock
matrix :math:`\mathbf{F}^{\sigma}` and orbital coefficients
:math:`\mathbf{C}^{\sigma}` are used:

.. math::

    \mathrm{MOHP}^{\sigma}_k =
    \sum_{i \in A} \sum_{j \in B}
    C^{\sigma}_{ik} \, F^{\sigma}_{ij} \, C^{\sigma}_{jk}
    \qquad
    \mathrm{MOOP}^{\sigma}_k =
    \sum_{i \in A} \sum_{j \in B}
    C^{\sigma}_{ik} \, S_{ij} \, C^{\sigma}_{jk}

For MOBI, the definitions above are used per spin channel, with
:math:`\mathbf{C}^{\sigma}` and with :math:`\mathbf{P}` replaced by
:math:`2\mathbf{P}^{\sigma}`, while each spin orbital holds a single electron.
The occupied :math:`\alpha` and :math:`\beta` contributions then sum to the
open-shell generalizations of the bond indices,

.. math::

    B_{AB} = 2 \sum_{\sigma} \sum_{i \in A} \sum_{j \in B}
    (\mathbf{P}^{\sigma}\mathbf{S})_{ij} \, (\mathbf{P}^{\sigma}\mathbf{S})_{ji}

for the Mayer bond index, and analogously with :math:`\mathbf{P}'^{\sigma}` for
the Wiberg bond index in the Löwdin basis.

With these definitions, for a closed-shell system the :math:`\alpha` and
:math:`\beta` contributions of a UHF calculation sum to the RHF result.

.. code-block:: python

    for spin in ('alpha', 'beta'):
        nocc = res['n' + spin]
        mohp = pa.mohp(0, 1, spin=spin)
        print('Sum of MOHP (%5s):' % spin, np.sum(mohp[:nocc]))

Example output::

    Sum of MOHP (alpha): -0.1793903078632079
    Sum of MOHP ( beta): -0.1745035734889992

A complete example, including Foster-Boys localization of the spin orbitals,
is found in :code:`docs/scripts/ch3_uhf_analysis.py`.
