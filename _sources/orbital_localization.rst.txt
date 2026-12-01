.. index:: orbital-localization

Orbital localization: Foster-Boys and Pipek-Mezey
=================================================

.. contents:: Table of Contents
    :depth: 3

.. note::

    Both restricted (RHF) and unrestricted (UHF) Hartree-Fock results are
    supported. For UHF results, the :math:`\alpha` and :math:`\beta`
    orbitals are localized independently; see
    :ref:`orbital_localization_uhf`.

Background of FB
----------------

The canonical orbitals of a Hartree-Fock calculation are defined such that these
will diagonalize the Fock-matrix by which these molecular orbitals are eigenfunctions
of the Fock-operator. Nevertheless, this set of solutions is not unique in the sense
that multiple sets of molecular orbitals produce the same electron density and
the same total electronic energy. One is allowed to perform an arbitrary
unitary transformations on the set of **occupied** orbitals yielding a new
set that is as good as a representation as the old set. Some of these representations
are however more useful than others and one particular useful representation is
the one that makes the orbitals as localized (compact and condensed) as possible.

The degree of localization can be captured via relatively simple metric as given
by

.. math::

    \mathcal{M} = \sum_{i \in \textrm{occ}} \left<\psi_{i} | \vec{r} | \psi_{i} \right>^{2}

where :math:`\psi_{i}` is a molecular orbital and :math:`i` loops over the occupied
molecular orbitals. One obtains (perhaps counter-intuitively) the most localized orbitals
by **maximizing** the value of :code:`\mathcal{M}`.

The process of mixing the molecular orbitals among themselves to the aim of maximizing
is :code:`\mathcal{M}` is embedded in the :code:`FosterBoys` class.

Procedure of FB
---------------

The code below first performs a Hartree-Fock calculation on the CO molecule
after which the localized molecular orbitals are calculated using the
`Foster-Boys method <https://en.wikipedia.org/wiki/Localized_molecular_orbitals#Foster-Boys>`_.
The Foster-Boys localization procedure is present as a separate class in the
:program:`PyQInt` package. It takes the output of a Hartree-Fock calculation
as its input.

.. note::
    The code below uses the PyTessel package for constructing the isosurfaces.
    PyTessel is an external package for easy construction of isosurfaces from
    scalar fields. More information is given 
    `in the corresponding section <#constructing-isosurfaces>`_.

.. code-block:: python

    from pyqint import Molecule, HF, PyQInt, FosterBoys
    import pyqint
    import numpy as np
    from pytessel import PyTessel

    def main():
        res = calculate_co(1.145414)
        resfb = FosterBoys(res).run()

        for i in range(len(res['cgfs'])):
            build_isosurface('MO_%03i' % (i+1),
                             res['cgfs'],
                             resfb['orbc'][:,i],
                             0.1)

    def calculate_co(d):
        """
        Full function for evaluation
        """
        mol = Molecule()
        mol.add_atom('C', 0.0, 0.0, -d/2, unit='angstrom')
        mol.add_atom('O', 0.0, 0.0,  d/2, unit='angstrom')

        result = HF(mol, 'sto3g').rhf()

        return result

    def build_isosurface(filename, cgfs, coeff, isovalue, sz=5, npts=100):
        # generate some data
        isovalue = np.abs(isovalue)
        integrator = PyQInt()
        grid = integrator.build_rectgrid3d(-sz, sz, npts)
        scalarfield = np.reshape(integrator.plot_wavefunction(grid, coeff, cgfs), (npts, npts, npts))
        unitcell = np.diag(np.ones(3) * 2 * sz)

        pytessel = PyTessel()
        vertices, normals, indices = pytessel.marching_cubes(scalarfield.flatten(), scalarfield.shape, unitcell.flatten(), isovalue)
        fname = filename + '_pos.ply'
        pytessel.write_ply(fname, vertices, normals, indices)

        vertices, normals, indices = pytessel.marching_cubes(scalarfield.flatten(), scalarfield.shape, unitcell.flatten(), -isovalue)
        fname = filename + '_neg.ply'
        pytessel.write_ply(fname, vertices, normals, indices)

    if __name__ == '__main__':
        main()

.. figure:: _static/img/co_canonical_isosurfaces.jpg

    Canonical molecular orbitals of CO visualized using isosurfaces with an
    isovalue of +/-0.03.

.. figure:: _static/img/co_fosterboys_isosurfaces.jpg

    Localized molecular orbitals of CO visualized using isosurfaces with an
    isovalue of +/-0.03. Note that the localization procedure has only been
    applied to the occupied molecular orbitals. Observe that the localized
    orbitals contain a triple-degenerate state corresponding to the triple
    bond and two lone pairs for C and O.

Foster-Boys output object
-------------------------

The output object of a Foster-Boys calculation is very similar to the one
of a Hartree-Fock calculation. It is a dictionary that contains the following
elements.

.. list-table:: Description of the data contained in the result library
   :widths: 25 75
   :header-rows: 1

   * - Key
     - Description
   * - :code:`orbe`
     - Orbital energies after the unitary transformation.
   * - :code:`orbc`
     - Orbital coefficient after the unitary transformation.
   * - :code:`nriter`
     - Number of iterations.
   * - :code:`r2start`
     - Initial sum of the squared dipole moment norm of the molecular orbitals.
   * - :code:`r2final`
     - Final sum of the squared dipole moment norm of the molecular orbitals.
   * - :code:`fock`
     - Fock matrix used to evaluate the orbital energies.
   * - :code:`density`
     - Density matrix (unaffected by the localization).

.. hint::

    One can directly connect the output of a Foster-Boys calculation to a
    MOHP calculation. The details of the process are found in the
    `MOHP, MOOP, and MOBI analysis of Foster-Boys localized orbitals section <#MOHP, MOOP, and MOBI analysis of Foster-Boys localized orbitals>`_.

.. _orbital_localization_uhf:

Unrestricted Hartree-Fock
-------------------------

The result of an unrestricted Hartree-Fock calculation can be passed to
:code:`FosterBoys` in exactly the same way. Because a unitary transformation
may only mix orbitals of the same spin, the :math:`\alpha` and :math:`\beta`
orbitals are localized independently, each over its own occupied subspace of
:code:`nalpha` and :code:`nbeta` orbitals, respectively. A spin channel with
fewer than two occupied orbitals is left unchanged.

.. code-block:: python

    from pyqint import Molecule, HF, FosterBoys
    import numpy as np

    R = 2.039
    sqrt3 = np.sqrt(3.0)
    mol = Molecule()
    mol.add_atom('C', 0.0, 0.0, 0.0)
    mol.add_atom('H',  R, 0.0, 0.0)
    mol.add_atom('H', -0.5 * R,  0.5 * sqrt3 * R, 0.0)
    mol.add_atom('H', -0.5 * R, -0.5 * sqrt3 * R, 0.0)

    res = HF(mol, 'sto3g').uhf(multiplicity=2)
    res_fb = FosterBoys(res, seed=0).run(nr_runners=3)

    print(res_fb['orbe_alpha'][:res['nalpha']])
    print(res_fb['orbe_beta'][:res['nbeta']])

The output dictionary mirrors the one of the UHF procedure: the keys
:code:`orbe`, :code:`orbc`, :code:`fock`, :code:`density`, :code:`nriter`,
:code:`r2start` and :code:`r2final` are provided per spin channel with an
:code:`_alpha` or :code:`_beta` suffix (e.g. :code:`orbc_alpha`,
:code:`r2final_beta`). Furthermore, the total density matrix
:code:`density` and the spin information :code:`nalpha`, :code:`nbeta` and
:code:`multiplicity` are included. As such, the output can be passed directly
to :code:`PopulationAnalysis` and :code:`ContourPlotter` (using the
:code:`spin` argument).

.. note::

    For open-shell systems, the singly occupied orbital is part of the
    occupied :math:`\alpha` subspace and may be mixed with other occupied
    orbitals during localization. For example, for the methyl radical the
    carbon 1s orbital and the singly occupied carbon 2p orbital are combined
    into two hybrid orbitals in the :math:`\alpha` channel.

.. _orbital_localization_pm:

Pipek-Mezey
-----------

Background of PM
****************

Foster-Boys is not the only criterion for localized orbitals. The
Pipek-Mezey procedure [#pm]_ does not ask for orbitals that are compact in
space, but for orbitals that reside on as few atoms as possible. It maximizes

.. math::

    \mathcal{P} = \sum_{i \in \textrm{occ}} \sum_{A} \left(Q_{A}^{i}\right)^{2}

where :math:`Q_{A}^{i}` is the population of orbital :math:`i` on atom
:math:`A`. By default, Mulliken populations are used,
:math:`Q_{A}^{i} = \sum_{\mu \in A} C_{\mu i} (\mathbf{SC})_{\mu i}`, as in the
original formulation; Löwdin populations are available via
:code:`population='lowdin'`. The functional is maximized by sweeps of 2x2
rotations, each of which is solved analytically.

The two criteria lead to different descriptions of multiple bonds. Foster-Boys
mixes the :math:`\sigma` and :math:`\pi` bonds of a double or triple bond into
equivalent "bent" (banana) bonds, as these have their centroids furthest
apart. Pipek-Mezey has no such preference and keeps the :math:`\sigma` and
:math:`\pi` bonds separate. Both are equally valid representations of the same
wave function: they differ by a unitary transformation of the occupied
orbitals and yield the same electron density and total energy.

.. note::

    For a homonuclear bond (e.g. in N\ :sub:`2`), any mixture of the
    :math:`\sigma` and :math:`\pi` bond orbitals is shared equally by both
    atoms, such that the Pipek-Mezey functional is flat in this subspace.
    Different random initializations then reach the same maximum with a
    different :math:`\sigma`/:math:`\pi` mixture. For a polar bond (e.g. in
    CO), the :math:`\sigma` and :math:`\pi` bonds have different polarities
    and the maximum is unique.

    Similarly, a core orbital and a lone pair on the same atom both reside
    fully on that atom, such that the functional does not distinguish between
    their mixtures. The argument :code:`frozen_core=True` keeps the core
    orbitals as they are and only localizes the valence orbitals.

Procedure of PM
***************

The :code:`PipekMezey` class takes the output of a Hartree-Fock calculation as
its input and mirrors the interface of :code:`FosterBoys`.

.. code-block:: python

    from pyqint import Molecule, HF, PipekMezey, FosterBoys, PopulationAnalysis

    d = 1.145414
    mol = Molecule()
    mol.add_atom('C', 0.0, 0.0, -d/2, unit='angstrom')
    mol.add_atom('O', 0.0, 0.0,  d/2, unit='angstrom')
    res = HF(mol, 'sto3g').rhf()

    res_pm = PipekMezey(res, frozen_core=True, seed=0).run(nr_runners=3)
    res_fb = FosterBoys(res, seed=0).run(nr_runners=3)

    for name, r in (('Pipek-Mezey', res_pm), ('Foster-Boys', res_fb)):
        mobi = PopulationAnalysis(r).mobi(0, 1)
        print(name, r['orbe'][:7], mobi[:7], mobi[:7].sum())

The Pipek-Mezey orbitals comprise a :math:`\sigma` bond and two degenerate
:math:`\pi` bonds, whereas the Foster-Boys orbitals comprise three degenerate
bent bonds. The sum of the bond indices over the occupied orbitals is the same.

The output dictionary contains the same keys as the one of :code:`FosterBoys`,
except that :code:`r2start` and :code:`r2final` are replaced by
:code:`pmstart` and :code:`pmfinal`, the initial and final values of the
Pipek-Mezey functional, and :code:`ncore`, the number of frozen core
orbitals. UHF results are handled as for :code:`FosterBoys`,
localizing the :math:`\alpha` and :math:`\beta` orbitals independently.

.. [#pm] J. Pipek, P. G. Mezey, *A fast intrinsic localization procedure
   applicable for ab initio and semiempirical linear combination of atomic
   orbital wave functions*, J. Chem. Phys. **90**, 4916 (1989).
