"""Gas (hydrogen and helium isotopes) in depleted materials.

Light nuclides produced by reactions enter the depletion as H1, H2, H3, He3
and He4 (``(n,a)``, ``(p,gas)He4``, ...) and decay with the chain (e.g. H3 to
He3), so the inventory of each step gives the accumulated gas, as the APPM
output of FISPACT-II. Ions of the beam that stop in the material (implanted)
are not produced by reactions; they can be added as a source term.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np

import openmc

__all__ = ['GAS_NUCLIDES', 'get_gas', 'get_gas_rate', 'stopped_fraction']

#: Light nuclides counted as gas
GAS_NUCLIDES = ('H1', 'H2', 'H3', 'He3', 'He4')


def _mat_id(mat):
    return str(mat.id) if isinstance(mat, openmc.Material) else str(mat)


def _implanted_atoms(results, implanted):
    """Implanted atoms at each time [atoms], by nuclide"""
    times = results.get_times('s')
    sources = np.array([float(np.atleast_1d(r.source_rate)[0])
                        for r in results])
    emitted = np.concatenate(([0.0], np.cumsum(sources[:-1] *
                                               np.diff(times))))
    return {nuc: per_source * emitted
            for nuc, per_source in (implanted or {}).items()}


def get_gas(results, mat, units: str = 'appm',
            implanted: Mapping[str, float] | None = None):
    """Gas in a depleted material over time

    Parameters
    ----------
    results : openmc.deplete.Results
        Depletion results
    mat : openmc.Material or str
        Material or material id
    units : {'appm', 'atoms', 'atom/cm3'}
        appm: atoms per million atoms of the material (as FISPACT-II)
    implanted : dict, optional
        Atoms of each gas nuclide added to the material per source particle,
        e.g. ``{'H1': 0.91}`` for beam protons that stop in it (see
        :func:`stopped_fraction`); they do not decay

    Returns
    -------
    times : numpy.ndarray
        Times of the depletion results [s]
    gas : dict of str to numpy.ndarray
        Amount of H1, H2, H3, He3 and He4 at each time, and the totals 'H'
        and 'He'

    """
    openmc.checkvalue.check_value('units', units,
                                  {'appm', 'atoms', 'atom/cm3'})
    mat_id = _mat_id(mat)
    times = results.get_times('s')
    volume = results[0].volume[mat_id]
    extra = _implanted_atoms(results, implanted)
    for nuc in extra:
        openmc.checkvalue.check_value('implanted nuclide', nuc, GAS_NUCLIDES)
    atoms = {nuc: np.zeros(len(results)) for nuc in GAS_NUCLIDES}
    total = np.zeros(len(results))
    for k, step in enumerate(results):
        dens = step.get_material(mat_id).get_nuclide_atom_densities()
        total[k] = sum(dens.values()) * 1e24 * volume
        for nuc in GAS_NUCLIDES:
            atoms[nuc][k] = dens.get(nuc, 0.0) * 1e24 * volume
    for nuc, v in extra.items():
        atoms[nuc] += v
        total += v
    atoms['H'] = atoms['H1'] + atoms['H2'] + atoms['H3']
    atoms['He'] = atoms['He3'] + atoms['He4']
    if units == 'appm':
        scale = 1e6 / total
    elif units == 'atom/cm3':
        scale = 1.0 / volume
    else:
        scale = 1.0
    return times, {nuc: v * scale for nuc, v in atoms.items()}


def get_gas_rate(results, mat, units: str = 'appm/s',
                 implanted: Mapping[str, float] | None = None):
    """Gas production rate in each depletion step

    The rate is the change of the gas inventory over each step, so that it
    includes production by reactions, decay (e.g. alpha decay, H3 to He3)
    and the implanted ions.

    Parameters
    ----------
    results : openmc.deplete.Results
        Depletion results
    mat : openmc.Material or str
        Material or material id
    units : {'appm/s', 'atoms/s'}
        appm/s relative to the atoms of the material at the start of the step
    implanted : dict, optional
        See :func:`get_gas`

    Returns
    -------
    times : numpy.ndarray
        Start of each step [s]
    rates : dict of str to numpy.ndarray
        Production rate of each gas nuclide and of 'H' and 'He' in each step

    """
    openmc.checkvalue.check_value('units', units, {'appm/s', 'atoms/s'})
    times, atoms = get_gas(results, mat, 'atoms', implanted)
    dt = np.diff(times)
    rates = {nuc: np.diff(v) / dt for nuc, v in atoms.items()}
    if units == 'appm/s':
        mat_id = _mat_id(mat)
        volume = results[0].volume[mat_id]
        total = np.array([
            sum(step.get_material(mat_id).get_nuclide_atom_densities()
                .values()) * 1e24 * volume for step in results[:-1]])
        rates = {nuc: v * 1e6 / total for nuc, v in rates.items()}
    return times[:-1], rates


def stopped_fraction(material: openmc.Material, data, edges: Sequence[float],
                     flux, leakage: float = 0.0) -> float:
    """Fraction of the source ions that stop in a material

    Source ions either stop, react (reactions that change the target) or
    leave the material. The reactions per source particle are the removal
    cross sections of the projectile collapsed with its flux:

    .. math::

        f = 1 - \\sum_i n_i \\sum_g \\sigma^{rem}_{i,g} \\phi_g - L

    Parameters
    ----------
    material : openmc.Material
        Material
    data : iterable of openmc.deplete.ChargedActivationData
        Reaction data of the projectile for the nuclides of the material
    edges : Sequence[float]
        Group boundaries of the flux [eV]
    flux : numpy.ndarray
        Track length of the projectile in the material per source particle
        in each group [cm]
    leakage : float
        Fraction of the source ions that leave the material

    Returns
    -------
    float
        Stopped ions per source ion

    """
    dens = material.get_nuclide_atom_densities()
    flux = np.asarray(flux, dtype=float)
    reacted = sum(dens.get(d.target, 0.0) * float(d.group_removal(edges)
                                                   @ flux) for d in data)
    return 1.0 - reacted - leakage
