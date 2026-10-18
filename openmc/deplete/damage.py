"""Radiation damage (displacements per atom) of depleted materials.

The displacement rate follows the NRT model as in FISPACT-II: the damage
energy cross sections (ENDF MT 444, in eV-b) of every nuclide are collapsed
with the group fluxes of the transport, and

.. math::

    \\dot{D} = \\frac{\\eta}{N} \\sum_i N_i
               \\frac{\\sum_g d_{i,g} \\phi_g}{2 E_d(Z_i)}

with :math:`\\eta = 0.8`, the displacement energy :math:`E_d` of the element
and :math:`N_i` the atoms of each nuclide at the time of evaluation, i.e.
after transmutation. Damage energy cross sections can be read from ENDF-6
files (e.g. the TENDL group files of FISPACT-II) or from the HDF5 neutron
data of OpenMC.

Light ions (p, d, t, 3He, alpha) displace atoms mainly by Coulomb
scattering on the nuclei of the material. Their displacement cross section
is computed from the screened Coulomb cross section (Lindhard scattering
function with the Thomas-Fermi fit of Winterbon, relativistic kinematics),
the Robinson partition of the recoil energy and the NRT displacement
function, including its plateau of one displacement between E_d and
2 E_d / eta.
"""

from __future__ import annotations

import io
import warnings
from collections.abc import Iterable, Mapping, Sequence

import numpy as np

import openmc
import openmc.data
from openmc.checkvalue import PathLike
from openmc.data.endf import get_head_record, get_tab1_record
from .activation import _group_averager, _is_histogram

__all__ = ['DISPLACEMENT_ENERGY', 'displacement_energy',
           'damage_energy_from_endf', 'damage_energy_from_hdf5',
           'coulomb_displacement_xs', 'coulomb_damage_xs',
           'recoil_damage_from_endf', 'dpa_per_source',
           'get_dpa']

#: Displacement energies [eV] of FISPACT-II (user manual, table 11); other
#: elements use DEFAULT_DISPLACEMENT_ENERGY
DISPLACEMENT_ENERGY = {
    'Be': 31.0, 'C': 31.0, 'Mg': 25.0, 'Al': 27.0, 'Si': 25.0, 'Ca': 40.0,
    'Ti': 40.0, 'V': 40.0, 'Cr': 40.0, 'Mn': 40.0, 'Fe': 40.0, 'Co': 40.0,
    'Ni': 40.0, 'Cu': 40.0, 'Zr': 40.0, 'Nb': 40.0, 'Mo': 60.0, 'Ag': 60.0,
    'Ta': 90.0, 'W': 55.0, 'Au': 30.0, 'Pb': 25.0}
DEFAULT_DISPLACEMENT_ENERGY = 25.0
#: Fraction of the NRT displacements that survive
NRT_EFFICIENCY = 0.8
_SECONDS_PER_JULIAN_YEAR = 365.25 * 24 * 60 * 60


def displacement_energy(nuclide: str,
                        values: float | Mapping[str, float] | None = None
                        ) -> float:
    """Displacement energy [eV] of the element of a nuclide

    Parameters
    ----------
    nuclide : str
        Nuclide name, e.g. 'W184'
    values : float or dict, optional
        One energy for all elements, or energies by element symbol that
        replace those of :data:`DISPLACEMENT_ENERGY`

    """
    if isinstance(values, (int, float)):
        return float(values)
    element = openmc.data.ATOMIC_SYMBOL[openmc.data.zam(nuclide)[0]]
    if values is not None and element in values:
        return float(values[element])
    return DISPLACEMENT_ENERGY.get(element, DEFAULT_DISPLACEMENT_ENERGY)


def damage_energy_from_endf(filenames: Iterable[PathLike],
                            edges: Sequence[float]) -> dict[str, np.ndarray]:
    """Group damage energy cross sections from ENDF-6 files (MF3, MT 444)

    The cross sections are averaged over each group with a flux constant
    per unit lethargy; histogram (group) data are averaged exactly.

    Parameters
    ----------
    filenames : iterable of PathLike
        ENDF-6 evaluations, e.g. the TENDL gxs files of FISPACT-II
    edges : Sequence[float]
        Group boundaries in [eV], increasing

    Returns
    -------
    dict of str to numpy.ndarray
        Damage energy cross section [eV-b] in each group, by nuclide.
        Files without MT 444 are left out.

    """
    out = {}
    for filename in filenames:
        ev = openmc.data.Evaluation(filename)
        t = ev.target
        name = openmc.data.gnds_name(t['atomic_number'], t['mass_number'],
                                     t['isomeric_state'])
        if (3, 444) not in ev.section:
            warnings.warn(f'{filename} has no damage energy (MT 444).')
            continue
        fo = io.StringIO(ev.section[3, 444])
        get_head_record(fo)
        _, xs = get_tab1_record(fo)
        interpolation = 'histogram' if _is_histogram(xs) else 'linear'
        average = _group_averager(xs.x, edges, interpolation)
        out[name] = average(np.asarray(xs.y, dtype=float))
    return out


def damage_energy_from_hdf5(nuclides: Iterable[str], edges: Sequence[float],
                            cross_sections: PathLike | None = None,
                            temperature: str | None = None
                            ) -> dict[str, np.ndarray]:
    """Group damage energy cross sections from OpenMC neutron data (MT 444)

    Parameters
    ----------
    nuclides : iterable of str
        Nuclide names
    edges : Sequence[float]
        Group boundaries in [eV], increasing
    cross_sections : PathLike, optional
        cross_sections.xml; by default openmc.config['cross_sections']
    temperature : str, optional
        Temperature of the data, e.g. '294K'; by default the lowest one

    Returns
    -------
    dict of str to numpy.ndarray
        Damage energy cross section [eV-b] in each group, by nuclide.
        Nuclides without data or without MT 444 are left out.

    """
    path = cross_sections or openmc.config.get('cross_sections')
    if path is None:
        raise openmc.exceptions.DataError(
            'A cross_sections.xml must be given or set in '
            "openmc.config['cross_sections'].")
    library = openmc.data.DataLibrary.from_xml(path)
    out = {}
    for nuc in nuclides:
        entry = library.get_by_material(nuc)
        if entry is None:
            continue
        data = openmc.data.IncidentNeutron.from_hdf5(entry['path'])
        if 444 not in data.reactions:
            warnings.warn(f'{nuc} has no damage energy (MT 444).')
            continue
        temps = sorted(data.temperatures, key=lambda s: float(s[:-1]))
        T = temperature if temperature is not None else temps[0]
        xs = data.reactions[444].xs[T]
        average = _group_averager(xs.x, edges)
        out[nuc] = average(np.asarray(xs.y, dtype=float))
    return out


# Light ions: charge and mass [amu] of the nucleus
_IONS = {'proton': (1, 1.007276467), 'deuteron': (1, 2.013553213),
         'triton': (1, 3.015500716), 'helion': (2, 3.014932247),
         'alpha': (2, 4.001506180)}
_AMU_EV = 931.49410242e6
_E2 = 1.43996448e-7           # e^2 / (4 pi eps0) [eV cm]
_BOHR = 0.529177210903e-8     # [cm]
# Thomas-Fermi fit of the Lindhard scattering function (Winterbon)
_TF_LAMBDA, _TF_M, _TF_Q = 1.309, 1.0 / 3.0, 2.0 / 3.0


def _robinson(T, Z, A, Z_L=None, A_L=None):
    """Damage energy [eV] of a recoil (Z, A) of energy T [eV] in a lattice
    of atoms (Z_L, A_L), by default its own"""
    Z_L = Z if Z_L is None else Z_L
    A_L = A if A_L is None else A_L
    z23 = Z**(2 / 3) + Z_L**(2 / 3)
    e_l = 30.724 * Z * Z_L * np.sqrt(z23) * (A + A_L) / A_L
    k = 0.0793 * Z**(2 / 3) * Z_L**0.5 * (A + A_L)**1.5 / (
        z23**0.75 * A**1.5 * A_L**0.5)
    eps = T / e_l
    g = 3.4008 * eps**(1 / 6) + 0.40244 * eps**0.75 + eps
    return T / (1.0 + k * g)


def _nrt(t_dam, e_d, efficiency):
    """NRT displacements of a recoil with damage energy t_dam"""
    return np.where(t_dam < e_d, 0.0,
                    np.where(t_dam < 2 * e_d / efficiency, 1.0,
                             efficiency * t_dam / (2 * e_d)))


def coulomb_displacement_xs(particle: str, nuclide: str, energy,
                            efficiency: float = NRT_EFFICIENCY,
                            displacement_energies=None,
                            n_points: int = 300) -> np.ndarray:
    """Displacement cross section of a light ion by Coulomb scattering

    .. math::

        \\sigma_d(E) = \\int_{T_d}^{T_{max}} \\nu_{NRT}(T_{dam}(T))
                       \\frac{d\\sigma}{dT} dT, \\quad
        \\frac{d\\sigma}{dT} = \\frac{2\\pi (Z_1 Z_2 e^2)^2}
        {M_2 c^2 \\beta^2 T^2}\\, 2 t^{1/2} f(t^{1/2})

    with :math:`t = a^2 M_2 c^2 \\beta^2 T / (8 (Z_1 Z_2 e^2)^2)`, the
    Lindhard screening length :math:`a`, the Thomas-Fermi scattering
    function :math:`f` (which reduces to Rutherford scattering for large
    :math:`t`), the Robinson damage energy :math:`T_{dam}` and the NRT
    function :math:`\\nu_{NRT}` (1 displacement between :math:`E_d` and
    :math:`2E_d/\\eta`).

    Parameters
    ----------
    particle : {'proton', 'deuteron', 'triton', 'helion', 'alpha'}
        Incident ion
    nuclide : str
        Target nuclide
    energy : numpy.ndarray
        Kinetic energies of the ion [eV]
    efficiency : float
        NRT efficiency :math:`\\eta`
    displacement_energies : float or dict, optional
        See :func:`displacement_energy`
    n_points : int
        Points of the logarithmic grid of recoil energies

    Returns
    -------
    numpy.ndarray
        Displacement cross section [b] (displacements per atom per unit
        fluence)

    """
    z1, m1 = _IONS[particle]
    z2, a2, _ = openmc.data.zam(nuclide)
    m1c2 = m1 * _AMU_EV
    m2c2 = openmc.data.atomic_mass(nuclide) * _AMU_EV
    e_d = displacement_energy(nuclide, displacement_energies)
    a_mass = openmc.data.atomic_mass(nuclide)
    k2 = (z1 * z2 * _E2)**2
    screen = 0.8853 * _BOHR / np.sqrt(z1**(2 / 3) + z2**(2 / 3))

    # Lowest recoil energy with T_dam = E_d
    lo, hi = e_d, 100.0 * e_d
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if _robinson(mid, z2, a_mass) < e_d:
            lo = mid
        else:
            hi = mid
    t_min = hi

    energy = np.atleast_1d(np.asarray(energy, dtype=float))
    out = np.zeros_like(energy)
    for i, E in enumerate(energy):
        gamma = 1.0 + E / m1c2
        beta2 = 1.0 - 1.0 / gamma**2
        pc2 = E * (E + 2.0 * m1c2)
        t_max = 2.0 * m2c2 * pc2 / (m1c2**2 + m2c2**2
                                    + 2.0 * m2c2 * (E + m1c2))
        if t_max <= t_min:
            continue
        T = np.geomspace(t_min, t_max, n_points)
        t = screen**2 * m2c2 * beta2 * T / (8.0 * k2)
        f = _TF_LAMBDA * t**(0.5 - _TF_M) * (
            1.0 + (2.0 * _TF_LAMBDA * t**(1.0 - _TF_M))**_TF_Q)**(-1 / _TF_Q)
        dsig = 2.0 * np.pi * k2 / (m2c2 * beta2 * T**2) * 2.0 * np.sqrt(t) * f
        nu = _nrt(_robinson(T, z2, a_mass), e_d, efficiency)
        # integrate in ln T
        out[i] = np.trapezoid(nu * dsig * T, np.log(T)) * 1e24
    return out


def coulomb_damage_xs(particle: str, nuclides: Iterable[str],
                      edges: Sequence[float],
                      efficiency: float = NRT_EFFICIENCY,
                      displacement_energies=None,
                      points_per_decade: int = 40) -> dict[str, np.ndarray]:
    """Group damage cross sections of a light ion by Coulomb scattering

    The displacement cross sections of :func:`coulomb_displacement_xs` are
    returned as an equivalent damage energy cross section
    :math:`2 E_d \\sigma_d / \\eta` [eV-b], so that they can be combined
    with neutron damage energies in :func:`get_dpa`; use the same
    efficiency and displacement energies there.

    Parameters
    ----------
    particle : {'proton', 'deuteron', 'triton', 'helion', 'alpha'}
        Incident ion
    nuclides : iterable of str
        Target nuclides
    edges : Sequence[float]
        Group boundaries in [eV], increasing
    efficiency : float
        NRT efficiency
    displacement_energies : float or dict, optional
        See :func:`displacement_energy`
    points_per_decade : int
        Energy points per decade for the group averages

    Returns
    -------
    dict of str to numpy.ndarray
        Equivalent damage energy cross section [eV-b] in each group, by
        nuclide

    """
    edges = np.asarray(edges, dtype=float)
    lo = max(edges[0], 1e3)
    n = int(np.ceil(np.log10(edges[-1] / lo) * points_per_decade)) + 1
    energy = np.geomspace(lo, edges[-1], n)
    average = _group_averager(energy, edges)
    out = {}
    for nuc in nuclides:
        sigma = coulomb_displacement_xs(particle, nuc, energy, efficiency,
                                        displacement_energies)
        e_d = displacement_energy(nuc, displacement_energies)
        out[nuc] = average(sigma) * 2.0 * e_d / efficiency
    return out


def recoil_damage_from_endf(filenames: Iterable[PathLike],
                            edges: Sequence[float],
                            efficiency: float = NRT_EFFICIENCY,
                            displacement_energies=None,
                            sub_points: int = 16) -> dict[str, np.ndarray]:
    """Damage of the heavy recoils of nuclear reactions of light ions

    For each reaction with energy distributions of its heavy residuals
    (MF6, e.g. MT 5 of the ENDF/B-VIII.0 proton sublibrary), the NRT
    displacements of the recoils (Robinson damage energy of the residual in
    the lattice of the target) are averaged over their energy distribution
    and summed with the production cross sections. Light products (n, p, d,
    t, 3He, alpha) are transported and counted with their own fluxes.

    The result is an equivalent damage energy cross section
    :math:`2 E_d \\sigma_d / \\eta` [eV-b], as for
    :func:`coulomb_damage_xs`; use the same efficiency and displacement
    energies in :func:`get_dpa` or :func:`dpa_per_source`.

    Parameters
    ----------
    filenames : iterable of PathLike
        ENDF-6 evaluations of an incident light ion
    edges : Sequence[float]
        Group boundaries in [eV], increasing
    efficiency : float
        NRT efficiency
    displacement_energies : float or dict, optional
        See :func:`displacement_energy`
    sub_points : int
        Points per bin of the recoil energy distributions

    Returns
    -------
    dict of str to numpy.ndarray
        Equivalent damage energy cross section [eV-b] in each group, by
        target nuclide

    """
    from openmc.data.reaction import _get_products
    from .activation import LIGHT_NUCLIDES, _NOT_NUCLIDES
    out = {}
    for filename in filenames:
        ev = openmc.data.Evaluation(filename)
        t = ev.target
        z_l, a_l = t['atomic_number'], t['mass']
        target = openmc.data.gnds_name(z_l, t['mass_number'],
                                       t['isomeric_state'])
        e_d = displacement_energy(target, displacement_energies)
        terms = []
        for mf, mt in sorted(ev.section):
            if mf != 6 or (3, mt) not in ev.section or mt == 2:
                continue
            lct = get_head_record(io.StringIO(ev.section[6, mt]))[3]
            if lct == 2:
                warnings.warn(f'{filename} MT {mt}: recoils in the CM frame '
                              'are not supported and are skipped.')
                continue
            fo = io.StringIO(ev.section[3, mt])
            get_head_record(fo)
            _, xs = get_tab1_record(fo)
            for p in _get_products(ev, mt):
                if p.particle in _NOT_NUCLIDES or \
                        p.particle in LIGHT_NUCLIDES or not p.distribution:
                    continue
                dist = p.distribution[0]
                if not hasattr(dist, 'energy_out'):
                    continue
                z_r, a_r, _ = openmc.data.zam(p.particle)
                try:
                    m_r = openmc.data.atomic_mass(
                        openmc.data.gnds_name(z_r, a_r))
                except (KeyError, ValueError):
                    m_r = float(a_r)
                mean_nu = []
                for eo in dist.energy_out:
                    x = np.asarray(eo.x, dtype=float)
                    pdf = np.asarray(eo.p, dtype=float)
                    if len(x) < 2:
                        mean_nu.append(0.0)
                        continue
                    # sub-points of each bin, evaluated at their centers
                    u = (np.arange(sub_points) + 0.5) / sub_points
                    T = x[:-1, None] + np.diff(x)[:, None] * u
                    if eo.interpolation == 'histogram':
                        w = np.repeat(pdf[:-1, None], sub_points, axis=1)
                    else:
                        w = pdf[:-1, None] + np.diff(pdf)[:, None] * u
                    w = w * np.diff(x)[:, None] / sub_points
                    nu = _nrt(_robinson(T, z_r, m_r, z_l, a_l), e_d,
                              efficiency)
                    norm = w.sum()
                    mean_nu.append(float((nu * w).sum() / norm)
                                   if norm > 0 else 0.0)
                terms.append((xs, p.yield_, np.asarray(dist.energy),
                              np.array(mean_nu)))
        if not terms:
            continue
        energy = np.unique(np.concatenate([x.x for x, _, _, _ in terms]))
        sigma = np.zeros_like(energy)
        for xs, y, e_dist, nu in terms:
            v = xs(energy) * y(energy) * np.interp(energy, e_dist, nu,
                                                   left=0.0, right=0.0)
            v[(energy < xs.x[0]) | (energy > xs.x[-1])] = 0.0
            sigma += v
        average = _group_averager(energy, edges)
        out[target] = average(sigma) * 2.0 * e_d / efficiency
    return out


def _damage_per_source(parts):
    """Damage energy per source particle of each nuclide [eV-b-cm]"""
    damage = {}
    for xs, flux in parts:
        flux = np.asarray(flux, dtype=float)
        for nuc, d in xs.items():
            d = np.asarray(d, dtype=float)
            if d.shape != flux.shape:
                raise ValueError(f'Damage energy of {nuc} with {d.size} '
                                 f'groups does not match {flux.size} fluxes.')
            damage[nuc] = damage.get(nuc, 0.0) + float(d @ flux)
    return damage


def dpa_per_source(material: openmc.Material, parts,
                   efficiency: float = NRT_EFFICIENCY,
                   displacement_energies=None, volume: float | None = None,
                   by_nuclide: bool = False):
    """Displacements per atom of a material per source particle

    Parameters
    ----------
    material : openmc.Material
        Material, with its volume
    parts : sequence of (dict, numpy.ndarray)
        For each particle type, group damage energy cross sections [eV-b] by
        nuclide and the group fluxes in the material [particle-cm per source
        particle]
    efficiency : float
        NRT efficiency
    displacement_energies : float or dict, optional
        See :func:`displacement_energy`
    volume : float, optional
        Volume [cm3]; by default the volume of the material
    by_nuclide : bool
        Return the DPA of each nuclide

    Returns
    -------
    float or dict
        DPA per source particle

    """
    volume = material.volume if volume is None else volume
    if volume is None:
        raise ValueError('The volume of the material is needed.')
    damage = _damage_per_source(parts)
    dens = material.get_nuclide_atom_densities()
    atoms = sum(dens.values()) * 1e24 * volume
    out = {nuc: dens[nuc] * d * efficiency / (2.0 * displacement_energy(
        nuc, displacement_energies)) / atoms
        for nuc, d in damage.items() if nuc in dens}
    return out if by_nuclide else sum(out.values())


def get_dpa(results, mat, parts, efficiency: float = NRT_EFFICIENCY,
            displacement_energies: float | Mapping[str, float] | None = None,
            rate_units: str = '1/s', by_nuclide: bool = False):
    """Displacements per atom of a depleted material over time

    Parameters
    ----------
    results : openmc.deplete.Results
        Depletion results
    mat : openmc.Material or str
        Material or material id
    parts : sequence of (dict, numpy.ndarray)
        For each particle type, the group damage energy cross sections
        [eV-b] by nuclide and the group fluxes in the material, as cell
        track-length tallies [particle-cm per source particle]
    efficiency : float
        Fraction of the NRT displacements that survive
    displacement_energies : float or dict, optional
        Displacement energy [eV] for all elements, or by element symbol in
        place of :data:`DISPLACEMENT_ENERGY`
    rate_units : {'1/s', '1/a'}
        Units of the DPA rate: per second or per Julian year (as FISPACT-II)
    by_nuclide : bool
        Also return the DPA rate of each nuclide

    Returns
    -------
    times : numpy.ndarray
        Times of the depletion results [s]
    rate : numpy.ndarray
        DPA rate at each time, with the composition at that time and the
        source rate of the step that starts there
    dpa : numpy.ndarray
        Accumulated displacements per atom at each time
    rate_by_nuclide : list of dict
        Only if by_nuclide: DPA rate of each nuclide at each time

    """
    openmc.checkvalue.check_value('rate_units', rate_units, {'1/s', '1/a'})
    mat_id = str(mat.id) if isinstance(mat, openmc.Material) else str(mat)

    damage = _damage_per_source(parts)
    factor = {nuc: efficiency / (2.0 * displacement_energy(
        nuc, displacement_energies)) for nuc in damage}

    times = results.get_times('s')
    volume = results[0].volume[mat_id]
    sources = np.array([float(np.atleast_1d(r.source_rate)[0])
                        for r in results])
    # Displacements per atom per source particle at each time
    specific = np.zeros(len(results))
    contributions = []
    for k, step in enumerate(results):
        dens = step.get_material(mat_id).get_nuclide_atom_densities()
        atoms = sum(dens.values()) * 1e24 * volume
        contrib = {nuc: dens[nuc] * damage[nuc] * factor[nuc] / atoms
                   for nuc in damage if dens.get(nuc, 0.0) > 0.0}
        specific[k] = sum(contrib.values())
        contributions.append(contrib)

    rate = sources * specific
    dpa = np.zeros(len(results))
    for k in range(len(results) - 1):
        dpa[k + 1] = dpa[k] + sources[k] * 0.5 * (
            specific[k] + specific[k + 1]) * (times[k + 1] - times[k])

    scale = _SECONDS_PER_JULIAN_YEAR if rate_units == '1/a' else 1.0
    rate = rate * scale
    if by_nuclide:
        by_nuc = [{n: v * s * scale for n, v in c.items()}
                  for c, s in zip(contributions, sources)]
        return times, rate, dpa, by_nuc
    return times, rate, dpa
