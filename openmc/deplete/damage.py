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
           'damage_energy_from_endf', 'damage_energy_from_hdf5', 'get_dpa']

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

    # Damage energy per source particle of each nuclide [eV-b-cm]
    damage = {}
    for xs, flux in parts:
        flux = np.asarray(flux, dtype=float)
        for nuc, d in xs.items():
            d = np.asarray(d, dtype=float)
            if d.shape != flux.shape:
                raise ValueError(f'Damage energy of {nuc} with {d.size} '
                                 f'groups does not match {flux.size} fluxes.')
            damage[nuc] = damage.get(nuc, 0.0) + float(d @ flux)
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
