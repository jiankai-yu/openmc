"""Activation by light charged particles (p, d, t, 3He, alpha).

Residual-nucleus production cross sections are read from ENDF-6
charged-particle evaluations (MF3 cross sections with the residual and light
particle yields of MF6). They enter the depletion chain as channels
``(p,x)Re184`` from a target to a residual nucleus, and light particle (gas)
production as channels ``(p,gas)He4`` that leave the target unchanged and
only produce the light nuclide. Group cross sections of these channels are
combined with the neutron cross sections into one multigroup
:class:`~openmc.deplete.MicroXS`, with the charged-particle groups after the
neutron groups, so that :class:`~openmc.deplete.IndependentOperator` can
deplete with neutron and charged-particle fluxes together.

Neutron evaluations with residual production data (e.g. the TENDL group
files of FISPACT-II, to 200 MeV and beyond) can be read the same way; their
channels ``(n,x)W183_m1`` replace the standard neutron reactions of the chain
for those targets. Alternatively, only the reactions that the standard
channels of the chain cannot represent can be read, e.g. ``mts=[5]`` for the
residuals and light particles of MT 5 in the MF6 data of evaluations such as
ENDF/B-VIII.0 Fe-56 (all channels above 20 MeV and the lumped ones below);
these complement the standard reactions.
"""

from __future__ import annotations

import io
import warnings
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np

import openmc.data
from openmc.data.endf import get_head_record, get_tab1_record
from openmc.data.reaction import _get_products

from .chain import Chain, _invalidate_chain_cache
from .microxs import MicroXS
from .nuclide import Nuclide

__all__ = ['ChargedActivationData', 'charged_reaction_name', 'gas_reaction_name',
           'add_charged_channels', 'charged_microxs', 'combine_microxs']

#: Symbols of the projectiles used in channel names
PROJECTILE_SYMBOL = {'neutron': 'n', 'proton': 'p', 'deuteron': 'd',
                     'triton': 't', 'helion': 'h', 'alpha': 'a'}
#: (Z, A) of the projectiles
PROJECTILE_ZA = {'neutron': (0, 1), 'proton': (1, 1), 'deuteron': (1, 2),
                 'triton': (1, 3), 'helion': (2, 3), 'alpha': (2, 4)}
#: Light nuclides whose production is counted as gas production
LIGHT_NUCLIDES = ('H1', 'H2', 'H3', 'He3', 'He4')
_LIGHT_ZA = {'H1': (1, 1), 'H2': (1, 2), 'H3': (1, 3), 'He3': (2, 3),
             'He4': (2, 4)}
_NOT_NUCLIDES = ('neutron', 'photon', 'electron', 'positron')

# Particles emitted by the reactions of ENDF-6 (n, p, d, t, h = 3He, a = 4He)
_MT_PARTICLES = {
    4: 'n', 11: '2n d', 16: '2n', 17: '3n', 22: 'n a', 23: 'n 3a',
    24: '2n a', 25: '3n a', 28: 'n p', 29: 'n 2a', 30: '2n 2a', 32: 'n d',
    33: 'n t', 34: 'n h', 35: 'n d 2a', 36: 'n t 2a', 37: '4n', 41: '2n p',
    42: '3n p', 44: 'n 2p', 45: 'n p a', 102: '', 103: 'p', 104: 'd',
    105: 't', 106: 'h', 107: 'a', 108: '2a', 109: '3a', 111: '2p',
    112: 'p a', 113: 't 2a', 114: 'd 2a', 115: 'p d', 116: 'p t',
    117: 'd a', 152: '5n', 153: '6n', 154: '2n t', 155: 't a', 156: '4n p',
    157: '3n d', 158: 'n d a', 159: '2n p a', 160: '7n', 161: '8n',
    162: '5n p', 163: '6n p', 164: '7n p', 165: '4n a', 166: '5n a',
    167: '6n a', 168: '7n a', 169: '4n d', 170: '5n d', 171: '6n d',
    172: '3n t', 173: '4n t', 174: '5n t', 175: '6n t', 176: '2n h',
    177: '3n h', 178: '4n h', 179: '3n 2p', 180: '3n 2a', 181: '3n p a',
    182: 'd t', 183: 'n p d', 184: 'n p t', 185: 'n d t', 186: 'n p h',
    187: 'n d h', 188: 'n t h', 189: 'n t a', 190: '2n 2p', 191: 'p h',
    192: 'd h', 193: 'h a', 194: '4n 2p', 195: '4n 2a', 196: '4n p a',
    197: '3p', 198: 'n 3p', 199: '3n 2p a', 200: '5n 2p'}
_PARTICLE_ZA = {'n': (0, 1), 'p': (1, 1), 'd': (1, 2), 't': (1, 3),
                'h': (2, 3), 'a': (2, 4)}
_PARTICLE_LIGHT = {'p': 'H1', 'd': 'H2', 't': 'H3', 'h': 'He3', 'a': 'He4'}


def _emitted_particles(mt):
    """Particles emitted by reaction MT as {symbol: number}, or None"""
    for first, symbol in ((50, 'n'), (600, 'p'), (650, 'd'), (700, 't'),
                          (750, 'h'), (800, 'a')):
        if first <= mt < first + (42 if first == 50 else 50):
            return {symbol: 1}
    if mt not in _MT_PARTICLES:
        return None
    out = {}
    for item in _MT_PARTICLES[mt].split():
        number = int(item[:-1]) if len(item) > 1 else 1
        out[item[-1]] = out.get(item[-1], 0) + number
    return out


def _read_mf10(ev, mt):
    """Production cross sections of MF10: list of (ZA, LFS, Tabulated1D)"""
    fo = io.StringIO(ev.section[10, mt])
    n_states = get_head_record(fo)[4]
    states = []
    for _ in range(n_states):
        params, xs = get_tab1_record(fo)
        states.append((int(params[2]), int(params[3]), xs))
    return states


def _is_histogram(xs):
    return bool(np.all(np.asarray(xs.interpolation) == 1))


def _group_averager(energy, edges, interpolation='linear',
                    points_per_group=32):
    """Function averaging values on an energy grid over groups

    The values are weighted with a flux constant per unit lethargy;
    histogram data (constant from each energy to the next) are averaged
    exactly, linearly interpolated data on a logarithmic grid of
    points_per_group points per group.
    """
    energy = np.asarray(energy, dtype=float)
    edges = np.asarray(edges, dtype=float)
    lo = np.maximum(edges[:-1], 1e-5)
    hi = edges[1:]
    if interpolation == 'histogram':
        # Pieces between the group boundaries and the data energies, each
        # with a constant value
        inner = energy[(energy > lo[0]) & (energy < hi[-1])]
        points = np.union1d(np.concatenate((lo[:1], hi)), inner)
        left, right = points[:-1], points[1:]
        weight = np.log(right / left)
        group = np.searchsorted(hi, left, side='right')
        index = np.searchsorted(energy, left, side='right') - 1
        inside = (index >= 0) & (index < len(energy) - 1)
        index = np.clip(index, 0, None)
        norm = np.log(hi / lo)

        def average(values):
            piece = np.where(inside, values[index], 0.0) * weight
            return np.bincount(group, piece, minlength=len(lo)) / norm
    else:
        u = np.linspace(0.0, 1.0, points_per_group)
        E = np.exp(np.log(lo)[:, None] + np.log(hi / lo)[:, None] * u)
        # Rounding must not move the end points out of the group (and out
        # of the data, where the values are zero)
        E = np.clip(E, lo[:, None], hi[:, None])

        def average(values):
            sig = np.interp(E, energy, values, left=0.0, right=0.0)
            return np.trapezoid(sig, u, axis=1)
    return average


def charged_reaction_name(projectile: str, residual: str) -> str:
    """Name of the channel from a target to a residual nucleus"""
    return f'({PROJECTILE_SYMBOL[projectile]},x){residual}'


def gas_reaction_name(projectile: str, light: str) -> str:
    """Name of the channel producing a light nuclide"""
    return f'({PROJECTILE_SYMBOL[projectile]},gas){light}'


def _projectile_from_mass(mass):
    """Projectile name from its mass in neutron masses (ENDF AWI)"""
    masses = {'neutron': 1.0, 'proton': 0.99862, 'deuteron': 1.99626,
              'triton': 2.99014, 'helion': 2.98903, 'alpha': 3.96713}
    name = min(masses, key=lambda k: abs(masses[k] - mass))
    if abs(masses[name] - mass) > 0.01:
        raise ValueError(f'Projectile of mass {mass} is not a light ion.')
    return name


class ChargedActivationData:
    """Residual and light-particle production cross sections of one target
    for one charged projectile

    Parameters
    ----------
    projectile : str
        'proton', 'deuteron', 'triton', 'helion' or 'alpha'
    target : str
        Target nuclide, e.g. 'W184'
    energy : numpy.ndarray
        Incident energies in [eV]
    residuals : dict of str to numpy.ndarray
        Production cross section in [b] of each residual nucleus
    gases : dict of str to numpy.ndarray
        Production cross section in [b] of each light nuclide (H1 to He4),
        counting every emitted particle
    interpolation : {'linear', 'histogram'}
        Interpolation of the cross sections in energy; 'histogram' for group
        data, constant from each energy to the next

    """

    def __init__(self, projectile, target, energy, residuals, gases,
                 interpolation='linear'):
        self.projectile = projectile
        self.target = target
        self.energy = np.asarray(energy, dtype=float)
        self.residuals = residuals
        self.gases = gases
        self.interpolation = interpolation

    def __repr__(self):
        return (f'<ChargedActivationData {self.projectile} + {self.target}: '
                f'{len(self.residuals)} residuals, {len(self.gases)} gases, '
                f'{self.energy[0]*1e-6:.3g}-{self.energy[-1]*1e-6:.4g} MeV>')

    @property
    def nonelastic(self):
        """Sum of the residual production cross sections [b]"""
        return sum(self.residuals.values())

    @property
    def removal(self):
        """Cross section of the reactions that change the target [b], i.e.
        that remove the projectile (not inelastic scattering)"""
        return sum(v for k, v in self.residuals.items() if k != self.target)

    def group_removal(self, edges):
        """Group-averaged :attr:`removal` cross section [b]"""
        average = _group_averager(self.energy, edges, self.interpolation)
        return average(np.asarray(self.removal, dtype=float))

    @classmethod
    def from_endf(cls, filename, projectile=None, mts=None):
        """Read production cross sections from an ENDF-6 evaluation

        The products of a reaction are taken from MF6 (residuals and light
        particles with their yields) or MF10 (production cross section of
        each final state of the residuals, e.g. the TENDL group files of
        FISPACT-II); otherwise the residual and the light particles follow
        from the definition of the MT number. The excited MF10 final states
        of a residual in a reaction are ranked by their state number: the
        lowest is the first isomer (``_m1``), the next one the second
        (``_m2``).

        Parameters
        ----------
        filename : PathLike
            ENDF-6 file of a charged-particle sublibrary
        projectile : str, optional
            Incident particle; by default inferred from its mass
        mts : iterable of int, optional
            Reactions (MT numbers) to read; by default all of them. For
            example, ``[5]`` reads only the products of MT 5 of a neutron
            evaluation, whose other reactions are already standard channels
            of the chain.

        """
        selected = None if mts is None else set(mts)
        ev = openmc.data.Evaluation(filename)
        if projectile is None:
            projectile = _projectile_from_mass(ev.projectile['mass'])
        Z = ev.target['atomic_number']
        A = ev.target['mass_number']
        m = ev.target['isomeric_state']
        target = openmc.data.gnds_name(Z, A, m)
        zp, ap = PROJECTILE_ZA[projectile]

        mts = sorted(mt for mf, mt in ev.section if mf == 3)
        partial = {4: range(50, 92), 103: range(600, 650),
                   104: range(650, 700), 105: range(700, 750),
                   106: range(750, 800), 107: range(800, 850)}
        mf10 = {mt: _read_mf10(ev, mt) for mf, mt in ev.section if mf == 10}
        # A sum and its partial reactions: the partials are used, unless only
        # the sum has final-state (MF10) data
        skip = set()
        for total, parts in partial.items():
            present = [mt for mt in parts if mt in mts]
            if total in mts and present:
                skip.update(present if total in mf10 else [total])
        # Excited final states of each residual in each reaction; LFS is a
        # level number (TENDL partial reactions) or the isomer number (MT 5)
        levels = {}
        for mt, states in mf10.items():
            for za, lfs, _ in states:
                if lfs > 0:
                    levels.setdefault((mt, za), set()).add(lfs)
        light_za = {1000*z + a: name for name, (z, a) in _LIGHT_ZA.items()}

        channels = []  # (kind, name, xs, yield)
        for mt in mts:
            # Elastic, sums, fission, and gas production, heating and damage
            # (MT 201-599) are not reactions with a residual
            if mt in (1, 2, 3, 18) or 200 < mt < 600 or mt >= 850:
                continue
            if mt in skip or (selected is not None and mt not in selected):
                continue
            fo = io.StringIO(ev.section[3, mt])
            get_head_record(fo)
            _, xs = get_tab1_record(fo)
            if len(xs.x) == 0:
                continue
            emitted = _emitted_particles(mt)
            products = _get_products(ev, mt) if (6, mt) in ev.section else []
            heavy = [p for p in products if p.particle not in _NOT_NUCLIDES
                     and p.particle not in LIGHT_NUCLIDES]
            light = [p for p in products if p.particle in LIGHT_NUCLIDES]
            if heavy:
                for p in heavy:
                    channels.append(('res', p.particle, xs, p.yield_))
            elif mt in mf10:
                for za, lfs, xs10 in mf10[mt]:
                    if za in light_za:
                        channels.append(('gas', light_za[za], xs10, None))
                    elif za > 2004:
                        iso = 0 if lfs == 0 else \
                            sorted(levels[mt, za]).index(lfs) + 1
                        name = openmc.data.gnds_name(za // 1000, za % 1000,
                                                     iso)
                        channels.append(('res', name, xs10, None))
            else:
                # Residual from the definition of the MT number
                if emitted is None:
                    warnings.warn(f'{projectile} + {target}: MT {mt} has no '
                                  'residual product and is skipped.')
                    continue
                zr = Z + zp - sum(_PARTICLE_ZA[s][0]*k
                                  for s, k in emitted.items())
                ar = A + ap - sum(_PARTICLE_ZA[s][1]*k
                                  for s, k in emitted.items())
                if zr < 1 or ar < zr:
                    continue
                channels.append(('res', openmc.data.gnds_name(zr, ar), xs,
                                 None))
            # Light particles from the MT number, unless given as products
            # (MF6, or MF10 of MT 5). Inelastic scattering, which only
            # re-emits the projectile, produces no new light nuclide.
            inelastic = emitted == {PROJECTILE_SYMBOL[projectile]: 1}
            if not light and emitted and not inelastic and \
                    not (mt == 5 and mt in mf10):
                for s, k in emitted.items():
                    if s in _PARTICLE_LIGHT:
                        channels.append(('gas', _PARTICLE_LIGHT[s], xs, k))
            for p in light:
                channels.append(('gas', p.particle, xs, p.yield_))

        # Common energy grid
        grids = [xs.x for _, _, xs, _ in channels]
        grids += [y.x for _, _, _, y in channels if hasattr(y, 'x')]
        energy = np.unique(np.concatenate(grids)) if grids else np.zeros(0)
        histogram = bool(channels) and all(
            _is_histogram(xs) and not hasattr(y, 'x')
            for _, _, xs, y in channels)
        residuals, gases = {}, {}
        for kind, name, xs, y in channels:
            values = xs(energy)
            values[(energy < xs.x[0]) | (energy > xs.x[-1])] = 0.0
            if histogram:
                # The last value of a histogram table holds for no energy
                values[energy >= xs.x[-1]] = 0.0
            if y is not None:
                values = values * (y(energy) if callable(y) else y)
            store = residuals if kind == 'res' else gases
            store[name] = store.get(name, 0.0) + values
        return cls(projectile, target, energy, residuals, gases,
                   'histogram' if histogram else 'linear')

    def group_xs(self, edges, points_per_group=32):
        """Group-averaged production cross sections

        The cross sections are averaged over each group with a flux constant
        per unit lethargy; histogram data are averaged exactly.

        Parameters
        ----------
        edges : Sequence[float]
            Group boundaries in [eV], increasing
        points_per_group : int
            Points per group of the logarithmic integration grid of linearly
            interpolated data

        Returns
        -------
        dict of str to numpy.ndarray
            Group cross sections [b] of each channel, keyed by channel name

        """
        average = _group_averager(self.energy, edges, self.interpolation,
                                  points_per_group)
        out = {}
        for kind, table in (('res', self.residuals), ('gas', self.gases)):
            for name, values in table.items():
                avg = average(values)
                if kind == 'res':
                    key = charged_reaction_name(self.projectile, name)
                else:
                    key = gas_reaction_name(self.projectile, name)
                out[key] = avg
        return out


def add_charged_channels(chain: Chain, data: Iterable[ChargedActivationData],
                         min_xs: float = 1e-6) -> dict:
    """Add charged-particle production channels to a depletion chain

    Isomers missing from the chain are produced in their ground state, and
    other residuals missing from the chain are added as stable nuclides.

    Parameters
    ----------
    chain : openmc.deplete.Chain
        Chain to modify, e.g. one built from ENDF decay data
    data : iterable of ChargedActivationData
        Production cross sections of the targets
    min_xs : float
        Channels whose cross section never exceeds this value [b] are left
        out

    Returns
    -------
    dict
        Residuals added as stable nuclides because the chain had no decay
        data, with the targets that produce them

    """
    _invalidate_chain_cache(chain)
    added = {}

    def ensure(name):
        if name not in chain:
            chain.add_nuclide(Nuclide(name))
            return True
        return False

    for d in data:
        if d.target not in chain:
            warnings.warn(f'{d.target} is not in the chain; its '
                          f'{d.projectile} reactions are not added.')
            continue
        nuc = chain[d.target]
        existing = {rx.type for rx in nuc.reactions}
        for name, values in d.residuals.items():
            if values.max() <= min_xs:
                continue
            product = name
            if name not in chain and '_m' in name:
                ground = name.split('_m')[0]
                if ground in chain:
                    product = ground
            if ensure(product):
                added.setdefault(product, []).append(d.target)
            rx = charged_reaction_name(d.projectile, name)
            if rx not in existing:
                nuc.add_reaction(rx, product, 0.0, 1.0)
        for name, values in d.gases.items():
            if values.max() <= min_xs:
                continue
            ensure(name)
            rx = gas_reaction_name(d.projectile, name)
            if rx not in existing:
                # The target is unchanged; the reaction only produces the
                # light nuclide (see openmc.deplete.chain.reaction_secondaries)
                nuc.add_reaction(rx, d.target, 0.0, 1.0)
        for rx in nuc.reactions:
            if rx.type not in chain.reactions:
                chain.reactions.append(rx.type)
    if added:
        warnings.warn(f'{len(added)} residual nuclides have no decay data in '
                      'the chain and were added as stable: '
                      + ', '.join(sorted(added)[:20]))
    return added


def charged_microxs(data: Iterable[ChargedActivationData],
                    edges: Sequence[float]) -> MicroXS:
    """Multigroup microscopic cross sections of the charged-particle channels

    Parameters
    ----------
    data : iterable of ChargedActivationData
        Production cross sections
    edges : Sequence[float]
        Group boundaries in [eV] of the charged-particle flux

    Returns
    -------
    openmc.deplete.MicroXS
        Cross sections [b] with shape (nuclides, reactions, groups)

    """
    group = {}
    for d in data:
        for rx, xs in d.group_xs(edges).items():
            group[(d.target, rx)] = group.get((d.target, rx), 0.0) + xs
    nuclides = sorted({k[0] for k in group})
    reactions = sorted({k[1] for k in group})
    arr = np.zeros((len(nuclides), len(reactions), len(edges) - 1))
    i_nuc = {n: i for i, n in enumerate(nuclides)}
    i_rx = {r: i for i, r in enumerate(reactions)}
    for (nuc, rx), xs in group.items():
        arr[i_nuc[nuc], i_rx[rx]] = xs
    return MicroXS(arr, nuclides, reactions)


def combine_microxs(parts):
    """Combine cross sections and fluxes of several particle types

    The groups of the parts are placed one after the other, so that the
    reaction rate sum over groups includes all particle types.

    Parameters
    ----------
    parts : sequence of (MicroXS, numpy.ndarray)
        Cross sections and the matching group fluxes [particle-cm/src] of
        each particle type

    Returns
    -------
    openmc.deplete.MicroXS
        Combined cross sections
    numpy.ndarray
        Combined flux

    """
    nuclides = sorted({n for micro, _ in parts for n in micro.nuclides})
    reactions = []
    for micro, _ in parts:
        reactions += [r for r in micro.reactions if r not in reactions]
    sizes = [micro.data.shape[2] for micro, _ in parts]
    arr = np.zeros((len(nuclides), len(reactions), sum(sizes)))
    i_nuc = {n: i for i, n in enumerate(nuclides)}
    i_rx = {r: i for i, r in enumerate(reactions)}
    start = 0
    fluxes = []
    for (micro, flux), size in zip(parts, sizes):
        flux = np.atleast_1d(np.asarray(flux, dtype=float))
        if flux.size != size:
            raise ValueError(f'Flux with {flux.size} groups does not match '
                             f'cross sections with {size} groups.')
        for n in micro.nuclides:
            for r in micro.reactions:
                arr[i_nuc[n], i_rx[r], start:start + size] = \
                    micro.data[micro._index_nuc[n], micro._index_rx[r]]
        fluxes.append(flux)
        start += size
    return MicroXS(arr, nuclides, reactions), np.concatenate(fluxes)
