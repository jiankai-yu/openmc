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
PROJECTILE_SYMBOL = {'proton': 'p', 'deuteron': 'd', 'triton': 't',
                     'helion': 'h', 'alpha': 'a'}
#: (Z, A) of the projectiles
PROJECTILE_ZA = {'proton': (1, 1), 'deuteron': (1, 2), 'triton': (1, 3),
                 'helion': (2, 3), 'alpha': (2, 4)}
#: Light nuclides whose production is counted as gas production
LIGHT_NUCLIDES = ('H1', 'H2', 'H3', 'He3', 'He4')
_LIGHT_ZA = {'H1': (1, 1), 'H2': (1, 2), 'H3': (1, 3), 'He3': (2, 3),
             'He4': (2, 4)}
_NOT_NUCLIDES = ('neutron', 'photon', 'electron', 'positron')

# Particle emitted in reaction ranges of ENDF-6, as (Z, A); MT 50-91 emit a
# neutron for any projectile
_MT_EMITTED = [(range(50, 92), (0, 1)), (range(600, 650), (1, 1)),
               (range(650, 700), (1, 2)), (range(700, 750), (1, 3)),
               (range(750, 800), (2, 3)), (range(800, 850), (2, 4)),
               ((102,), (0, 0)), ((4,), (0, 1)), ((103,), (1, 1)),
               ((104,), (1, 2)), ((105,), (1, 3)), ((106,), (2, 3)),
               ((107,), (2, 4)), ((16,), (0, 2)), ((17,), (0, 3)),
               ((28,), (1, 2)), ((22,), (2, 5))]


def charged_reaction_name(projectile: str, residual: str) -> str:
    """Name of the channel from a target to a residual nucleus"""
    return f'({PROJECTILE_SYMBOL[projectile]},x){residual}'


def gas_reaction_name(projectile: str, light: str) -> str:
    """Name of the channel producing a light nuclide"""
    return f'({PROJECTILE_SYMBOL[projectile]},gas){light}'


def _projectile_from_mass(mass):
    """Projectile name from its mass in neutron masses (ENDF AWI)"""
    masses = {'proton': 0.99862, 'deuteron': 1.99626, 'triton': 2.99014,
              'helion': 2.98903, 'alpha': 3.96713}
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

    """

    def __init__(self, projectile, target, energy, residuals, gases):
        self.projectile = projectile
        self.target = target
        self.energy = np.asarray(energy, dtype=float)
        self.residuals = residuals
        self.gases = gases

    def __repr__(self):
        return (f'<ChargedActivationData {self.projectile} + {self.target}: '
                f'{len(self.residuals)} residuals, {len(self.gases)} gases, '
                f'{self.energy[0]*1e-6:.3g}-{self.energy[-1]*1e-6:.4g} MeV>')

    @property
    def nonelastic(self):
        """Sum of the residual production cross sections [b]"""
        return sum(self.residuals.values())

    @classmethod
    def from_endf(cls, filename, projectile=None):
        """Read production cross sections from an ENDF-6 evaluation

        Parameters
        ----------
        filename : PathLike
            ENDF-6 file of a charged-particle sublibrary
        projectile : str, optional
            Incident particle; by default inferred from its mass

        """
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
        channels = []  # (kind, name, xs, yield)
        for mt in mts:
            # Elastic, sums and gas production are not separate reactions
            if mt in (1, 2, 3) or 200 < mt < 208 or mt >= 850:
                continue
            if mt in partial and any(p in mts for p in partial[mt]):
                continue
            fo = io.StringIO(ev.section[3, mt])
            get_head_record(fo)
            _, xs = get_tab1_record(fo)
            if len(xs.x) == 0:
                continue
            products = _get_products(ev, mt) if (6, mt) in ev.section else []
            heavy = [p for p in products if p.particle not in _NOT_NUCLIDES
                     and p.particle not in LIGHT_NUCLIDES]
            light = [p for p in products if p.particle in LIGHT_NUCLIDES]
            if heavy:
                for p in heavy:
                    channels.append(('res', p.particle, xs, p.yield_))
            else:
                # Residual from the definition of the MT number
                emitted = next((za for r, za in _MT_EMITTED if mt in r), None)
                if emitted is None:
                    warnings.warn(f'{projectile} + {target}: MT {mt} has no '
                                  'residual product and is skipped.')
                    continue
                zr, ar = Z + zp - emitted[0], A + ap - emitted[1]
                if zr < 1 or ar < zr:
                    continue
                name = openmc.data.gnds_name(zr, ar)
                channels.append(('res', name, xs, None))
                if not light and emitted in _LIGHT_ZA.values():
                    lname = next(k for k, v in _LIGHT_ZA.items()
                                 if v == emitted)
                    channels.append(('gas', lname, xs, None))
            for p in light:
                channels.append(('gas', p.particle, xs, p.yield_))

        # Common energy grid
        grids = [xs.x for _, _, xs, _ in channels]
        grids += [y.x for _, _, _, y in channels if hasattr(y, 'x')]
        energy = np.unique(np.concatenate(grids)) if grids else np.zeros(0)
        residuals, gases = {}, {}
        for kind, name, xs, y in channels:
            values = xs(energy)
            values[(energy < xs.x[0]) | (energy > xs.x[-1])] = 0.0
            if y is not None:
                values = values * y(energy)
            store = residuals if kind == 'res' else gases
            store[name] = store.get(name, 0.0) + values
        return cls(projectile, target, energy, residuals, gases)

    def group_xs(self, edges, points_per_group=32):
        """Group-averaged production cross sections

        The cross sections are averaged over each group with a flux constant
        per unit lethargy.

        Parameters
        ----------
        edges : Sequence[float]
            Group boundaries in [eV], increasing
        points_per_group : int
            Points per group of the logarithmic integration grid

        Returns
        -------
        dict of str to numpy.ndarray
            Group cross sections [b] of each channel, keyed by channel name

        """
        edges = np.asarray(edges, dtype=float)
        lo = np.maximum(edges[:-1], 1e-5)
        hi = edges[1:]
        u = np.linspace(0.0, 1.0, points_per_group)
        E = np.exp(np.log(lo)[:, None] + np.log(hi / lo)[:, None] * u)
        out = {}
        for kind, table in (('res', self.residuals), ('gas', self.gases)):
            for name, values in table.items():
                sig = np.interp(E, self.energy, values, left=0.0, right=0.0)
                avg = np.trapezoid(sig, u, axis=1)
                if kind == 'res':
                    key = charged_reaction_name(self.projectile, name)
                else:
                    key = gas_reaction_name(self.projectile, name)
                out[key] = avg
        return out


def add_charged_channels(chain: Chain, data: Iterable[ChargedActivationData],
                         min_xs: float = 1e-6) -> dict:
    """Add charged-particle production channels to a depletion chain

    Residuals missing from the chain are added as stable nuclides.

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
            if ensure(name):
                added.setdefault(name, []).append(d.target)
            rx = charged_reaction_name(d.projectile, name)
            if rx not in existing:
                nuc.add_reaction(rx, name, 0.0, 1.0)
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
