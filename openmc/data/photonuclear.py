"""Incident-photon nuclear reaction (photonuclear) data.

Reads ENDF-6 photonuclear evaluations (sublibrary NSUB=0, e.g. the
ENDF/B-VIII.0 "gammas" sublibrary or IAEA/PD-2019) and writes them in the
layout of the charged-particle reaction data: one energy grid, then the
cross section and the products of each reaction, each product group with a
``center_of_mass`` attribute.

Kalbach-Mann distributions without explicit slopes get a zero slope
(isotropic in the center-of-mass frame): the slope systematics in
:func:`openmc.data.kalbach_slope` are for nucleon projectiles.

Two-body reactions (MT 50-91, 600-849) give only the angular distribution of
the emitted particle; its center-of-mass energy is set from the reaction
threshold as ``M/(m + M) (E - E_threshold)``, with ``m`` and ``M`` the masses
of the emitted particle and of the residual nucleus. The residual nucleus of
a two-body reaction is not written.
"""
import warnings
from warnings import warn

import h5py
import numpy as np

from openmc.stats import Discrete, Legendre, Mixture, Tabular
from . import HDF5_VERSION
from .angle_distribution import AngleDistribution
from .correlated import CorrelatedAngleEnergy
from .data import gnds_name
from .endf import Evaluation
from .energy_distribution import (ArbitraryTabulated, ContinuousTabular,
                                  GeneralEvaporation, LevelInelastic)
from .kalbach_mann import KalbachMann
from .reaction import Reaction
from .uncorrelated import UncorrelatedAngleEnergy

__all__ = ['IncidentPhotonuclear', 'TWO_BODY_MT']

#: Two-body reactions: (gamma,n_i), (gamma,p_i), (gamma,d_i), (gamma,t_i),
#: (gamma,He3_i), (gamma,alpha_i)
TWO_BODY_MT = (set(range(50, 92)) | set(range(600, 650)) |
               set(range(650, 700)) | set(range(700, 750)) |
               set(range(750, 800)) | set(range(800, 850)))

#: Masses of light emitted particles relative to the neutron mass
_LIGHT_MASS = {'neutron': 1.0, 'H1': 0.99862347, 'H2': 1.99679010,
               'H3': 2.99013696, 'He3': 2.98959567, 'He4': 3.96713221}

#: Emitted particle of the two-body MT ranges
_TWO_BODY_PARTICLE = [((50, 91), 'neutron'), ((600, 649), 'H1'),
                      ((650, 699), 'H2'), ((700, 749), 'H3'),
                      ((750, 799), 'He3'), ((800, 849), 'He4')]

#: Redundant (sum) reactions that are not sampled
_REDUNDANT_MT = {1, 3, 4, 27, 101, 103, 104, 105, 106, 107}


#: Number of cosines of an anisotropic Legendre angular distribution
#: converted to a table
_N_MU = 33

#: Products that are written: heavier residual nuclei are not transported
#: (their recoil energy is deposited locally), so their distributions,
#: which dominate the size of the data, are dropped
TRANSPORTED_PRODUCTS = {'neutron', 'photon', 'H1', 'H2', 'H3', 'He3', 'He4'}

#: ENDF interpolation codes of tabulated distributions
_INTERPOLATION = {1: 'histogram', 2: 'linear-linear', 3: 'linear-log',
                  4: 'log-linear', 5: 'log-log'}


def _with_cdf(d):
    """Normalized copy-in-place of a sampled 1D distribution with the
    cumulative distribution ``c`` needed by the HDF5 writers (the ENDF reader
    does not compute it; ACE tables carry it)."""
    if isinstance(d, Legendre):
        coeffs = np.asarray(d.coefficients, dtype=float)
        isotropic = coeffs.size < 2 or np.allclose(coeffs[1:], 0.0)
        mu = np.linspace(-1.0, 1.0, 2 if isotropic else _N_MU)
        d = Tabular(mu, np.clip(d(mu), 0.0, None), 'linear-linear')
    if isinstance(d, Tabular):
        if d.cdf()[-1] > 0.0:
            d.normalize()
        else:
            # A distribution of zero norm (e.g. exactly at a threshold)
            # becomes uniform over its support
            d = Tabular(d.x, np.ones_like(d.x)/(d.x[-1] - d.x[0]),
                        'histogram' if d.x.size > 1 else d.interpolation)
        d.c = d.cdf()
    elif isinstance(d, Discrete):
        p = np.asarray(d.p, dtype=float)
        if p.sum() > 0.0:
            d.p = p/p.sum()
        d.c = np.cumsum(d.p)
    elif isinstance(d, Mixture):
        d.distribution = [_with_cdf(x) for x in d.distribution]
    return d


def _arbitrary_to_continuous(d):
    """ContinuousTabular form of an ENDF MF5 LF=1 tabulated spectrum."""
    energy_out = []
    for pdf in d.pdf:
        interp = _INTERPOLATION.get(int(pdf.interpolation[0]), 'linear-linear')
        energy_out.append(_with_cdf(Tabular(pdf.x, pdf.y, interp)))
    n = len(d.energy)
    return ContinuousTabular([n], [2], d.energy, energy_out)


def _evaporation_to_continuous(d):
    """ContinuousTabular form of an ENDF MF5 LF=5 general evaporation
    spectrum, f(E -> E') = g(E'/theta(E)) / theta(E) for E' <= E - U."""
    energy = np.asarray(d.theta.x, dtype=float)
    if energy.size < 2:
        energy = np.array([energy[0], 2.0e8]) if energy.size else np.array([1.0, 2.0e8])
    x = np.asarray(d.g.x, dtype=float)
    energy_out = []
    for E in energy:
        theta = float(d.theta(E))
        e_out = x*theta
        pdf = np.asarray(d.g.y, dtype=float)/theta
        keep = e_out <= max(E - d.u, e_out[1])
        energy_out.append(_with_cdf(Tabular(e_out[keep], pdf[keep],
                                            'linear-linear')))
    return ContinuousTabular([energy.size], [2], energy, energy_out)


def _prepare(dist):
    """Make an angle-energy distribution read from ENDF writable to HDF5."""
    if isinstance(dist, UncorrelatedAngleEnergy):
        if dist.angle is not None:
            dist.angle.mu = [_with_cdf(m) for m in dist.angle.mu]
        if isinstance(dist.energy, ArbitraryTabulated):
            dist.energy = _arbitrary_to_continuous(dist.energy)
        elif isinstance(dist.energy, GeneralEvaporation):
            dist.energy = _evaporation_to_continuous(dist.energy)
        elif isinstance(dist.energy, ContinuousTabular):
            dist.energy.energy_out = [_with_cdf(e)
                                      for e in dist.energy.energy_out]
    elif isinstance(dist, KalbachMann):
        dist.energy_out = [_with_cdf(e) for e in dist.energy_out]
    elif isinstance(dist, CorrelatedAngleEnergy):
        dist.energy_out = [_with_cdf(e) for e in dist.energy_out]
        dist.mu = [[_with_cdf(m) for m in mu_i] for mu_i in dist.mu]
    return dist


def _two_body_particle(mt):
    for (lo, hi), particle in _TWO_BODY_PARTICLE:
        if lo <= mt <= hi:
            return particle
    return None


class IncidentPhotonuclear:
    """Photonuclear reaction data of a nuclide.

    Parameters
    ----------
    name : str
        Name of the nuclide in GNDS format, e.g. 'H2'
    atomic_number : int
        Number of protons in the target nucleus
    mass_number : int
        Number of nucleons in the target nucleus
    metastable : int
        Metastable state of the target nucleus
    atomic_weight_ratio : float
        Target mass relative to the neutron mass

    Attributes
    ----------
    reactions : dict
        Reactions with secondary particles, indexed by MT number
        (:class:`openmc.data.Reaction`)
    energy : numpy.ndarray
        Union energy grid of the reaction cross sections in [eV]

    """

    def __init__(self, name, atomic_number, mass_number, metastable,
                 atomic_weight_ratio):
        self.name = name
        self.atomic_number = atomic_number
        self.mass_number = mass_number
        self.metastable = metastable
        self.atomic_weight_ratio = atomic_weight_ratio
        self.reactions = {}

    def __repr__(self):
        return (f'<IncidentPhotonuclear: {self.name}, '
                f'{len(self.reactions)} reactions>')

    @property
    def energy(self):
        grids = [rx.xs['0K'].x for rx in self.reactions.values()]
        if not grids:
            return np.array([])
        return np.unique(np.concatenate(grids))

    def total_xs(self, energy):
        """Sum of the cross sections of the sampled reactions in [b]

        Parameters
        ----------
        energy : float or numpy.ndarray
            Photon energy in [eV]

        """
        energy = np.asarray(energy, dtype=float)
        total = np.zeros_like(energy)
        for rx in self.reactions.values():
            total += rx.xs['0K'](energy)
        return total

    @classmethod
    def from_endf(cls, ev_or_filename):
        """Generate photonuclear data from an ENDF-6 evaluation

        Parameters
        ----------
        ev_or_filename : openmc.data.endf.Evaluation or str
            ENDF photonuclear evaluation, or the path of the ENDF file

        Returns
        -------
        openmc.data.IncidentPhotonuclear
            Photonuclear data

        """
        if isinstance(ev_or_filename, Evaluation):
            ev = ev_or_filename
        else:
            ev = Evaluation(ev_or_filename)
        if ev.info.get('sublibrary') != 'Photo-nuclear data':
            raise ValueError(
                f'Not a photonuclear evaluation (sublibrary '
                f'"{ev.info.get("sublibrary")}").')
        target = ev.target
        name = gnds_name(target['atomic_number'], target['mass_number'],
                         target['isomeric_state'])
        awr = target['mass']
        data = cls(name, target['atomic_number'], target['mass_number'],
                   target['isomeric_state'], awr)

        mts = [mt for mf, mt, nc, mod in ev.reaction_list if mf == 3]
        for mt in mts:
            if mt in _REDUNDANT_MT and any(
                    m not in _REDUNDANT_MT for m in mts):
                continue
            # The Kalbach-Mann slope systematics are for nucleon projectiles;
            # missing slopes are set to zero (isotropic in the CM frame)
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    'ignore', message='Kalbach-Mann slope calculation')
                rx = Reaction.from_endf(ev, mt)
            if not rx.products:
                warn(f'{name} MT{mt}: no products given; reaction skipped.')
                continue
            if mt in TWO_BODY_MT:
                cls._set_two_body(rx, awr)
            rx.products = [p for p in rx.products
                           if p.particle in TRANSPORTED_PRODUCTS]
            for p in rx.products:
                p.distribution = [_prepare(d) for d in p.distribution]
            data.reactions[mt] = rx

        if not data.reactions:
            raise ValueError(f'{name}: no photonuclear reaction with products.')
        return data

    @staticmethod
    def _set_two_body(rx, awr):
        """Center-of-mass energy of the particle emitted in a two-body
        reaction, and removal of the residual nucleus."""
        particle = _two_body_particle(rx.mt)
        m = _LIGHT_MASS[particle]
        m_residual = awr - m
        threshold = rx.xs['0K'].x[0]
        products = []
        for p in rx.products:
            if p.particle != particle:
                continue        # residual nucleus
            angle = None
            if p.distribution:
                d = p.distribution[0]
                angle = getattr(d, 'angle', None)
            energy = LevelInelastic(threshold, m_residual/(m + m_residual))
            p.distribution = [UncorrelatedAngleEnergy(angle, energy)]
            p.applicability = []
            products.append(p)
        rx.products = products
        rx.center_of_mass = True

    def export_to_hdf5(self, path, mode='a'):
        """Write the data to an HDF5 file

        Parameters
        ----------
        path : str or os.PathLike
            Path of the HDF5 file
        mode : {'r+', 'w', 'x', 'a'}
            File mode

        """
        grid = self.energy
        with h5py.File(str(path), mode, libver='earliest') as f:
            f.attrs['filetype'] = np.bytes_('data_photonuclear')
            f.attrs['version'] = np.array(HDF5_VERSION)
            g = f.create_group(self.name)
            g.attrs['Z'] = self.atomic_number
            g.attrs['A'] = self.mass_number
            g.attrs['metastable'] = self.metastable
            g.attrs['atomic_weight_ratio'] = self.atomic_weight_ratio
            g.attrs['incident_particle'] = np.bytes_('photon')
            g.create_dataset('energy', data=grid)
            rxs = g.create_group('reactions')
            for mt, rx in sorted(self.reactions.items()):
                xs = rx.xs['0K']
                values = np.where(grid >= xs.x[0], xs(grid), 0.0)
                nonzero = np.flatnonzero(values > 0.0)
                threshold_idx = max(int(nonzero[0]) - 1, 0) if nonzero.size else 0
                rg = rxs.create_group(f'reaction_{mt:03}')
                rg.attrs['mt'] = mt
                rg.attrs['Q_value'] = rx.q_reaction
                d = rg.create_dataset('xs', data=values[threshold_idx:])
                d.attrs['threshold_idx'] = threshold_idx
                rg.attrs['n_product'] = len(rx.products)
                for j, p in enumerate(rx.products):
                    pg = rg.create_group(f'product_{j}')
                    p.to_hdf5(pg)
                    pg.attrs['center_of_mass'] = int(bool(rx.center_of_mass))

    @classmethod
    def from_hdf5(cls, group_or_filename):
        """Read the attributes and cross sections of photonuclear data

        Only the cross sections are read back (products are not), which is
        enough to inspect a converted library.

        Parameters
        ----------
        group_or_filename : h5py.Group or str
            HDF5 group of the nuclide, or the path of a file with one nuclide

        Returns
        -------
        dict
            'name', 'energy' and 'xs' (dict of MT to cross sections on the
            energy grid)

        """
        if isinstance(group_or_filename, h5py.Group):
            return cls._read_group(group_or_filename)
        with h5py.File(str(group_or_filename), 'r') as f:
            name = next(iter(f))
            return cls._read_group(f[name])

    @staticmethod
    def _read_group(group):
        energy = group['energy'][()]
        xs = {}
        for rg in group['reactions'].values():
            d = rg['xs']
            values = np.zeros_like(energy)
            i = d.attrs['threshold_idx']
            values[i:i + d.shape[0]] = d[()]
            xs[int(rg.attrs['mt'])] = values
        return {'name': group.name.strip('/'), 'energy': energy, 'xs': xs}
