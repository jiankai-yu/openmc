"""Incident charged-particle (e.g. deuteron) reaction data.

Reads MCNP6-format ACE tables for incident light ions (class letters h, o, r,
s, a), such as the JENDL/DEU-2020 deuteron tables distributed with PHITS or
the CP2020 light-nucleus tables, and writes them to HDF5 files usable by
OpenMC. Product distributions may be given in the laboratory or the
center-of-mass frame; the frame of each product is stored in the
``center_of_mass`` attribute of its group.
"""

from warnings import warn

import h5py
import numpy as np

from . import HDF5_VERSION
from .ace import Table, Library
from .angle_distribution import AngleDistribution
from .angle_energy import AngleEnergy
from .data import ATOMIC_SYMBOL, EV_PER_MEV, NEUTRON_MASS, atomic_mass
from .energy_distribution import LevelInelastic
from .function import Tabulated1D, Polynomial
from .nbody import NBodyPhaseSpace
from .product import Product
from .uncorrelated import UncorrelatedAngleEnergy

#: Particle names for MCNP particle (IPT) numbers
IPT_PARTICLE = {1: 'neutron', 2: 'photon', 9: 'proton', 31: 'deuteron',
                32: 'triton', 33: 'helion', 34: 'alpha'}

#: Incident particle of an ACE table from its class letter
CLASS_PARTICLE = {'h': 'proton', 'o': 'deuteron', 'r': 'triton',
                  's': 'helion', 'a': 'alpha'}

_ELECTRON_MASS = 5.48579909065e-4  # [u]

#: Particle masses relative to the neutron mass
PARTICLE_MASS = {
    'neutron': 1.0,
    'photon': 0.0,
    'proton': (atomic_mass('H1') - _ELECTRON_MASS) / NEUTRON_MASS,
    'deuteron': (atomic_mass('H2') - _ELECTRON_MASS) / NEUTRON_MASS,
    'triton': (atomic_mass('H3') - _ELECTRON_MASS) / NEUTRON_MASS,
    'helion': (atomic_mass('He3') - 2*_ELECTRON_MASS) / NEUTRON_MASS,
    'alpha': (atomic_mass('He4') - 2*_ELECTRON_MASS) / NEUTRON_MASS,
}

#: Largest plausible magnitude of a reaction Q value in [eV]. Products of
#: reactions with larger Q values (data errors) are not read.
MAX_Q_VALUE = 100.0e6

#: Light particles emitted in reactions of ENDF MT numbers, used to create
#: products of reactions given without product data
MT_EMITTED = {
    4: ('neutron',), 11: ('neutron', 'neutron', 'deuteron'),
    16: ('neutron', 'neutron'), 17: ('neutron', 'neutron', 'neutron'),
    22: ('neutron', 'alpha'), 28: ('neutron', 'proton'),
    32: ('neutron', 'deuteron'), 33: ('neutron', 'triton'),
    34: ('neutron', 'helion'), 41: ('neutron', 'neutron', 'proton'),
    44: ('neutron', 'proton', 'proton'), 103: ('proton',),
    104: ('deuteron',), 105: ('triton',), 106: ('helion',), 107: ('alpha',),
    111: ('proton', 'proton'), 112: ('proton', 'alpha'),
    115: ('proton', 'deuteron'), 116: ('proton', 'triton'),
}
for _mt in range(50, 92):
    MT_EMITTED[_mt] = ('neutron',)
for _first, _p in ((600, 'proton'), (650, 'deuteron'), (700, 'triton'),
                   (750, 'helion'), (800, 'alpha')):
    for _mt in range(_first, _first + 50):
        MT_EMITTED[_mt] = (_p,)

#: Rest energy of the neutron in [eV]
_NEUTRON_REST_ENERGY = 939.56542052e6

#: Sum reactions and the ranges of their partial reactions. NJOY may list a
#: sum together with its partials (e.g. MT 103 and MT 601 in JENDL-5 proton
#: data); MT 4 is the sum of MT 51-91 as for incident neutrons, MT 50 being
#: the (z,n0) reaction.
REDUNDANT_SUMS = {4: [range(51, 92), range(50, 92)],
                  103: [range(600, 650)], 104: [range(650, 700)],
                  105: [range(700, 750)], 106: [range(750, 800)],
                  107: [range(800, 850)]}


def remove_redundant_reactions(data):
    """Remove reactions that duplicate others from charged-particle data.

    Reactions are sampled with probabilities proportional to their cross
    sections, so a reaction must not be counted twice. Gas and particle
    production cross sections (MT 201-207) are removed. A sum (MT 4,
    103-107) listed together with partial reactions is removed if it equals
    their sum; otherwise it is kept and a warning is issued.

    Parameters
    ----------
    data : IncidentChargedParticle
        Data whose reactions are modified in place

    """
    for mt in range(201, 208):
        data.reactions.pop(mt, None)

    for mt, groups in REDUNDANT_SUMS.items():
        if mt not in data.reactions:
            continue
        xs = data.reactions[mt]['xs']
        found = False
        for parts in groups:
            present = [m for m in parts if m in data.reactions]
            if not present:
                continue
            found = True
            total = sum(data.reactions[m]['xs'] for m in present)
            if np.allclose(xs, total, rtol=1e-5, atol=1e-6 * xs.max()):
                del data.reactions[mt]
                break
        else:
            if found:
                warn(f'{data.particle} + {data.name}, MT={mt}: cross section '
                     'differs from the sum of its partial reactions; both '
                     'are kept.')


def default_products(mt, q_value, particle, awr):
    """Products of a reaction given without product data.

    Light particles emitted in the reaction (from the definition of the MT
    number) are produced with isotropic center-of-mass distributions: with
    two-body kinematics if a single particle is emitted, and with N-body
    phase space otherwise.

    Parameters
    ----------
    mt : int
        ENDF MT number
    q_value : float
        Reaction Q value in [eV]
    particle : str
        Incident particle
    awr : float
        Target mass relative to the neutron mass

    Returns
    -------
    list of openmc.data.Product
        Products, all with center-of-mass distributions

    """
    emitted = MT_EMITTED.get(mt)
    if emitted is None:
        return []
    m_a = PARTICLE_MASS[particle]
    m_total = m_a + awr - q_value / _NEUTRON_REST_ENERGY
    m_residual = m_total - sum(PARTICLE_MASS[p] for p in emitted)
    products = []
    for name in emitted:
        m_b = PARTICLE_MASS[name]
        if len(emitted) == 1:
            # E_b = m_B/(m_b + m_B) * (M/(m_a + M) E + Q) in the CM frame
            dist = UncorrelatedAngleEnergy()
            dist.energy = LevelInelastic(
                -q_value * (m_a + awr) / awr,
                m_residual * awr / ((m_b + m_residual) * (m_a + awr)))
        else:
            dist = NBodyPhaseSpace(m_total / m_b, len(emitted) + 1,
                                   awr / m_a, q_value)
        product = Product(name)
        product.yield_ = Polynomial((1.0,))
        product.distribution = [dist]
        products.append(product)
    return products


class TabulatedLabAngleEnergy(AngleEnergy):
    """Laboratory angle-energy distribution from ACE law 67.

    For each incident energy, the outgoing cosine is sampled from a tabulated
    angular distribution, and the outgoing energy from tabulated
    distributions given on a grid of cosines.

    Parameters
    ----------
    energy : numpy.ndarray
        Incident energies in [eV]
    breakpoints, interpolation : Iterable of int
        Interpolation regions of the incident energy grid
    mu_tables : list of tuple
        For each incident energy, (interpolation, mu, pdf, cdf) of the angular
        distribution
    eout_tables : list of tuple
        For each incident energy, (interpolation, mu_grid, tables), where
        tables is a list with (interpolation, E_out [eV], pdf [1/eV], cdf) for
        each cosine of mu_grid

    """

    def __init__(self, energy, breakpoints, interpolation, mu_tables,
                 eout_tables):
        self.energy = np.asarray(energy)
        self.breakpoints = np.asarray(breakpoints, dtype=int)
        self.interpolation = np.asarray(interpolation, dtype=int)
        self.mu_tables = mu_tables
        self.eout_tables = eout_tables

    @classmethod
    def from_ace(cls, ace, ldis, idat, angle):
        """Read law 67 data

        Parameters
        ----------
        ace : openmc.data.ace.Table
            ACE table
        ldis : int
            Start of the DLW block (0-based index into the XSS array)
        idat : int
            Location of the law data relative to the DLW block
        angle : openmc.data.AngleDistribution
            Angular distribution of the product (from the AND block)

        """
        xss = ace.xss
        k = ldis + idat - 1
        nr = int(xss[k])
        breakpoints = xss[k + 1:k + 1 + nr].astype(int)
        interpolation = xss[k + 1 + nr:k + 1 + 2 * nr].astype(int)
        if nr == 0:
            interpolation = np.array([2])
        k += 1 + 2 * nr
        ne = int(xss[k])
        energy = xss[k + 1:k + 1 + ne] * EV_PER_MEV
        if nr == 0:
            breakpoints = np.array([ne])
        locs = xss[k + 1 + ne:k + 1 + 2 * ne].astype(int)

        eout_tables = []
        for i in range(ne):
            m = ldis + locs[i] - 1
            intmu, nmu = int(xss[m]), int(xss[m + 1])
            xmu = xss[m + 2:m + 2 + nmu].copy()
            lmu = xss[m + 2 + nmu:m + 2 + 2 * nmu].astype(int)
            tables = []
            for j in range(nmu):
                q = ldis + lmu[j] - 1
                intep, npep = int(xss[q]), int(xss[q + 1])
                ep = xss[q + 2:q + 2 + npep] * EV_PER_MEV
                pdf = xss[q + 2 + npep:q + 2 + 2 * npep] / EV_PER_MEV
                cdf = xss[q + 2 + 2 * npep:q + 2 + 3 * npep].copy()
                tables.append((intep, ep, pdf, cdf))
            eout_tables.append((intmu, xmu, tables))

        # Angular distribution on the incident energy grid of the law data
        mu_tables = [_angle_table(angle, e) for e in energy]
        return cls(energy, breakpoints, interpolation, mu_tables, eout_tables)

    def to_hdf5(self, group):
        group.attrs['type'] = np.bytes_('laboratory')
        dset = group.create_dataset('energy', data=self.energy)
        dset.attrs['interpolation'] = np.vstack(
            (self.breakpoints, self.interpolation))

        # Angular distributions
        offsets, interp, arrays = [], [], []
        n = 0
        for intmu, mu, pdf, cdf in self.mu_tables:
            offsets.append(n)
            interp.append(intmu)
            arrays.append(np.vstack((mu, pdf, cdf)))
            n += len(mu)
        dset = group.create_dataset('mu', data=np.hstack(arrays))
        dset.attrs['offsets'] = np.array(offsets)
        dset.attrs['interpolation'] = np.array(interp)

        # Cosine grids of the outgoing energy distributions
        offsets, interp, grids = [], [], []
        eoff, einterp, earrays = [], [], []
        n = 0
        ne = 0
        for intmu, xmu, tables in self.eout_tables:
            offsets.append(n)
            interp.append(intmu)
            grids.append(xmu)
            n += len(xmu)
            for intep, ep, pdf, cdf in tables:
                eoff.append(ne)
                einterp.append(intep)
                earrays.append(np.vstack((ep, pdf, cdf)))
                ne += len(ep)
        dset = group.create_dataset('mu_grid', data=np.hstack(grids))
        dset.attrs['offsets'] = np.array(offsets)
        dset.attrs['interpolation'] = np.array(interp)
        dset = group.create_dataset('energy_out', data=np.hstack(earrays))
        dset.attrs['offsets'] = np.array(eoff)
        dset.attrs['interpolation'] = np.array(einterp)

    @classmethod
    def from_hdf5(cls, group):
        dset = group['energy']
        energy = dset[()]
        breakpoints, interpolation = dset.attrs['interpolation']

        def split(name):
            dset = group[name]
            data = dset[()]
            offsets = list(dset.attrs['offsets']) + [data.shape[-1]]
            interp = dset.attrs['interpolation']
            return [(int(interp[i]), data[..., offsets[i]:offsets[i + 1]])
                    for i in range(len(interp))]

        mu_tables = [(intmu, d[0], d[1], d[2]) for intmu, d in split('mu')]
        grids = split('mu_grid')
        etabs = [(intep, d[0], d[1], d[2]) for intep, d in split('energy_out')]
        eout_tables = []
        k = 0
        for intmu, xmu in grids:
            eout_tables.append((intmu, xmu, etabs[k:k + len(xmu)]))
            k += len(xmu)
        return cls(energy, breakpoints, interpolation, mu_tables, eout_tables)


def _angle_table(angle, energy):
    """Angular distribution (interp, mu, pdf, cdf) at an incident energy,
    taken from the nearest tabulated energy of an AngleDistribution."""
    if angle is None:
        return (2, np.array([-1.0, 1.0]), np.array([0.5, 0.5]),
                np.array([0.0, 1.0]))
    i = int(np.argmin(np.abs(angle.energy - energy)))
    dist = angle.mu[i]
    mu = np.asarray(dist.x)
    pdf = np.asarray(dist.p)
    interp = 1 if dist.interpolation == 'histogram' else 2
    if interp == 1:
        cdf = np.concatenate(([0.0], np.cumsum(pdf[:-1] * np.diff(mu))))
    else:
        cdf = np.concatenate(
            ([0.0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(mu))))
    return (interp, mu, pdf / cdf[-1], cdf / cdf[-1])


def _read_distribution(ace, ldlw_loc, ldis, i_rx, angle, lab, masses=None,
                       q_value=0.0):
    """Read the energy (and angle) distribution of a product.

    Parameters
    ----------
    masses : tuple of float, optional
        Masses of the projectile, target, and product relative to the neutron
        mass, used to rewrite N-body phase-space parameters (law 66), whose
        sampling in OpenMC assumes neutron masses
    q_value : float
        Reaction Q value in [eV]

    """
    xss = ace.xss
    loc = int(xss[ldlw_loc + i_rx])
    idx = ldis + loc - 1
    lnw, law, idat = int(xss[idx]), int(xss[idx + 1]), int(xss[idx + 2])
    if lnw != 0:
        raise NotImplementedError('Multiple distribution laws are not supported')
    if law == 67:
        return TabulatedLabAngleEnergy.from_ace(ace, ldis, idat, angle)
    if law == 66:
        # E_max = (Ap - m_b)/Ap * (M/(m_a + M) E + Q) for a product of mass m_b
        # emitted by a projectile of mass m_a on a target of mass M. With
        # A = M/m_a and Ap/m_b in place of A and Ap, the neutron form of
        # OpenMC, (Ap - 1)/Ap * (A/(A + 1) E + Q), gives the same result.
        k = ldis + idat - 1
        n_particles, total_mass = int(xss[k]), xss[k + 1]
        m_a, m_t, m_b = masses
        dist = NBodyPhaseSpace(total_mass / m_b, n_particles, m_t / m_a,
                               q_value)
    else:
        dist = AngleEnergy.from_ace(ace, ldis, loc)
    if isinstance(dist, UncorrelatedAngleEnergy) and angle is not None:
        dist.angle = angle
    return dist


def _read_angle(ace, land_loc, and_start):
    loc = int(ace.xss[land_loc])
    if loc <= 0:
        return None
    return AngleDistribution.from_ace(ace, and_start, loc)


class IncidentChargedParticle:
    """Reaction data for a light charged particle incident on a nuclide.

    Attributes
    ----------
    name : str
        GNDS name of the target nuclide
    particle : str
        Incident particle ('proton', 'deuteron', ...)
    atomic_number, mass_number : int
        Target nuclide
    atomic_weight_ratio : float
        Target mass relative to the neutron mass
    energy : numpy.ndarray
        Incident energy grid in [eV]
    elastic : numpy.ndarray
        Nuclear elastic cross section in [b]
    reactions : dict
        Mapping of MT number to a dict with keys 'xs' (numpy.ndarray on the
        energy grid), 'threshold_idx', 'Q' [eV], 'products' (list of
        openmc.data.Product), and 'center_of_mass' (list of bool, whether
        the distribution of each product is given in the center-of-mass frame)

    """

    def __init__(self, name, particle, Z, A, awr):
        self.name = name
        self.particle = particle
        self.atomic_number = Z
        self.mass_number = A
        self.atomic_weight_ratio = awr
        self.energy = None
        self.elastic = None
        self.reactions = {}

    def __repr__(self):
        return (f'<IncidentChargedParticle: {self.particle} + {self.name}, '
                f'MT={list(self.reactions)}>')

    @classmethod
    def from_ace(cls, ace_or_filename):
        """Read incident charged-particle data from an ACE table

        Parameters
        ----------
        ace_or_filename : openmc.data.ace.Table or str or os.PathLike
            ACE table, or path to a file containing a single table

        """
        if isinstance(ace_or_filename, Table):
            ace = ace_or_filename
        else:
            ace = Library(ace_or_filename).tables[0]

        zaid = ace.name.split('.')[0]
        Z, A = int(zaid) // 1000, int(zaid) % 1000
        particle = CLASS_PARTICLE.get(ace.name[-1], 'deuteron')
        name = f'{ATOMIC_SYMBOL[Z]}{A}'
        data = cls(name, particle, Z, A, ace.atomic_weight_ratio)

        nxs, jxs, xss = ace.nxs, ace.jxs, ace.xss
        nes, ntr, ntrp, ntype = nxs[3], nxs[4], nxs[6], nxs[7]
        m_a = PARTICLE_MASS[particle]
        m_t = ace.atomic_weight_ratio

        # Energy grid and elastic cross section
        data.energy = xss[jxs[1]:jxs[1] + nes] * EV_PER_MEV
        data.elastic = xss[jxs[1] + 3 * nes:jxs[1] + 4 * nes].copy()

        # Reaction cross sections
        for i in range(ntr):
            mt = int(xss[jxs[3] + i])
            q = xss[jxs[4] + i] * EV_PER_MEV
            ty = int(xss[jxs[5] + i])
            loc = int(xss[jxs[6] + i])
            ie = int(xss[jxs[7] + loc - 1])
            ne = int(xss[jxs[7] + loc])
            xs = np.zeros(nes)
            xs[ie - 1:ie - 1 + ne] = xss[jxs[7] + loc + 1:jxs[7] + loc + 1 + ne]
            rx = {'xs': xs, 'threshold_idx': ie - 1, 'Q': q, 'products': [],
                  'center_of_mass': []}

            # Outgoing particle of the same type as the incident particle
            if ty != 0:
                product = Product(particle)
                if abs(ty) > 100:
                    product.yield_ = Tabulated1D.from_ace(
                        ace, jxs[11] + abs(ty) - 101)
                else:
                    product.yield_ = Polynomial((abs(ty),))
                angle = _read_angle(ace, jxs[8] + i + 1, jxs[9])
                product.distribution = [_read_distribution(
                    ace, jxs[10], jxs[11], i, angle, ty > 0, (m_a, m_t, m_a),
                    q)]
                rx['products'].append(product)
                rx['center_of_mass'].append(ty < 0)
            if abs(q) > MAX_Q_VALUE:
                warn(f'{particle} + {name}, MT={mt}: Q value of {q*1e-6:.6g} '
                     'MeV is not physical; reaction products are not read.')
            data.reactions[mt] = rx

        # Secondary particles other than the incident particle and photons
        if ntype > 0 and jxs[30] > 0:
            ptypes = xss[jxs[30]:jxs[30] + ntype].astype(int)
            ntros = xss[jxs[31]:jxs[31] + ntype].astype(int)
            for k in range(ntype):
                ixs = xss[jxs[32] + 10 * k:jxs[32] + 10 * k + 10].astype(int)
                hpd, mtrh, tyrh, lsigh, sigh, landh, andh, ldlwh, dlwh, _ = ixs
                name_k = IPT_PARTICLE.get(ptypes[k])
                if name_k is None:
                    continue
                for m in range(ntros[k]):
                    mt = int(xss[mtrh + m])
                    # Recoils from elastic scattering (MT 2) are not produced
                    # since nuclear elastic scattering is not sampled
                    if mt not in data.reactions:
                        continue
                    rx = data.reactions[mt]
                    frame = int(xss[tyrh + m])
                    product = Product(name_k)
                    product.yield_ = _read_yield(
                        ace, sigh + int(xss[lsigh + m]) - 1, data, mt)
                    angle = _read_angle(ace, landh + m, andh)
                    if abs(rx['Q']) > MAX_Q_VALUE:
                        continue
                    product.distribution = [_read_distribution(
                        ace, ldlwh, dlwh, m, angle, frame > 0,
                        (m_a, m_t, PARTICLE_MASS[name_k]), rx['Q'])]
                    rx['products'].append(product)
                    rx['center_of_mass'].append(frame < 0)

        # Photon production
        if ntrp > 0 and jxs[12] > 0:
            for m in range(ntrp):
                mt_photon = int(xss[jxs[13] + m])
                loc = int(xss[jxs[14] + m])
                idx = jxs[15] + loc - 1
                yield_, mt = _read_photon_yield(ace, idx, data)
                if mt not in data.reactions:
                    continue
                product = Product('photon')
                product.yield_ = yield_
                angle = _read_angle(ace, jxs[16] + m, jxs[17])
                product.distribution = [_read_distribution(
                    ace, jxs[18], jxs[19], m, angle, True)]
                data.reactions[mt]['products'].append(product)
                data.reactions[mt]['center_of_mass'].append(False)

        # Gas production and sums of partial reactions that are present
        remove_redundant_reactions(data)

        # Reactions given without data for any emitted particle
        for mt, rx in data.reactions.items():
            if abs(rx['Q']) > MAX_Q_VALUE:
                continue
            if any(p.particle != 'photon' for p in rx['products']):
                continue
            products = default_products(mt, rx['Q'], particle, m_t)
            if products:
                warn(f'{particle} + {name}, MT={mt}: no product data; '
                     'isotropic center-of-mass distributions of '
                     f'{", ".join(p.particle for p in products)} are used.')
            rx['products'] += products
            rx['center_of_mass'] += [True] * len(products)

        return data

    def export_to_hdf5(self, path, mode='a'):
        """Write data to an HDF5 file

        Parameters
        ----------
        path : str or os.PathLike
            Path of the HDF5 file
        mode : {'r+', 'w', 'x', 'a'}
            File mode

        """
        with h5py.File(str(path), mode, libver='earliest') as f:
            f.attrs['filetype'] = np.bytes_(f'data_{self.particle}')
            f.attrs['version'] = np.array(HDF5_VERSION)
            g = f.create_group(self.name)
            g.attrs['Z'] = self.atomic_number
            g.attrs['A'] = self.mass_number
            g.attrs['metastable'] = 0
            g.attrs['atomic_weight_ratio'] = self.atomic_weight_ratio
            g.attrs['incident_particle'] = np.bytes_(self.particle)
            g.create_dataset('energy', data=self.energy)
            g.create_dataset('elastic', data=self.elastic)
            rxs = g.create_group('reactions')
            for mt, rx in self.reactions.items():
                rg = rxs.create_group(f'reaction_{mt:03}')
                rg.attrs['mt'] = mt
                rg.attrs['Q_value'] = rx['Q']
                d = rg.create_dataset('xs', data=rx['xs'][rx['threshold_idx']:])
                d.attrs['threshold_idx'] = rx['threshold_idx']
                rg.attrs['n_product'] = len(rx['products'])
                frames = rx.get('center_of_mass', [])
                for j, p in enumerate(rx['products']):
                    pg = rg.create_group(f'product_{j}')
                    p.to_hdf5(pg)
                    pg.attrs['center_of_mass'] = int(
                        j < len(frames) and frames[j])


def _read_yield(ace, idx, data, mt_parent=None):
    """Yield of a secondary particle from a SIGH/SIGP block entry.

    Entries of type 6, 12, or 16 hold (MFTYPE, MT, TAB1 yield); entries of
    type 13 hold (13, IE, NE, production cross section), which is converted to
    a yield relative to the parent reaction."""
    xss = ace.xss
    mftype = int(xss[idx])
    if mftype in (6, 12, 16):
        return Tabulated1D.from_ace(ace, idx + 2)
    if mftype == 13:
        ie, ne = int(xss[idx + 1]), int(xss[idx + 2])
        sigma = xss[idx + 3:idx + 3 + ne]
        energy = data.energy[ie - 1:ie - 1 + ne]
        if mt_parent is None:
            mt_parent = next(iter(data.reactions))
        xs_rx = data.reactions[mt_parent]['xs'][ie - 1:ie - 1 + ne]
        y = np.divide(sigma, xs_rx, out=np.zeros_like(sigma), where=xs_rx > 0)
        return Tabulated1D(energy, y)
    raise ValueError(f'Unsupported yield type MFTYPE={mftype}')


def _read_photon_yield(ace, idx, data):
    """Photon yield and parent MT from a SIGP block entry."""
    mftype = int(ace.xss[idx])
    if mftype in (6, 12, 16):
        mt = int(ace.xss[idx + 1])
    else:
        mt = next(iter(data.reactions))
    return _read_yield(ace, idx, data, mt), mt
