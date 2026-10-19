"""(alpha,n) neutron source terms of materials containing alpha emitters.

Thick-target yields and spectra in the continuous slowing-down approximation
used by SOURCES-4C and ALPHANSO: every alpha particle stops in the material,
and while slowing down it produces neutrons on the light nuclides with the
probability

    Y_i(E_a) = (eta_i / eta) * int_0^E_a sigma_i(E) / eps(E) dE,

with eta_i / eta the atom fraction of target nuclide i, sigma_i its (alpha,n)
neutron production cross section and eps the stopping cross section of the
material per atom (Bragg additivity). The neutrons of each level m of the
residual nucleus are distributed uniformly between the two-body kinematic
limits for isotropic emission in the centre-of-mass frame; the MT=91
continuum uses its tabulated energy distribution.

Reference: D. Rawal, A. J. Nelson, W. Zywiec, D. Siefman, "ALPHANSO:
Open-source modeling of (alpha, n) neutron source terms", Nucl. Instrum.
Methods A 1091 (2026) 171713. The method and the library converter
:meth:`AlphaNLibrary.from_alphanso` follow ALPHANSO (BSD 3-Clause License,
Copyright (c) 2026, Divit Rawal, Anthony J. Nelson, William Zywiec, Daniel
Siefman), https://github.com/alphanso-org/alphanso.

"""
from collections.abc import Mapping
from io import StringIO
from math import ceil
from pathlib import Path
from warnings import warn

import h5py
import numpy as np

import openmc
import openmc.checkvalue as cv
from openmc.exceptions import DataError
from .data import (ATOMIC_NUMBER, ATOMIC_SYMBOL, NEUTRON_MASS, atomic_mass,
                   atomic_weight, gnds_name, zam)
from .endf import Evaluation, get_head_record, get_tab1_record

__all__ = ['AlphaNTarget', 'AlphaNLibrary', 'AlphaNInterfaceResult',
           'alpha_n_yield', 'alpha_n_interface', 'decay_alpha_energy',
           'get_alpha_n_library']

_ALPHA_MASS = 4.00260325413   # [u], atomic mass of He4 as in ALPHANSO
_NEUTRON_MASS = NEUTRON_MASS  # [u]
_BARN = 1.0e-24               # [cm^2]
_VERSION = (1, 0)


class AlphaNTarget:
    """(alpha,n) data of one target nuclide.

    Parameters
    ----------
    name : str
        Name of the target nuclide, e.g. 'Be9'
    energy : numpy.ndarray
        Alpha energies [eV] of the neutron production cross section
    xs : numpy.ndarray
        Neutron production cross section [b]
    q_value : float
        Q value of the ground-state reaction [eV]
    levels : numpy.ndarray
        Excitation energies [eV] of the levels of the residual nucleus
    branching_energy : numpy.ndarray
        Alpha energies [eV] of the branching table
    branching : numpy.ndarray
        Fraction of the discrete-level neutrons leaving the residual nucleus
        in each level, shape (len(branching_energy), len(levels))
    continuum_energy, continuum_xs : numpy.ndarray, optional
        Cross section [b] of the MT=91 continuum on its alpha energy grid [eV]
    continuum_dist : list of tuple, optional
        Neutron energy distribution of the continuum as (alpha energy [eV],
        neutron energies [eV], probability density [1/eV]) tuples. Without
        it, the continuum neutrons are spread uniformly up to the kinematic
        limit of the ground state.

    """

    def __init__(self, name, energy, xs, q_value, levels, branching_energy,
                 branching, continuum_energy=None, continuum_xs=None,
                 continuum_dist=None):
        self.name = name
        self.energy = np.asarray(energy, dtype=float)
        self.xs = np.asarray(xs, dtype=float)
        self.q_value = float(q_value)
        self.levels = np.atleast_1d(np.asarray(levels, dtype=float))
        self.branching_energy = np.atleast_1d(
            np.asarray(branching_energy, dtype=float))
        self.branching = np.asarray(branching, dtype=float).reshape(
            len(self.branching_energy), len(self.levels))
        self.continuum_energy = (None if continuum_energy is None else
                                 np.asarray(continuum_energy, dtype=float))
        self.continuum_xs = (None if continuum_xs is None else
                             np.asarray(continuum_xs, dtype=float))
        self.continuum_dist = continuum_dist

    def __repr__(self):
        return (f'<AlphaNTarget: {self.name}, Q = {self.q_value*1e-6:.3f} '
                f'MeV, {len(self.levels)} levels>')

    @property
    def Z(self):
        return zam(self.name)[0]

    @property
    def A(self):
        return zam(self.name)[1]

    @property
    def residual(self):
        """Name of the residual nucleus of the (alpha,n) reaction"""
        return gnds_name(self.Z + 2, self.A + 3)

    # ------------------------------------------------------------ readers
    @classmethod
    def from_endf(cls, ev_or_filename):
        """Read the (alpha,n) data of an ENDF-6 incident-alpha evaluation.

        The neutron production cross section is MT=201 when present, else
        the sum of the neutron-producing reactions (MT=4, 11, 16-25, 28-30,
        32-38, 41, 42, 44, 45, as ALPHANSO). Level energies and branching
        come from MT=50-90 (Q values QM - QI), the continuum from MT=91 with
        its MF=6 neutron energy distribution.

        Parameters
        ----------
        ev_or_filename : openmc.data.endf.Evaluation or path-like
            ENDF-6 evaluation of an alpha sublibrary

        Returns
        -------
        AlphaNTarget

        """
        ev = (ev_or_filename if isinstance(ev_or_filename, Evaluation)
              else Evaluation(ev_or_filename))
        Z = ev.target['atomic_number']
        A = ev.target['mass_number']
        name = gnds_name(Z, A, ev.target['isomeric_state'])
        mts = sorted(mt for mf, mt in ev.section if mf == 3)

        def tab(mt):
            f = StringIO(ev.section[3, mt])
            get_head_record(f)
            params, xs = get_tab1_record(f)
            return params[0], params[1], np.asarray(xs.x), np.asarray(xs.y)

        if 201 in mts:
            _, _, energy, xs = tab(201)
        else:
            producing = ([4, 11] + list(range(16, 26)) + [28, 29, 30] +
                         list(range(32, 39)) + [41, 42, 44, 45])
            parts = [tab(mt)[2:] for mt in mts if mt in producing]
            if not parts:
                raise DataError(f'{name}: no neutron-producing reaction.')
            energy, xs = _sum_tables(parts)

        # Discrete levels of the residual nucleus
        levels, level_xs, q_value = [], [], None
        for mt in range(50, 91):
            if mt not in mts:
                continue
            qm, qi, e, s = tab(mt)
            if q_value is None:
                q_value = qm
            levels.append(qm - qi)
            level_xs.append((e, s))
        if not levels:
            q_value = tab(mts[0])[0] if q_value is None else q_value
            levels = [0.0]
            branching_energy = np.array([energy[0], energy[-1]])
            branching = np.ones((2, 1))
        else:
            branching_energy, branching = _branching_table(level_xs)

        continuum_energy = continuum_xs = continuum_dist = None
        if 91 in mts:
            _, _, continuum_energy, continuum_xs = tab(91)
            continuum_dist = _endf_continuum_dist(ev)
        return cls(name, energy, xs, q_value, levels, branching_energy,
                   branching, continuum_energy, continuum_xs, continuum_dist)

    @classmethod
    def from_alphanso(cls, zaid):
        """Take the (alpha,n) data of a target nuclide from ALPHANSO.

        Uses the data selection of the installed ALPHANSO package (its
        evaluation hierarchy and overrides) and its data directory.

        Parameters
        ----------
        zaid : int
            Target ZAID (Z*1000 + A)

        Returns
        -------
        AlphaNTarget or None
            None if ALPHANSO has no usable data for the nuclide

        """
        from alphanso.parsers import (get_an_xs, get_branching_info,
                                      get_continuum_info)
        xs = get_an_xs(zaid)
        if not xs:
            return None
        info = get_branching_info(zaid)
        if not info or info[0] is None or not info[1] or not info[2]:
            return None
        q_value, levels, branching = info
        e = np.array(sorted(xs))
        s = np.array([xs[x] for x in e])
        be = np.array(sorted(branching))
        bt = np.array([np.asarray(branching[x], dtype=float)[:len(levels)]
                       for x in be])
        if bt.shape[1] < len(levels):
            bt = np.pad(bt, ((0, 0), (0, len(levels) - bt.shape[1])))
        cxs, cdist = get_continuum_info(zaid)
        ce = cs = dist = None
        if cxs:
            ce = np.array(sorted(cxs))
            cs = np.array([cxs[x] for x in ce]) * 1.0
            ce = ce * 1e6
        if cdist:
            dist = []
            for ein in sorted(cdist):
                pairs = np.asarray(cdist[ein], dtype=float)
                dist.append((ein * 1e6, pairs[:, 0] * 1e6, pairs[:, 1] * 1e-6))
        name = gnds_name(zaid // 1000, zaid % 1000)
        return cls(name, e * 1e6, s, q_value * 1e6, np.asarray(levels) * 1e6,
                   be * 1e6, bt, ce, cs, dist)

    # ------------------------------------------------------------- HDF5
    def to_hdf5(self, group):
        g = group.create_group(self.name)
        g.attrs['Z'] = self.Z
        g.attrs['A'] = self.A
        g.attrs['q_value'] = self.q_value
        g.create_dataset('energy', data=self.energy)
        g.create_dataset('xs', data=self.xs)
        g.create_dataset('levels', data=self.levels)
        g.create_dataset('branching_energy', data=self.branching_energy)
        g.create_dataset('branching', data=self.branching)
        if self.continuum_xs is not None:
            c = g.create_group('continuum')
            c.create_dataset('energy', data=self.continuum_energy)
            c.create_dataset('xs', data=self.continuum_xs)
            if self.continuum_dist:
                ein = np.array([d[0] for d in self.continuum_dist])
                offsets = np.cumsum([0] + [len(d[1]) for d in
                                           self.continuum_dist])
                c.create_dataset('dist_energy_in', data=ein)
                c.create_dataset('dist_offsets', data=offsets)
                c.create_dataset('dist_energy_out', data=np.concatenate(
                    [d[1] for d in self.continuum_dist]))
                c.create_dataset('dist_pdf', data=np.concatenate(
                    [d[2] for d in self.continuum_dist]))

    @classmethod
    def from_hdf5(cls, group):
        name = group.name.split('/')[-1]
        ce = cs = dist = None
        if 'continuum' in group:
            c = group['continuum']
            ce = c['energy'][()]
            cs = c['xs'][()]
            if 'dist_energy_in' in c:
                ein = c['dist_energy_in'][()]
                off = c['dist_offsets'][()]
                eo = c['dist_energy_out'][()]
                pdf = c['dist_pdf'][()]
                dist = [(ein[i], eo[off[i]:off[i + 1]], pdf[off[i]:off[i + 1]])
                        for i in range(len(ein))]
        return cls(name, group['energy'][()], group['xs'][()],
                   group.attrs['q_value'], group['levels'][()],
                   group['branching_energy'][()], group['branching'][()],
                   ce, cs, dist)


def _sum_tables(tables):
    """Sum (energy, value) tables on the union of their grids"""
    grid = np.unique(np.concatenate([t[0] for t in tables]))
    total = np.zeros_like(grid)
    for e, s in tables:
        total += np.maximum(np.interp(grid, e, s, left=0.0, right=0.0), 0.0)
    return grid, total


def _branching_table(level_xs):
    """Branching fractions of the levels on the union of their grids"""
    grid = np.unique(np.concatenate([e for e, _ in level_xs]))
    table = np.array([np.maximum(np.interp(grid, e, s, left=0.0, right=0.0),
                                 0.0) for e, s in level_xs]).T
    total = table.sum(axis=1)
    keep = total > 0.0
    return grid[keep], table[keep] / total[keep, None]


def _endf_continuum_dist(ev):
    """Neutron energy distribution of MT=91 from MF=6, or None"""
    if (6, 91) not in ev.section:
        return None
    try:
        rx = openmc.data.Reaction.from_endf(ev, 91)
    except Exception:
        return None
    for p in rx.products:
        if p.particle != 'neutron' or not p.distribution:
            continue
        d = p.distribution[0]
        energy = getattr(d, 'energy', None)
        eout = getattr(d, 'energy_out', None)
        if energy is None or eout is None:
            return None
        dist = []
        for ein, f in zip(energy, eout):
            x = np.asarray(f.x, dtype=float)
            pdf = np.asarray(f.p, dtype=float)
            if len(x) > 1:
                dist.append((float(ein), x, pdf))
        return dist or None
    return None


# --------------------------------------------------------------------------
# Library of (alpha,n) data, stopping powers and spontaneous fission data
# --------------------------------------------------------------------------

class AlphaNLibrary(Mapping):
    """(alpha,n) target data, alpha stopping powers and spontaneous fission
    parameters used to compute neutron source terms.

    The library behaves as a mapping from target nuclide names to
    :class:`AlphaNTarget` objects.

    Parameters
    ----------
    targets : dict of str to AlphaNTarget
        (alpha,n) data of the target nuclides
    stopping : dict of str to tuple of numpy.ndarray
        Stopping cross section of the elements per atom, as (energy [eV],
        stopping [eV cm^2]) keyed by element symbol
    stopping_nuclides : dict of str to tuple of numpy.ndarray, optional
        Nuclide-specific stopping cross sections overriding the element
        values (e.g. the data the Parvu et al. yields were adjusted with)
    spontaneous_fission : dict of str to dict, optional
        Spontaneous fission data of the nuclides: 'nubar' and the Watt
        parameters 'watt_a' [eV] and 'watt_b' [1/eV]
    description : str, optional
        Origin of the data

    """

    def __init__(self, targets, stopping, stopping_nuclides=None,
                 spontaneous_fission=None, description=''):
        self.targets = dict(targets)
        self.stopping = dict(stopping)
        self.stopping_nuclides = dict(stopping_nuclides or {})
        self.spontaneous_fission = dict(spontaneous_fission or {})
        self.description = description

    def __getitem__(self, name):
        return self.targets[name]

    def __iter__(self):
        return iter(self.targets)

    def __len__(self):
        return len(self.targets)

    def __repr__(self):
        return (f'<AlphaNLibrary: {len(self.targets)} targets, '
                f'{len(self.stopping)} elements>')

    def stopping_power(self, nuclide, energy):
        """Stopping cross section per atom of a nuclide [eV cm^2].

        Parameters
        ----------
        nuclide : str
            Name of the nuclide
        energy : numpy.ndarray
            Alpha energies [eV]

        Returns
        -------
        numpy.ndarray

        """
        if nuclide in self.stopping_nuclides:
            e, s = self.stopping_nuclides[nuclide]
        else:
            symbol = ATOMIC_SYMBOL[zam(nuclide)[0]]
            if symbol not in self.stopping:
                z = ATOMIC_NUMBER[symbol]
                avail = sorted(ATOMIC_NUMBER[x] for x in self.stopping)
                near = min(avail, key=lambda x: abs(x - z))
                warn(f'No alpha stopping power for {symbol}; using '
                     f'{ATOMIC_SYMBOL[near]}.')
                symbol = ATOMIC_SYMBOL[near]
            e, s = self.stopping[symbol]
        # Constant extrapolation outside the table, as ALPHANSO
        return np.interp(energy, e, s)

    # ------------------------------------------------------------- HDF5
    def export_to_hdf5(self, path):
        """Write the library to an HDF5 file.

        Parameters
        ----------
        path : path-like
            File to write

        """
        with h5py.File(path, 'w') as f:
            f.attrs['filetype'] = np.bytes_('data_alpha_n')
            f.attrs['version'] = np.array(_VERSION)
            f.attrs['description'] = np.bytes_(self.description)
            t = f.create_group('targets')
            for name in sorted(self.targets, key=lambda n: zam(n)):
                self.targets[name].to_hdf5(t)
            for key, table in (('stopping', self.stopping),
                               ('stopping_nuclides', self.stopping_nuclides)):
                g = f.create_group(key)
                for name, (e, s) in table.items():
                    h = g.create_group(name)
                    h.create_dataset('energy', data=e)
                    h.create_dataset('stopping', data=s)
            g = f.create_group('spontaneous_fission')
            for name, params in self.spontaneous_fission.items():
                h = g.create_group(name)
                for key, value in params.items():
                    h.attrs[key] = value

    @classmethod
    def from_hdf5(cls, path):
        """Read a library written by :meth:`export_to_hdf5`.

        Parameters
        ----------
        path : path-like
            HDF5 file

        Returns
        -------
        AlphaNLibrary

        """
        with h5py.File(path, 'r') as f:
            if f.attrs.get('filetype', b'') != b'data_alpha_n':
                raise DataError(f'{path} is not an (alpha,n) data library.')
            targets = {n: AlphaNTarget.from_hdf5(g)
                       for n, g in f['targets'].items()}
            tables = {}
            for key in ('stopping', 'stopping_nuclides'):
                tables[key] = {n: (g['energy'][()], g['stopping'][()])
                               for n, g in f[key].items()}
            sf = {n: dict(g.attrs) for n, g in
                  f['spontaneous_fission'].items()}
            description = f.attrs['description'].decode()
        return cls(targets, tables['stopping'], tables['stopping_nuclides'],
                   sf, description)

    @classmethod
    def from_alphanso(cls, elements=range(1, 101), targets=None):
        """Convert the data of an ALPHANSO installation to a library.

        Requires the ``alphanso`` package and its nuclear data (directory
        given by the ``ALPHANSO_DATA_DIR`` environment variable or the
        ALPHANSO cache). The (alpha,n) data follow ALPHANSO's selection of
        evaluations (ENDF/B-VIII.1, JENDL-5, Parvu et al., TENDL-2023).

        Stopping powers are stored per atom of each element: ALPHANSO's
        ASTAR and SRIM tables, given per gram of the element, are converted
        with the standard atomic weight (ALPHANSO itself uses the mass of
        the nuclide), and the Ziegler coefficients of SOURCES-4C are used for
        Z > 92. The targets whose (alpha,n) data come from the SOURCES tape
        of Parvu et al. keep the SOURCES stopping power ALPHANSO uses with
        them.

        Parameters
        ----------
        elements : iterable of int
            Atomic numbers of the elements whose stopping powers are stored
        targets : iterable of int, optional
            ZAIDs of the targets; default all naturally occurring nuclides

        Returns
        -------
        AlphaNLibrary

        """
        import alphanso
        from alphanso import atomic_data_loader as adl
        from alphanso import parsers
        from alphanso.data_manager import DATA_VERSION, get_data_dir

        if targets is None:
            targets = []
            for z in range(1, 101):
                targets += list(adl.get_natural_isotopes(z) or [])
        lib_targets = {}
        for zaid in targets:
            try:
                t = AlphaNTarget.from_alphanso(int(zaid))
            except Exception as e:  # incomplete evaluations
                warn(f'Skipping target {zaid}: {e}')
                t = None
            if t is not None:
                lib_targets[t.name] = t

        # Element stopping powers per atom
        stopping, stopping_nuclides = {}, {}
        for z in elements:
            symbol = ATOMIC_SYMBOL[z]
            ref = _reference_zaid(z, adl)
            if ref is None:
                continue
            try:
                table = parsers.get_stopping_power(ref)
            except Exception:
                table = None
            if not table:
                continue
            e = np.array(sorted(table))
            s = np.array([table[x] for x in e])
            if z <= 92:
                # per gram of the element -> per atom with the element mass
                m_ref = adl.atomic_data.get_atomic_mass(ref)
                try:
                    m_el = atomic_weight(symbol)
                except Exception:
                    m_el = m_ref
                s = s * m_el / m_ref
            stopping[symbol] = (e * 1e6, s * 1e6)

        # Targets with the SOURCES data of Parvu et al.
        for name, t in lib_targets.items():
            zaid = t.Z * 1000 + t.A
            if parsers._should_use_sources_for_an_xs(zaid):
                table = parsers.get_stopping_power(zaid)
                e = np.array(sorted(table))
                s = np.array([table[x] for x in e])
                stopping_nuclides[name] = (e * 1e6, s * 1e6)

        # Spontaneous fission
        sf = {}
        for z in range(90, 101):
            for a in range(226, 258):
                zaid = z * 1000 + a
                try:
                    rate, _, p = parsers.get_decay_spectrum(
                        zaid, decay_mode='sf', return_params=True)
                except Exception:
                    continue
                if rate and p and p.get('nubar', 0.0) > 0.0:
                    sf[gnds_name(z, a)] = {
                        'nubar': float(p['nubar']),
                        'watt_a': float(p.get('watt_a', 0.0)) * 1e6,
                        'watt_b': float(p.get('watt_b', 0.0)) * 1e-6}

        version = getattr(alphanso, '__version__', '')
        desc = (f'Converted from ALPHANSO {version} data v{DATA_VERSION} '
                f'({get_data_dir()})')
        return cls(lib_targets, stopping, stopping_nuclides, sf, desc)


def _reference_zaid(z, adl):
    """Most abundant natural isotope, else a long-lived one"""
    natural = adl.get_natural_isotopes(z) or []
    if natural:
        return max(natural, key=lambda i: adl.get_natural_abundance(i) or 0.0)
    long_lived = {43: 43098, 61: 61145, 84: 84209, 85: 85210, 86: 86222,
                  87: 87223, 88: 88226, 89: 89227, 91: 91231, 93: 93237,
                  94: 94239, 95: 95241, 96: 96244, 97: 97247, 98: 98251,
                  99: 99252, 100: 100257}
    return long_lived.get(z)


_LIBRARY = {}


def get_alpha_n_library(path=None):
    """Load an (alpha,n) data library (cached).

    Parameters
    ----------
    path : path-like, optional
        HDF5 library; defaults to ``openmc.config['alpha_n_library']``

    Returns
    -------
    AlphaNLibrary

    """
    if path is None:
        path = openmc.config.get('alpha_n_library')
        if path is None:
            raise DataError(
                "An (alpha,n) data library must be given or specified with "
                "openmc.config['alpha_n_library'].")
    path = Path(path).resolve()
    if path not in _LIBRARY:
        _LIBRARY[path] = AlphaNLibrary.from_hdf5(path)
    return _LIBRARY[path]


# --------------------------------------------------------------------------
# Decay alpha spectra
# --------------------------------------------------------------------------

_DECAY_ALPHA_ENERGY = {}


def decay_alpha_energy(nuclide):
    """Energy distribution of the alpha particles emitted in the decay of a
    nuclide.

    This function relies on the decay sources of a depletion chain, given
    with openmc.config['chain_file'].

    Parameters
    ----------
    nuclide : str
        Name of the nuclide, e.g. 'Pu238'

    Returns
    -------
    openmc.stats.Univariate or None
        Distribution of alpha energies [eV]; the probabilities are
        intensities in [Bq/atom] (decay constant times line intensity)

    """
    if not _DECAY_ALPHA_ENERGY:
        chain_file = openmc.config.get('chain_file')
        if chain_file is None:
            raise DataError(
                "A depletion chain file must be specified with "
                "openmc.config['chain_file'] in order to load decay data.")
        from openmc.deplete import Chain
        chain = Chain.from_xml(chain_file)
        for nuc in chain.nuclides:
            if 'alpha' in nuc.sources:
                _DECAY_ALPHA_ENERGY[nuc.name] = nuc.sources['alpha']
            _SF_RATE[nuc.name] = (
                np.log(2.0) / nuc.half_life * sum(
                    m.branching_ratio for m in nuc.decay_modes
                    if m.type == 'sf')
                if nuc.half_life else 0.0)
        if not _DECAY_ALPHA_ENERGY:
            warn(f"Chain file '{chain_file}' has no decay alpha sources.")
    return _DECAY_ALPHA_ENERGY.get(nuclide)


_SF_RATE = {}


def _sf_rate(nuclide):
    """Spontaneous fission rate per atom [1/s] from the chain"""
    decay_alpha_energy(nuclide)
    return _SF_RATE.get(nuclide, 0.0)


# --------------------------------------------------------------------------
# Thick-target yield and spectrum
# --------------------------------------------------------------------------

def _cumulative_integral(x, y, points):
    """Exact integral of the lin-lin function (x, y) from x[0] to points"""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) *
                                           np.diff(x))])
    p = np.clip(points, x[0], x[-1])
    i = np.clip(np.searchsorted(x, p, side='right') - 1, 0, len(x) - 2)
    dx = x[i + 1] - x[i]
    t = np.where(dx > 0.0, (p - x[i]) / np.where(dx > 0.0, dx, 1.0), 0.0)
    slope = y[i + 1] - y[i]
    return cum[i] + dx * t * (y[i] + 0.5 * slope * t)


def _box_overlap(lo, hi, e_min, e_max):
    """Fraction of uniform distributions on [e_min, e_max] in each bin
    [lo, hi]; shape (len(e_min), len(lo))"""
    width = np.where(e_max > e_min, e_max - e_min, 1.0)
    ov = (np.minimum(hi[None, :], e_max[:, None]) -
          np.maximum(lo[None, :], e_min[:, None]))
    return np.maximum(ov, 0.0) / width[:, None]


def _kinematic_limits(e_alpha, q, m_res):
    """Lab-frame limits of the neutron energy for an alpha of energy e_alpha
    (two-body reaction, isotropic in the centre of mass); masses in [u]."""
    ma, mn = _ALPHA_MASS, _NEUTRON_MASS
    t1 = np.sqrt(ma * mn * e_alpha) / (mn + m_res)
    t2 = ma * mn * e_alpha / (mn + m_res)**2
    t3 = (m_res * e_alpha + m_res * q - ma * e_alpha) / (mn + m_res)
    arg = t2 + t3
    root = np.sqrt(np.maximum(arg, 0.0))
    e_max = (t1 + root)**2
    # Below e90 both roots are forward (neutrons only forward in the lab)
    e90 = np.where(m_res > ma, -q * m_res / (m_res - ma), np.inf)
    e_min = np.where(e_alpha <= e90, t1 - root, root - t1)**2
    valid = (arg >= 0.0) & (e_max > e_min)
    return e_min, e_max, valid


def _step_spectra(target, fraction, grid, eps, bins):
    """Neutrons per alpha emitted in each slowing-down step [grid[k],
    grid[k+1]] on the target, per bin; shape (n_steps, n_bins)"""
    lo, hi = bins[:-1], bins[1:]
    mid = 0.5 * (grid[:-1] + grid[1:])
    # Exact integral of sigma over the step, divided by the stopping at the
    # midpoint (the stopping power varies slowly)
    sig_int = np.diff(_cumulative_integral(target.energy, target.xs, grid))
    p = fraction * sig_int * _BARN / eps
    out = np.zeros((len(mid), len(lo)))
    if not np.any(p > 0.0):
        return out

    sigma_mid = np.interp(mid, target.energy, target.xs, left=0.0, right=0.0)
    f91 = np.zeros_like(mid)
    if target.continuum_xs is not None:
        s91 = np.interp(mid, target.continuum_energy, target.continuum_xs,
                        left=0.0, right=0.0)
        f91 = np.where(sigma_mid > 0.0,
                       np.minimum(s91 / np.where(sigma_mid > 0, sigma_mid, 1),
                                  1.0), 0.0)

    m_res = atomic_mass(target.residual)
    # Discrete levels
    for m, level in enumerate(target.levels):
        b = np.interp(mid, target.branching_energy, target.branching[:, m])
        w = p * (1.0 - f91) * b
        if not np.any(w > 0.0):
            continue
        e_min, e_max, valid = _kinematic_limits(mid, target.q_value - level,
                                                m_res)
        w = np.where(valid, w, 0.0)
        out += w[:, None] * _box_overlap(lo, hi, e_min, e_max)

    # Continuum
    w = p * f91
    if np.any(w > 0.0):
        if target.continuum_dist:
            out += w[:, None] * _continuum_matrix(target.continuum_dist, mid,
                                                  lo, hi)
        else:
            _, e_max, valid = _kinematic_limits(mid, target.q_value, m_res)
            w = np.where(valid, w, 0.0)
            out += w[:, None] * _box_overlap(lo, hi, np.zeros_like(e_max),
                                             e_max)
    return out


def _continuum_matrix(dist, energies, lo, hi):
    """Bin probabilities of the tabulated continuum distribution, linear
    interpolation in the alpha energy; shape (len(energies), len(lo))"""
    ein = np.array([d[0] for d in dist])
    cdfs = []
    for _, x, pdf in dist:
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) *
                                               np.diff(x))])
        total = cdf[-1] if cdf[-1] > 0.0 else 1.0
        cdfs.append((x, cdf / total))
    probs = np.array([np.interp(hi, x, c, left=0.0, right=1.0) -
                      np.interp(lo, x, c, left=0.0, right=1.0)
                      for x, c in cdfs])
    out = np.zeros((len(energies), len(lo)))
    above = energies >= ein[0]
    j = np.clip(np.searchsorted(ein, energies, side='right') - 1, 0,
                max(len(ein) - 2, 0))
    if len(ein) == 1:
        out[above] = probs[0]
        return out
    t = np.clip((energies - ein[j]) / (ein[j + 1] - ein[j]), 0.0, 1.0)
    out[above] = ((1.0 - t[above, None]) * probs[j[above]] +
                  t[above, None] * probs[j[above] + 1])
    return out



class _Medium:
    """Slowing down of alpha particles in a material on a common energy
    grid: stopping, range and cumulative thick-target neutron spectra.

    Parameters
    ----------
    densities : dict of str to float
        Atom densities [atom/b-cm] (or fractions when only the per-atom
        quantities are used)
    library : AlphaNLibrary
    grid : numpy.ndarray
        Alpha energy grid [eV] starting at 0, uniformly spaced
    bins : numpy.ndarray
        Neutron energy bin edges [eV]
    neutrons : bool
        Whether to tabulate the neutron spectra

    """

    def __init__(self, densities, library, grid, bins, neutrons=True):
        total = sum(densities.values())
        if total <= 0.0:
            raise ValueError('The composition has no atoms.')
        self.atoms = 1e24 * total             # [atom/cm3] for densities
        fractions = {n: x / total for n, x in densities.items() if x > 0.0}
        self.grid = grid
        self.step = grid[1] - grid[0]
        mid = 0.5 * (grid[:-1] + grid[1:])
        self.eps = sum(f * library.stopping_power(n, mid)
                       for n, f in fractions.items())
        if np.any(self.eps <= 0.0):
            raise DataError('The stopping power of the material is not '
                            'positive.')
        # Range per atom density [cm * atom/cm3] at the grid points
        self.range = np.concatenate([[0.0], np.cumsum(self.step / self.eps)])
        self.per_step = self.cum = None
        if neutrons:
            per_step = np.zeros((len(mid), len(bins) - 1))
            for nuc, f in fractions.items():
                if nuc in library.targets:
                    per_step += _step_spectra(library.targets[nuc], f, grid,
                                              self.eps, bins)
            self.per_step = per_step
            self.cum = np.vstack([np.zeros(len(bins) - 1),
                                  np.cumsum(per_step, axis=0)])

    def _index(self, energy):
        x = np.clip(energy / self.step, 0.0, len(self.eps))
        k = np.minimum(np.floor(x).astype(int), len(self.eps) - 1)
        return k, x - k

    def spectrum(self, energy):
        """Thick-target neutron spectra of alphas of the given energies
        (neutrons per alpha in each bin); shape (len(energy), n_bins)"""
        k, frac = self._index(np.asarray(energy, dtype=float))
        return self.cum[k] + frac[:, None] * self.per_step[k]

    def residual_energy(self, energy, thickness):
        """Energy after a path [cm] in the material (0 if stopped)"""
        k, frac = self._index(np.asarray(energy, dtype=float))
        r = self.range[k] + frac * (self.range[k + 1] - self.range[k])
        r = r - thickness * self.atoms
        e = np.interp(r, self.range, self.grid)
        return np.where(r > 0.0, e, 0.0)


def _check_inputs(library, energy_bins, step):
    if not isinstance(library, AlphaNLibrary):
        library = get_alpha_n_library(library)
    if energy_bins is None:
        energy_bins = np.linspace(0.0, 20.0e6, 201)
    cv.check_greater_than('step', step, 0.0)
    return library, np.asarray(energy_bins, dtype=float)


def _grid(e_top, step):
    n_steps = max(int(ceil(e_top / step)), 10)
    return np.linspace(0.0, e_top, n_steps + 1)


def alpha_n_yield(composition, alpha_energies, alpha_intensities=None,
                  library=None, energy_bins=None, step=5.0e3):
    """Thick-target (alpha,n) neutron yield and spectrum.

    Parameters
    ----------
    composition : dict of str to float
        Atom fractions (or densities) of the nuclides of the material in
        which the alpha particles stop
    alpha_energies : Real or Iterable of Real
        Initial alpha energies [eV]
    alpha_intensities : Iterable of Real, optional
        Number of alpha particles at each energy (e.g. emission rates);
        default one each
    library : AlphaNLibrary or path-like, optional
        (alpha,n) data; defaults to ``openmc.config['alpha_n_library']``
    energy_bins : Iterable of Real, optional
        Neutron energy bin edges [eV]; default 0 to 20 MeV in 0.1 MeV bins
    step : float
        Width of the slowing-down steps [eV]

    Returns
    -------
    float
        Number of neutrons produced (per alpha for unit intensities)
    numpy.ndarray
        Neutrons in each energy bin

    """
    library, bins = _check_inputs(library, energy_bins, step)
    energies = np.atleast_1d(np.asarray(alpha_energies, dtype=float))
    if alpha_intensities is None:
        intensities = np.ones_like(energies)
    else:
        intensities = np.atleast_1d(np.asarray(alpha_intensities,
                                               dtype=float))
    keep = (energies > 0.0) & (intensities != 0.0)
    energies, intensities = energies[keep], intensities[keep]
    if len(energies) == 0:
        return 0.0, np.zeros(len(bins) - 1)

    # An alpha of energy E produces the neutrons of all slowing-down steps
    # below E
    medium = _Medium(composition, library, _grid(energies.max(), step), bins)
    spectrum = intensities @ medium.spectrum(energies)
    return float(spectrum.sum()), spectrum


def _alpha_lines(densities, emits=None):
    """Alpha emission lines of a composition: energies [eV] and rates
    [alpha/s/cm3] for atom densities in [atom/b-cm]"""
    energies, rates = [], []
    for nuc, n in densities.items():
        if n <= 0.0 or (emits is not None and not emits(nuc)):
            continue
        dist = decay_alpha_energy(nuc)
        if dist is None:
            continue
        for d, w in _discrete_components(dist):
            energies.append(np.asarray(d.x, dtype=float))
            rates.append(1e24 * n * w * np.asarray(d.p, dtype=float))
    if not energies:
        return np.zeros(0), np.zeros(0)
    return np.concatenate(energies), np.concatenate(rates)


def _discrete_components(dist):
    """Discrete parts of a distribution with their weights"""
    if isinstance(dist, openmc.stats.Discrete):
        return [(dist, 1.0)]
    if isinstance(dist, openmc.stats.Mixture):
        out = []
        for p, d in zip(dist.probability, dist.distribution):
            out += [(dd, w * p) for dd, w in _discrete_components(d)]
        return out
    warn(f'Ignoring a non-discrete alpha spectrum ({type(dist)}).')
    return []


class AlphaNInterfaceResult:
    """(alpha,n) neutrons produced by the alpha particles crossing the
    interface of a source region, per unit area of the interface.

    Attributes
    ----------
    energy_bins : numpy.ndarray
        Neutron energy bin edges [eV]
    alpha_current : float
        Alpha particles entering the first layer (or the target) [1/s/cm2]
    layers : list of numpy.ndarray
        Neutrons produced in each intermediate layer [n/s/cm2 per bin]
    target : numpy.ndarray
        Neutrons produced in the target [n/s/cm2 per bin]
    spectrum : numpy.ndarray
        Total of all regions [n/s/cm2 per bin]
    neutron_yield : float
        Total neutron production [n/s/cm2]

    """

    def __init__(self, energy_bins, alpha_current, layers, target):
        self.energy_bins = energy_bins
        self.alpha_current = alpha_current
        self.layers = layers
        self.target = target

    @property
    def spectrum(self):
        return self.target + sum(self.layers, np.zeros_like(self.target))

    @property
    def neutron_yield(self):
        return float(self.spectrum.sum())

    def __repr__(self):
        parts = ', '.join(f'{x.sum():.4e}' for x in self.layers)
        return (f'<AlphaNInterfaceResult: {self.neutron_yield:.4e} n/s/cm2 '
                f'(layers [{parts}], target {self.target.sum():.4e})>')

    def distribution(self, region='total'):
        """Neutron energy distribution of a region.

        Parameters
        ----------
        region : 'total', 'target' or int
            Region; an integer selects an intermediate layer

        Returns
        -------
        openmc.stats.Tabular
            Histogram whose integral is the yield [n/s/cm2]

        """
        if region == 'total':
            s = self.spectrum
        elif region == 'target':
            s = self.target
        else:
            s = self.layers[region]
        return openmc.stats.Tabular(
            self.energy_bins, np.append(s / np.diff(self.energy_bins), 0.0),
            interpolation='histogram')


def alpha_n_interface(source, target, layers=(), library=None,
                      energy_bins=None, n_angles=64, step=5.0e3,
                      exclude_nuclides=None, include_nuclides=None):
    """(alpha,n) neutrons produced next to an alpha-emitting region.

    The source occupies a half space and emits alpha particles uniformly
    and isotropically (decay alpha spectra of the depletion chain). The
    alpha particles that leave it cross the intermediate layers (planar,
    of given thicknesses) and stop in the target, which is also a half
    space; the neutrons produced in the layers and in the target are
    returned per unit area of the interface. Neutrons produced inside the
    source are not included (see :meth:`openmc.Material.get_alpha_n_source`).

    The alpha particles reaching the interface with a residual range r in
    the source and direction cosine mu are distributed as (S/2) mu dmu dr,
    with S the emission rate per volume (S/4 in total per unit range, as in
    SOURCES-4C). They travel in straight lines with continuous slowing
    down; in a layer of thickness t the path is t/mu and the neutrons
    produced are the difference of the thick-target spectra of the layer at
    the entry and exit energies.

    Parameters
    ----------
    source : openmc.Material
        Alpha-emitting material
    target : openmc.Material
        Material in which the alpha particles stop
    layers : Iterable of tuple of openmc.Material and float
        Intermediate layers as (material, thickness [cm]), from the source
        to the target
    library : AlphaNLibrary or path-like, optional
        (alpha,n) data; defaults to ``openmc.config['alpha_n_library']``
    energy_bins : Iterable of float, optional
        Neutron energy bin edges [eV]; default 0 to 20 MeV in 0.1 MeV bins
    n_angles : int
        Number of Gauss-Legendre points of the direction cosine (used with
        intermediate layers)
    step : float
        Width of the slowing-down steps [eV]
    exclude_nuclides, include_nuclides : list of str, optional
        Alpha emitters of the source to exclude or to use exclusively

    Returns
    -------
    AlphaNInterfaceResult

    """
    library, bins = _check_inputs(library, energy_bins, step)
    if exclude_nuclides is not None and include_nuclides is not None:
        raise ValueError("Cannot specify both exclude_nuclides and "
                         "include_nuclides")
    layers = [(m, float(t)) for m, t in layers]
    for _, t in layers:
        cv.check_greater_than('layer thickness', t, 0.0, equality=True)

    def emits(nuc):
        if exclude_nuclides is not None and nuc in exclude_nuclides:
            return False
        return include_nuclides is None or nuc in include_nuclides

    src = source.get_nuclide_atom_densities()
    e_alpha, rates = _alpha_lines(src, emits)
    nb = len(bins) - 1
    if len(e_alpha) == 0:
        return AlphaNInterfaceResult(bins, 0.0, [np.zeros(nb)] * len(layers),
                                     np.zeros(nb))
    grid = _grid(e_alpha.max(), step)
    medium_a = _Medium(src, library, grid, bins, neutrons=False)
    media = [_Medium(m.get_nuclide_atom_densities(), library, grid, bins)
             for m, _ in layers]
    medium_c = _Medium(target.get_nuclide_atom_densities(), library, grid,
                       bins)

    # Alpha particles reaching the interface per unit energy, integrated
    # over the direction: sum_l S_l / 4 / S_A(E) for E < E_l. On each
    # slowing-down step, the fraction of the step below each line counts.
    lo = grid[:-1]
    below = np.clip((e_alpha[None, :] - lo[:, None]) / medium_a.step, 0.0,
                    1.0)
    lin_stop = medium_a.atoms * medium_a.eps          # [eV/cm]
    weight = (below @ rates) * medium_a.step / lin_stop / 4.0
    # Energy of the alpha particles on each step (centre of the part of the
    # step below the line is approximated by the step midpoint)
    energy = 0.5 * (grid[:-1] + grid[1:])
    alpha_current = float(weight.sum())

    layer_spectra = [np.zeros(nb) for _ in layers]
    if not layers:
        target_spectrum = weight @ medium_c.spectrum(energy)
    else:
        # Gauss-Legendre on (0, 1) for the direction cosine, with the
        # distribution 2 mu dmu (normalized)
        x, w = np.polynomial.legendre.leggauss(n_angles)
        mu = 0.5 * (x + 1.0)
        w_mu = 0.5 * w * 2.0 * mu
        target_spectrum = np.zeros(nb)
        for m, wm in zip(mu, w_mu):
            e = energy
            for i, ((_, t), med) in enumerate(zip(layers, media)):
                e_out = med.residual_energy(e, t / m)
                layer_spectra[i] += wm * (weight @ (med.spectrum(e) -
                                                    med.spectrum(e_out)))
                e = e_out
            target_spectrum += wm * (weight @ medium_c.spectrum(e))
    return AlphaNInterfaceResult(bins, alpha_current, layer_spectra,
                                 target_spectrum)


def _watt_bins(bins, a, b):
    """Fraction of a Watt spectrum exp(-E/a) sinh(sqrt(bE)) in each bin"""
    e_max = max(bins[-1], 60.0 * a)
    x = np.concatenate([[0.0], np.geomspace(1.0e-5, e_max, 20000)])
    f = np.exp(-x / a) * np.sinh(np.sqrt(b * x))
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) *
                                           np.diff(x))])
    cdf /= cdf[-1]
    return np.diff(np.interp(bins, x, cdf))
