"""Primary knock-on atom (PKA) spectra.

A PKA is an atom of the material set in motion by an incident particle:
the target nucleus in elastic and inelastic scattering, the residual nucleus
and the emitted light particles of nuclear reactions. The PKA spectrum of a
reaction channel is the recoil matrix :math:`\\sigma(g \\to h)` (incident
group g to recoil-energy group h) folded with the flux,

.. math::

    P_h = \\sum_g \\sigma(g \\to h)\\, \\phi_g,

in PKAs per second per target atom. Recoil matrices are read from the
NJOY-processed files distributed for SPECTRA-PKA, or built for light ions
from Coulomb scattering and from the residual energy distributions of
ENDF-6 evaluations (MF6). Spectra are summed by recoil nuclide and element
with the atom fractions of a material, e.g. at each step of a depletion,
and converted to damage energy (Robinson partition) and NRT dpa.
"""

from __future__ import annotations

import io
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

import openmc
import openmc.data
from openmc.checkvalue import PathLike
from .activation import (PROJECTILE_SYMBOL, PROJECTILE_ZA, _emitted_particles,
                         _PARTICLE_ZA, _NOT_NUCLIDES, LIGHT_NUCLIDES)
from .damage import (_IONS, _AMU_EV, _E2, _BOHR, _TF_LAMBDA, _TF_M, _TF_Q,
                     _nrt, _robinson, displacement_energy, NRT_EFFICIENCY)

__all__ = ['PKAChannel', 'PKAData', 'PKAResult', 'pka_spectra',
           'rebin_flux']

_NEUTRON_MASS_EV = 939.56542052e6
_LIGHT_NAMES = {'proton': 'H1', 'deuteron': 'H2', 'triton': 'H3',
                'helion': 'He3', 'alpha': 'He4'}


@dataclass
class PKAChannel:
    """Recoil matrix of one reaction channel

    Attributes
    ----------
    label : str
        Description, e.g. '(n,a) recoil matrix'
    mt : int
        ENDF reaction number (0 if not applicable)
    recoil : str or None
        Recoiling nuclide, e.g. 'Sr87'; None if unknown (e.g. MT 5)
    rows, cols : numpy.ndarray
        Incident and recoil group indices of the non-zero elements
    values : numpy.ndarray
        Recoil cross section [b] from incident group rows[k] to recoil
        group cols[k]

    """
    label: str
    mt: int
    recoil: str | None
    rows: np.ndarray
    cols: np.ndarray
    values: np.ndarray

    def fold(self, flux, n_recoil):
        """PKA spectrum for a flux on the incident groups"""
        return np.bincount(self.cols, self.values * flux[self.rows],
                           minlength=n_recoil)


@dataclass
class PKAData:
    """Recoil matrices of one target nuclide for one projectile

    Attributes
    ----------
    target : str
        Target nuclide
    projectile : str
        Incident particle
    incident_edges, recoil_edges : numpy.ndarray
        Group boundaries [eV] of the incident and recoil energies
    channels : list of PKAChannel
        Recoil matrices

    """
    target: str
    projectile: str
    incident_edges: np.ndarray
    recoil_edges: np.ndarray
    channels: list = field(default_factory=list)

    @classmethod
    def from_spectra_pka(cls, filename: PathLike, target: str,
                         projectile: str = 'neutron',
                         capture_estimate: bool = True) -> PKAData:
        """Read the NJOY recoil matrices distributed for SPECTRA-PKA

        Each block starts with a header '<label> <kind> matrix MT ... nE+1
        nE ...' followed (in the first block of a file) by the nE+1 group
        boundaries [MeV], used for the incident and recoil energies, and by
        rows 'incident group, recoil group, cross section [b], P1'. A final
        '(n,g) cross section' block gives the capture cross section by
        group, from which the recoil of capture is estimated (see
        :meth:`add_capture_estimate`).

        Parameters
        ----------
        filename : PathLike
            File, e.g. 'W184s.asc'
        target : str
            Target nuclide, e.g. 'W184'
        projectile : str
            Incident particle of the data
        capture_estimate : bool
            Add the estimated recoil spectrum of radiative capture

        """
        header = re.compile(r'^\s*(\S.*?)\s+(proton|alpha|recoil|deuteron|'
                            r'triton|helion|cross)\s+(matrix|section)\s+'
                            r'(\d+)\s+(\S+)\s+(\d+)\s+(\d+)')
        lines = open(filename).read().splitlines()
        blocks = []
        for i, line in enumerate(lines):
            m = header.match(line)
            if m:
                blocks.append((i, m.group(1), m.group(2), int(m.group(4)),
                               int(m.group(6))))
        if not blocks:
            raise ValueError(f'{filename}: no recoil matrix found.')
        n_bounds = blocks[0][4]
        n_rows_e = int(np.ceil(n_bounds / 6))
        start = blocks[0][0] + 1
        edges = np.array(' '.join(lines[start:start + n_rows_e]).split(),
                         dtype=float) * 1e6
        data = cls(target, projectile, edges, edges)
        capture = None
        for k, (i, reaction, kind, mt, _) in enumerate(blocks):
            end = blocks[k + 1][0] if k + 1 < len(blocks) else len(lines)
            first = i + 1 + (n_rows_e if k == 0 else 0)
            # matrices: rows of 4 columns; cross sections: 2 columns (after
            # a repeated energy grid of 6 columns)
            ncol = 2 if kind == 'cross' else 4
            body = '\n'.join(l for l in lines[first:end]
                             if len(l.split()) == ncol)
            arr = np.loadtxt(io.StringIO(body), ndmin=2) if body.strip() \
                else np.zeros((0, ncol))
            if kind == 'cross':
                capture = np.zeros(len(edges) - 1)
                capture[arr[:, 0].astype(int) - 1] = arr[:, 1]
                continue
            if len(arr) == 0:
                continue
            values = arr[:, 2]
            keep = values > 0.0
            label = f'{reaction} {kind} matrix'
            recoil = data._recoil_name(kind, mt)
            data.channels.append(PKAChannel(
                label, mt, recoil, arr[keep, 0].astype(int) - 1,
                arr[keep, 1].astype(int) - 1, values[keep]))
        if capture_estimate and capture is not None and capture.any():
            data.add_capture_estimate(capture)
        return data

    def _recoil_name(self, kind, mt):
        if kind != 'recoil':
            return _LIGHT_NAMES['helion' if kind == 'helion' else kind]
        if mt == 2:
            return self.target                  # elastic scattering
        emitted = _emitted_particles(mt)
        if emitted is None:
            return None
        z, a, _ = openmc.data.zam(self.target)
        zp, ap = PROJECTILE_ZA[self.projectile]
        zr = z + zp - sum(_PARTICLE_ZA[s][0] * n for s, n in emitted.items())
        ar = a + ap - sum(_PARTICLE_ZA[s][1] * n for s, n in emitted.items())
        if zr < 1 or ar < zr:
            return None
        return openmc.data.gnds_name(zr, ar)

    def add_capture_estimate(self, capture):
        """Add the estimated recoil spectrum of radiative capture

        The capture cascade is replaced by a single photon carrying the
        mass difference Q plus the kinetic energy; with the momentum of the
        incident neutron p_n and of the photon p_g = E_g/c in an isotropic
        direction, the recoil energy is uniform between
        (p_g - p_n)^2/2M and (p_g + p_n)^2/2M.

        Parameters
        ----------
        capture : numpy.ndarray
            Capture cross section [b] in each incident group

        """
        z, a, m = openmc.data.zam(self.target)
        daughter = openmc.data.gnds_name(z, a + 1)
        m_t = openmc.data.atomic_mass(self.target) * _AMU_EV
        m_d = openmc.data.atomic_mass(daughter) * _AMU_EV
        q = m_t + _NEUTRON_MASS_EV - m_d
        lo_r, hi_r = self.recoil_edges[:-1], self.recoil_edges[1:]
        rows, cols, values = [], [], []
        for g in np.nonzero(capture)[0]:
            e = np.array([self.incident_edges[g], self.incident_edges[g + 1]])
            p_n = np.sqrt(2.0 * _NEUTRON_MASS_EV * e)
            p_g = q + e * m_t / (m_t + _NEUTRON_MASS_EV)
            t_lo = ((p_g - p_n)**2 / (2.0 * m_d)).min()
            t_hi = ((p_g + p_n)**2 / (2.0 * m_d)).max()
            overlap = np.clip(np.minimum(hi_r, t_hi) - np.maximum(lo_r, t_lo),
                              0.0, None) / (t_hi - t_lo)
            h = np.nonzero(overlap)[0]
            rows.append(np.full(len(h), g))
            cols.append(h)
            values.append(capture[g] * overlap[h])
        self.channels.append(PKAChannel(
            'estimated (n,g) recoil matrix', 102, daughter,
            np.concatenate(rows), np.concatenate(cols),
            np.concatenate(values)))

    @classmethod
    def coulomb(cls, particle: str, nuclide: str,
                incident_edges: Sequence[float],
                recoil_edges: Sequence[float],
                points_per_group: int = 8) -> PKAData:
        """Recoil matrix of Coulomb scattering of a light ion

        Uses the screened Coulomb cross section of
        :func:`openmc.deplete.coulomb_displacement_xs` (Lindhard function,
        relativistic kinematics), averaged over each incident group
        (flat per unit lethargy) and integrated over each recoil group.

        Parameters
        ----------
        particle : {'proton', 'deuteron', 'triton', 'helion', 'alpha'}
            Incident ion
        nuclide : str
            Target nuclide
        incident_edges, recoil_edges : Sequence[float]
            Group boundaries [eV], increasing
        points_per_group : int
            Incident energies per group of the average

        """
        inc = np.asarray(incident_edges, dtype=float)
        rec = np.asarray(recoil_edges, dtype=float)
        z1, m1 = _IONS[particle]
        z2, _, _ = openmc.data.zam(nuclide)
        m1c2 = m1 * _AMU_EV
        m2c2 = openmc.data.atomic_mass(nuclide) * _AMU_EV
        k2 = (z1 * z2 * _E2)**2
        screen = 0.8853 * _BOHR / np.sqrt(z1**(2 / 3) + z2**(2 / 3))
        # recoil energies: fine logarithmic points within each recoil group
        u = (np.arange(16) + 0.5) / 16
        lo = np.maximum(rec[:-1], 1e-3)
        t = np.exp(np.log(lo)[:, None] + np.log(rec[1:] / lo)[:, None] * u)
        dlnt = np.log(rec[1:] / lo)[:, None] / 16
        rows, cols, values = [], [], []
        v = (np.arange(points_per_group) + 0.5) / points_per_group
        for g in range(len(inc) - 1):
            e_lo = max(inc[g], 1e-3)
            energies = np.exp(np.log(e_lo) + np.log(inc[g + 1] / e_lo) * v)
            sig = np.zeros(len(rec) - 1)
            for E in energies:
                beta2 = 1.0 - 1.0 / (1.0 + E / m1c2)**2
                pc2 = E * (E + 2.0 * m1c2)
                t_max = 2.0 * m2c2 * pc2 / (m1c2**2 + m2c2**2
                                            + 2.0 * m2c2 * (E + m1c2))
                x = screen**2 * m2c2 * beta2 * t / (8.0 * k2)
                f = _TF_LAMBDA * x**(0.5 - _TF_M) * (1.0 + (
                    2.0 * _TF_LAMBDA * x**(1.0 - _TF_M))**_TF_Q)**(-1 / _TF_Q)
                dsig = 2.0 * np.pi * k2 / (m2c2 * beta2 * t**2) \
                    * 2.0 * np.sqrt(x) * f
                dsig = np.where(t <= t_max, dsig, 0.0)
                sig += (dsig * t * dlnt).sum(axis=1) * 1e24
            sig /= len(energies)
            h = np.nonzero(sig > 0.0)[0]
            rows.append(np.full(len(h), g))
            cols.append(h)
            values.append(sig[h])
        data = cls(nuclide, particle, inc, rec)
        data.channels.append(PKAChannel(
            f'({PROJECTILE_SYMBOL[particle]},{PROJECTILE_SYMBOL[particle]})'
            ' Coulomb recoil matrix', 2, nuclide, np.concatenate(rows),
            np.concatenate(cols), np.concatenate(values)))
        return data

    @classmethod
    def from_endf(cls, filename: PathLike, incident_edges: Sequence[float],
                  recoil_edges: Sequence[float],
                  projectile: str | None = None) -> PKAData:
        """Recoil matrices of nuclear reactions from MF6 energy
        distributions of the products (heavy residuals and light particles)

        The products must be tabulated in the laboratory frame (LCT 1 or 3
        for the residuals); the distributions are averaged over each
        incident group (linear interpolation in the incident energy).

        Parameters
        ----------
        filename : PathLike
            ENDF-6 evaluation, e.g. ENDF/B-VIII.0 proton sublibrary
        incident_edges, recoil_edges : Sequence[float]
            Group boundaries [eV], increasing
        projectile : str, optional
            Incident particle; by default from the evaluation

        """
        from openmc.data.endf import get_head_record, get_tab1_record
        from openmc.data.reaction import _get_products
        from .activation import _projectile_from_mass
        ev = openmc.data.Evaluation(filename)
        if projectile is None:
            projectile = _projectile_from_mass(ev.projectile['mass'])
        t = ev.target
        target = openmc.data.gnds_name(t['atomic_number'],
                                       t['mass_number'], t['isomeric_state'])
        inc = np.asarray(incident_edges, dtype=float)
        rec = np.asarray(recoil_edges, dtype=float)
        e_mid = np.sqrt(np.maximum(inc[:-1], 1e-5) * inc[1:])
        data = cls(target, projectile, inc, rec)
        for mf, mt in sorted(ev.section):
            if mf != 6 or (3, mt) not in ev.section or mt == 2:
                continue
            lct = get_head_record(io.StringIO(ev.section[6, mt]))[3]
            if lct == 2:
                continue
            fo = io.StringIO(ev.section[3, mt])
            get_head_record(fo)
            _, xs = get_tab1_record(fo)
            for p in _get_products(ev, mt):
                if p.particle in _NOT_NUCLIDES or not p.distribution:
                    continue
                dist = p.distribution[0]
                if not hasattr(dist, 'energy_out'):
                    continue
                if lct == 3 and p.particle in LIGHT_NUCLIDES:
                    continue        # light particles in the CM frame
                # recoil-group probabilities at each tabulated incident energy
                probs = np.array([np.diff(_cdf(eo, rec))
                                  for eo in dist.energy_out])
                e_tab = np.asarray(dist.energy, dtype=float)
                weight = xs(e_mid) * p.yield_(e_mid)
                weight[(e_mid < xs.x[0]) | (e_mid > xs.x[-1]) |
                       (e_mid < e_tab[0]) | (e_mid > e_tab[-1])] = 0.0
                rows, cols, values = [], [], []
                for g in np.nonzero(weight > 0.0)[0]:
                    k = min(np.searchsorted(e_tab, e_mid[g], 'right') - 1,
                            len(e_tab) - 2)
                    w = (e_mid[g] - e_tab[k]) / (e_tab[k + 1] - e_tab[k])
                    pr = (1.0 - w) * probs[k] + w * probs[k + 1]
                    h = np.nonzero(pr > 0.0)[0]
                    rows.append(np.full(len(h), g))
                    cols.append(h)
                    values.append(weight[g] * pr[h])
                if rows:
                    data.channels.append(PKAChannel(
                        f'MT {mt} {p.particle} recoil matrix', mt,
                        p.particle, np.concatenate(rows),
                        np.concatenate(cols), np.concatenate(values)))
        return data


def _cdf(dist, points):
    """Cumulative probability of an openmc.stats.Tabular at points"""
    xs = np.asarray(dist.x, dtype=float)
    p = np.asarray(dist.p, dtype=float)
    dx = np.diff(xs)
    if dist.interpolation == 'histogram':
        c = np.concatenate(([0.0], np.cumsum(p[:-1] * dx)))
    else:
        c = np.concatenate(([0.0], np.cumsum(0.5 * (p[:-1] + p[1:]) * dx)))
    if len(xs) < 2 or c[-1] <= 0.0:
        return np.zeros(len(points))
    x = np.clip(np.asarray(points, dtype=float), xs[0], xs[-1])
    k = np.clip(np.searchsorted(xs, x, side='right') - 1, 0, len(xs) - 2)
    d = x - xs[k]
    if dist.interpolation == 'histogram':
        val = c[k] + p[k] * d
    else:
        slope = (p[k + 1] - p[k]) / dx[k]
        val = c[k] + p[k] * d + 0.5 * slope * d * d
    return val / c[-1]


def rebin_flux(edges, flux, new_edges):
    """Rebin a group flux to other groups, flat per unit energy within the
    original groups (as SPECTRA-PKA)

    Parameters
    ----------
    edges : Sequence[float]
        Original group boundaries, increasing
    flux : Sequence[float]
        Flux integrated over each original group
    new_edges : Sequence[float]
        New group boundaries, increasing

    Returns
    -------
    numpy.ndarray
        Flux integrated over each new group

    """
    edges = np.asarray(edges, dtype=float)
    flux = np.asarray(flux, dtype=float)
    new = np.asarray(new_edges, dtype=float)
    out = np.zeros(len(new) - 1)
    for g in range(len(edges) - 1):
        if flux[g] == 0.0:
            continue
        lo, hi = edges[g], edges[g + 1]
        overlap = np.clip(np.minimum(new[1:], hi) - np.maximum(new[:-1], lo),
                          0.0, None)
        out += flux[g] * overlap / (hi - lo)
    return out


@dataclass
class PKAResult:
    """PKA spectra of a material

    Attributes
    ----------
    recoil_edges : numpy.ndarray
        Recoil energy group boundaries [eV]
    channels : list of dict
        For each target and channel: 'target', 'label', 'recoil',
        'spectrum' [PKAs/s per target atom], 'damage_energy' [eV/s per
        target atom], 'dpa' [dpa/s, NRT, per target atom]
    by_nuclide, by_element : dict of str to numpy.ndarray
        PKA spectra [PKAs/s per atom of the material] of each recoil
        nuclide and element
    total : numpy.ndarray
        Spectrum of all recoils except H, He and unknown recoils
    damage_energy, dpa : dict of str to float
        Damage energy [eV/s] and NRT dpa/s per atom of the material, by
        recoil nuclide, and 'total' (same exclusions as total)

    """
    recoil_edges: np.ndarray
    channels: list
    by_nuclide: dict
    by_element: dict
    total: np.ndarray
    damage_energy: dict
    dpa: dict

    @property
    def average_energy(self):
        """Average energy [eV] of the PKAs of :attr:`total`"""
        mid = 0.5 * (self.recoil_edges[:-1] + self.recoil_edges[1:])
        return float((self.total * mid).sum() / self.total.sum())


def pka_spectra(composition, data: Iterable[PKAData], flux,
                flux_edges: Sequence[float],
                displacement_energy_value: float | None = 40.0,
                efficiency: float = NRT_EFFICIENCY,
                exclude_light: bool = True,
                threshold: bool = False) -> PKAResult:
    """PKA spectra of a material in a given flux

    Parameters
    ----------
    composition : openmc.Material or dict of str to float
        Material (its atom fractions are used) or atom fractions by nuclide
    data : iterable of PKAData
        Recoil matrices of the targets (several projectiles may be given
        for the same target, each with its own flux)
    flux : numpy.ndarray or dict of str to numpy.ndarray
        Flux [particles/cm2/s] integrated over each group of flux_edges, or
        such fluxes by projectile
    flux_edges : Sequence[float] or dict
        Group boundaries [eV] of the flux, or by projectile
    displacement_energy_value : float or None
        Displacement energy [eV] for the NRT dpa of all recoils (as
        SPECTRA-PKA); None for the energy of the element of each target
        (:data:`openmc.deplete.DISPLACEMENT_ENERGY`)
    efficiency : float
        NRT efficiency
    exclude_light : bool
        Leave H and He recoils out of the total
    threshold : bool
        False: NRT displacements eta T_dam / (2 E_d) for every recoil (as
        SPECTRA-PKA); True: full NRT function, no displacement below E_d
        and one up to 2 E_d / eta (as :func:`openmc.deplete.get_dpa`),
        needed for the many low-energy recoils of Coulomb scattering

    Returns
    -------
    PKAResult

    """
    if isinstance(composition, openmc.Material):
        dens = composition.get_nuclide_atom_densities()
        tot = sum(dens.values())
        fractions = {n: d / tot for n, d in dens.items()}
    else:
        tot = sum(composition.values())
        fractions = {n: v / tot for n, v in composition.items()}
    data = list(data)
    rec_edges = data[0].recoil_edges
    for d in data:
        if not np.allclose(d.recoil_edges, rec_edges):
            raise ValueError('All PKA data must use the same recoil groups.')
    n_rec = len(rec_edges) - 1
    if not isinstance(flux, Mapping):
        flux = {d.projectile: flux for d in data}
        flux_edges = {d.projectile: flux_edges for d in data}
    on_grid = {}

    channels = []
    by_nuc, damage, dpa = {}, {}, {}
    for d in data:
        f = fractions.get(d.target, 0.0)
        key = (d.projectile, id(d.incident_edges))
        if key not in on_grid:
            on_grid[key] = rebin_flux(flux_edges[d.projectile],
                                      flux[d.projectile],
                                      d.incident_edges) * 1e-24
        phi = on_grid[key]
        z_l, _, _ = openmc.data.zam(d.target)
        a_l = openmc.data.atomic_mass(d.target)
        e_d = displacement_energy_value if displacement_energy_value \
            is not None else displacement_energy(d.target)
        for ch in d.channels:
            spec = ch.fold(phi, n_rec)
            if ch.recoil is not None:
                z_r, a_r, _ = openmc.data.zam(ch.recoil)
                try:
                    m_r = openmc.data.atomic_mass(ch.recoil)
                except (KeyError, ValueError):
                    m_r = float(a_r)
                t_dam = _robinson(rec_edges, z_r, m_r, z_l, a_l)
                t_mid = 0.5 * (t_dam[:-1] + t_dam[1:])
                dam = float((spec * t_mid).sum())
                if threshold:
                    disp = float((spec * _nrt(t_mid, e_d, efficiency)).sum())
                else:
                    disp = efficiency * dam / (2.0 * e_d)
            else:
                dam = disp = 0.0
            channels.append({'target': d.target, 'label': ch.label,
                             'recoil': ch.recoil, 'spectrum': spec,
                             'damage_energy': dam, 'dpa': disp})
            name = ch.recoil or 'unknown'
            by_nuc[name] = by_nuc.get(name, 0.0) + f * spec
            damage[name] = damage.get(name, 0.0) + f * dam
            dpa[name] = dpa.get(name, 0.0) + f * disp

    by_el = {}
    for name, spec in by_nuc.items():
        el = 'unknown' if name == 'unknown' else \
            openmc.data.ATOMIC_SYMBOL[openmc.data.zam(name)[0]]
        by_el[el] = by_el.get(el, 0.0) + spec
    skip = {'unknown'} | ({'H', 'He'} if exclude_light else set())

    def counted(name):
        if name == 'unknown':
            return False
        el = openmc.data.ATOMIC_SYMBOL[openmc.data.zam(name)[0]]
        return el not in skip

    total = sum((s for n, s in by_nuc.items() if counted(n)),
                np.zeros(n_rec))
    damage['total'] = sum(v for n, v in damage.items() if counted(n))
    dpa['total'] = sum(v for n, v in dpa.items()
                       if n != 'total' and counted(n))
    return PKAResult(rec_edges, channels, by_nuc, by_el, total, damage, dpa)
