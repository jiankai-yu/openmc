"""Quadratic depletion of gadolinium isotopes (CASMO-5 / MCS).

The huge capture cross sections of Gd155 and Gd157 make the microscopic
reaction rates of the Gd isotopes in a Gd-bearing pin change strongly within
a depletion step (spatial self-shielding). The quadratic depletion (QD)
method assumes the capture rate per atom of each Gd isotope to be a
quadratic function of the Gd155 number density over the corrector step,
fitted through the three transport solutions at t_{n-1}, t_n and the
predicted t_{n+1}, and corrects the predicted Gd densities used in the
transport solution (postcorrection):

    R_m(N) = a_m dN^2 + b_m dN + c_m,      dN = N_155 - N_155(t_n)
    N^{p,u}_{n+1} = N^c_n exp(f_n ln(N^p_{n+1} / N^c_n))
    f_n = f_{n-1} ln(N^c_{n} / N^c_{n-1}) / ln(N^{p,u}_{n} / N^c_{n-1})

D. Lee, J. Rhodes, K. Smith, "Quadratic Depletion Method for Gadolinium
Isotopes in CASMO-5", Nucl. Sci. Eng. 174 (2013) 79-86; implementation
details (bounds of the quadratic, substeps, limits of the postcorrection
factor) after the MCS code.

"""
from copy import deepcopy
import time

import numpy as np

from openmc.checkvalue import check_greater_than, check_value
from openmc.mpi import comm
from .abc import Integrator, add_params
from .stepresult import StepResult
from ._matrix_funcs import celi_f1, celi_f2
from openmc.utility_funcs import change_directory

__all__ = ['QuadraticDepletionIntegrator']

GD_ISOTOPES = ('Gd152', 'Gd154', 'Gd155', 'Gd156', 'Gd157', 'Gd158',
               'Gd160')


@add_params
class QuadraticDepletionIntegrator(Integrator):
    r"""Predictor-corrector depletion with one transport solution per step
    and quadratic depletion of the gadolinium isotopes (CASMO-5, MCS).

    Each step: the compositions are depleted with the beginning-of-step
    reaction rates (predictor); the predicted Gd densities of Gd-bearing
    materials are postcorrected; a transport solution with them gives the
    end-of-step rates, which are also the beginning-of-step rates of the next
    step. The corrector uses rates linear in time between the two transport
    solutions (CE/LI) for all nuclides, except the Gd isotopes of Gd-bearing
    materials, whose rates follow quadratic functions of the Gd155 density
    fitted through the transport solutions at :math:`t_{n-1}, t_n, t_{n+1}`;
    these materials are integrated in substeps with a predictor-corrector in
    each.

    With ``quadratic=False`` and ``postcorrection=False`` the integrator is
    the conventional predictor-corrector with one transport solution per step
    (CE/LI corrector), the reference for comparisons.

    The eigenvalue and reaction rates stored for a step come from the
    transport solution with the (postcorrected) predicted compositions; the
    stored compositions are the corrected ones.

    Parameters
    ----------
    {params}
    quadratic : bool
        Whether to use quadratic Gd reaction rates in the corrector
    postcorrection : bool
        Whether to postcorrect the predicted Gd densities
    variable : {{'Gd155', 'self'}}
        Density on which the Gd rates depend: Gd155 for all isotopes (paper),
        or the density of each isotope itself (MCS)
    qd_substeps : int
        Number of substeps of the corrector of Gd-bearing materials
    threshold : float
        Gd155 or Gd157 density [atom/b-cm] above which a material is treated
        with quadratic depletion
    postcorrection_threshold : float
        Density [atom/b-cm] below which the postcorrection factor of an
        isotope is reset to 1
    factor_limits : tuple of float
        Allowed range of the postcorrection factors (reset to 1 outside)

    Attributes
    ----------
    postcorrection_factors : dict
        Postcorrection factor of each Gd isotope of each Gd-bearing material
        (by material ID), after the last step

    """
    _num_stages = 1

    def __init__(self, operator, timesteps, power=None, power_density=None,
                 source_rates=None, timestep_units='s', solver='cram48',
                 substeps=1, quadratic=True, postcorrection=True,
                 variable='Gd155', qd_substeps=20, threshold=1.0e-7,
                 postcorrection_threshold=1.0e-6, factor_limits=(0.7, 1.4)):
        super().__init__(operator, timesteps, power, power_density,
                         source_rates, timestep_units, solver, substeps)
        check_value('variable', variable, ('Gd155', 'self'))
        check_greater_than('qd_substeps', qd_substeps, 0)
        self.quadratic = bool(quadratic)
        self.postcorrection = bool(postcorrection)
        self.variable = variable
        self.qd_substeps = int(qd_substeps)
        self.threshold = threshold
        self.postcorrection_threshold = postcorrection_threshold
        self.factor_limits = tuple(factor_limits)
        self.postcorrection_factors = {}
        self.gd = [nuc for nuc in GD_ISOTOPES if nuc in self.chain]

    def __call__(self, n, rates, dt, source_rate, i):
        raise NotImplementedError(
            'QuadraticDepletionIntegrator uses one transport solution per '
            'step; call integrate().')

    # ------------------------------------------------------------ helpers
    def _densities(self, n_mat, j):
        """Atom densities [atom/b-cm] of the Gd isotopes of material j"""
        vol = self.operator.number.volume[j]
        return np.array([n_mat[self.chain.nuclide_dict[nuc]] for nuc in
                         self.gd]) * 1e-24 / vol

    def _is_qd(self, n_mat, j):
        d = dict(zip(self.gd, self._densities(n_mat, j)))
        return max(d.get('Gd155', 0.0), d.get('Gd157', 0.0)) > self.threshold

    def _gd_rates(self, rates, j):
        """Total reaction rate per atom [1/s] of each Gd isotope"""
        return np.array([rates[j, rates.index_nuc[nuc], :].sum()
                         for nuc in self.gd])

    def _postcorrect(self, n_c, n_p, qd_mats):
        """Postcorrected predicted compositions"""
        n_u = [x.copy() for x in n_p]
        if not self.postcorrection:
            return n_u
        for j in qd_mats:
            vol = self.operator.number.volume[j]
            f = self.postcorrection_factors.setdefault(
                self._mat_id(j), np.ones(len(self.gd)))
            for k, nuc in enumerate(self.gd):
                idx = self.chain.nuclide_dict[nuc]
                c, p = n_c[j][idx], n_p[j][idx]
                if c * 1e-24 / vol > self.postcorrection_threshold and p > 0:
                    n_u[j][idx] = c * np.exp(f[k] * np.log(p / c))
        return n_u

    def _update_factors(self, n_c0, n_u1, n_c1, qd_mats):
        """f_n = f_{n-1} ln(N^c_{n+1}/N^c_n) / ln(N^{p,u}_{n+1}/N^c_n)"""
        lo, hi = self.factor_limits
        for j in qd_mats:
            vol = self.operator.number.volume[j]
            f = self.postcorrection_factors.setdefault(
                self._mat_id(j), np.ones(len(self.gd)))
            for k, nuc in enumerate(self.gd):
                idx = self.chain.nuclide_dict[nuc]
                c0, u1, c1 = n_c0[j][idx], n_u1[j][idx], n_c1[j][idx]
                if c1 * 1e-24 / vol < self.postcorrection_threshold or \
                        min(c0, u1, c1) <= 0.0:
                    f[k] = 1.0
                    continue
                den = np.log(u1 / c0)
                if abs(den) < 1e-12:
                    continue
                new = f[k] * np.log(c1 / c0) / den
                f[k] = new if lo <= new <= hi else 1.0

    def _mat_id(self, j):
        return self.operator.local_mats[j]

    @staticmethod
    def _fit(x_m, y_m, y_0, x_p, y_p):
        """Coefficients (a, b, c) of y = a x^2 + b x + c through (x_m, y_m),
        (0, y_0), (x_p, y_p), and the bounds of x (as MCS)"""
        tiny = 1e-50
        c = y_0
        if x_m is not None and abs(x_m) > tiny and abs(x_p) > tiny and \
                abs(x_m - x_p) > tiny:
            a = ((y_m - c) / x_m - (y_p - c) / x_p) / (x_m - x_p)
            b = (y_p - c) / x_p - a * x_p
        elif abs(x_p) > tiny:
            a, b = 0.0, (y_p - c) / x_p
        else:
            a, b = 0.0, 0.0
        xs = [0.0, x_p] + ([x_m] if x_m is not None else [])
        return a, b, c, min(xs), max(xs)

    def _qd_corrector(self, j, n0, rates0, rates1, fits, ref, dt):
        """Corrector of a Gd-bearing material: substeps with rates linear in
        time and quadratic Gd rates, predictor-corrector in each substep"""
        chain = self.chain
        fy = chain.fission_yields
        fy = fy[0] if len(fy) == 1 else fy[j]
        vol = self.operator.number.volume[j]
        idx_n = [chain.nuclide_dict[nuc] for nuc in self.gd]
        idx_r = [rates0.index_nuc[nuc] for nuc in self.gd]
        i155 = self.gd.index('Gd155') if 'Gd155' in self.gd else None

        def rates_at(theta, n_mat):
            r = (1.0 - theta) * rates0[j] + theta * rates1[j]
            dens = n_mat[idx_n] * 1e-24 / vol
            for k, (ir, fit) in enumerate(zip(idx_r, fits)):
                if fit is None:
                    continue
                a, b, c, lo, hi = fit
                var = k if self.variable == 'self' or i155 is None else i155
                x = np.clip(dens[var] - ref[var], lo, hi)
                target = max(a * x * x + b * x + c, 0.0)
                total = r[ir, :].sum()
                if total > 0.0:
                    r[ir, :] *= target / total
            return r

        h = dt / self.qd_substeps
        n = n0.copy()
        for s in range(self.qd_substeps):
            theta = (s + 0.5) / self.qd_substeps
            a1 = chain.form_matrix(rates_at(theta, n), fy)
            n_p = np.clip(self._solver(a1, n, h), 0.0, None)
            a2 = chain.form_matrix(rates_at(theta, n_p), fy)
            n_c = np.clip(self._solver(a2, n, h), 0.0, None)
            n = 0.5 * (n_p + n_c)
        return n

    # ------------------------------------------------------------ driver
    def integrate(self, final_step=True, output=True,
                  path='depletion_results.h5', write_rates=False):
        """Perform the depletion with one transport solution per step.

        Parameters
        ----------
        final_step : bool, optional
            Not used: the transport solution at the end of the last step is
            the one of its predicted compositions
        output : bool, optional
            Indicate whether to display information about progress
        path : PathLike
            Path to file to write. Defaults to 'depletion_results.h5'.
        write_rates : bool, optional
            Whether reaction rates should be written to the results file

        """
        if self.operator.prev_res is not None:
            raise NotImplementedError('Restarts are not supported by the '
                                      'quadratic depletion integrator.')
        with change_directory(self.operator.output_dir):
            # Copies: the operator's initial condition shares memory with
            # its atom numbers, which each transport solution overwrites
            n_c = [x.copy() for x in self.operator.initial_condition()]
            t, self._i_res = 0.0, 0
            rates_src = list(self.source_rates)

            # Transport solution of the initial compositions
            if output and comm.rank == 0:
                print(f'[openmc.deplete] t={t} s (initial transport)')
            res = self.operator(deepcopy(n_c), rates_src[0])
            self.operator.write_bos_data(0)
            history = {}   # material -> (Gd densities, Gd rates) at t_{n-1}
            current = {j: (self._densities(n_c[j], j),
                           self._gd_rates(res.rates, j))
                       for j in range(len(n_c))}

            for i, (dt, source_rate) in enumerate(self):
                if output and comm.rank == 0:
                    print(f'[openmc.deplete] t={t} s, dt={dt} s, '
                          f'source={source_rate}')
                start = time.time()
                qd_mats = [j for j in range(len(n_c))
                           if self._is_qd(n_c[j], j)]

                # Predictor with the beginning-of-step rates
                proc, n_p = self._timed_deplete(n_c, res.rates, dt, i)
                n_u = self._postcorrect(n_c, n_p, qd_mats)

                # Transport solution at the end of the step
                next_rate = rates_src[i + 1] if i + 1 < len(rates_src) \
                    else source_rate
                res_next = self.operator(deepcopy(n_u), next_rate)
                self.operator.write_bos_data(i + 1)
                rates1 = res_next.rates
                if next_rate != source_rate and next_rate != 0.0:
                    rates1 = rates1 * (source_rate / next_rate)

                # Corrector: CE/LI for all materials ...
                list_rates = list(zip(res.rates, rates1))
                t1, n_inter = self._timed_deplete(
                    n_c, list_rates, dt, i, matrix_func=celi_f1)
                t2, n_new = self._timed_deplete(
                    n_inter, list_rates, dt, i, matrix_func=celi_f2)

                # ... quadratic Gd rates for Gd-bearing materials
                if self.quadratic:
                    for j in qd_mats:
                        d0, r0 = current[j]
                        d1 = self._densities(n_u[j], j)
                        r1 = self._gd_rates(rates1, j)
                        dm, rm = history.get(j, (None, None))
                        fits = []
                        for k in range(len(self.gd)):
                            var = k if (self.variable == 'self' or
                                        'Gd155' not in self.gd) else \
                                self.gd.index('Gd155')
                            x_p = d1[var] - d0[var]
                            x_m = None if dm is None else dm[var] - d0[var]
                            y_m = None if rm is None else rm[k]
                            fits.append(self._fit(x_m, y_m, r0[k], x_p,
                                                  r1[k]))
                        n_new[j] = self._qd_corrector(
                            j, n_c[j], res.rates, rates1, fits, d0, dt)
                self._update_factors(n_c, n_u, n_new, qd_mats)

                StepResult.save(self.operator, n_c, res, [t, t + dt],
                                source_rate, i, time.time() - start,
                                write_rates=write_rates, path=path)

                # Shift the transport solutions
                for j in range(len(n_c)):
                    history[j] = current[j]
                    current[j] = (self._densities(n_u[j], j),
                                  self._gd_rates(res_next.rates, j))
                n_c = n_new
                res = res_next
                t += dt

            if output and comm.rank == 0:
                print(f'[openmc.deplete] t={t} (end, transport of the '
                      'predicted compositions)')
            StepResult.save(self.operator, n_c, res, [t, t], source_rate,
                            len(self), 0.0, write_rates=write_rates,
                            path=path)
        self.operator.finalize()
