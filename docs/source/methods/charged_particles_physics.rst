.. _methods_charged_particle_physics:

========================
Charged Particle Physics
========================

OpenMC neglects the spatial transport of electrons and positrons, assuming they
deposit all their energy locally and produce bremsstrahlung photons at their
birth location. Heavy charged particles are transported with the continuous
slowing down approximation as described in
:ref:`methods_heavy_charged_particles`. This approximation, called
thick-target bremsstrahlung (TTB) approximation is justified by the fact that
charged particles have much shorter stopping ranges compared to neutrons and
photons, especially in high-density materials.

-----------------------------
Charged Particle Interactions
-----------------------------

Bremsstrahlung
--------------

When a charged particle is decelerated in the field of an atom, some of its
kinetic energy is converted into electromagnetic radiation known as
bremsstrahlung, or 'braking radiation'. In each event, an electron or positron
with kinetic energy :math:`T` generates a photon with an energy :math:`E`
between :math:`0` and :math:`T`. Bremsstrahlung is described by a cross section
that is differential in photon energy, in the direction of the emitted photon,
and in the final direction of the charged particle. However, in Monte Carlo
simulations it is typical to integrate over the angular variables to obtain a
single differential cross section with respect to photon energy, which is often
expressed in the form

.. math::
    :label: bremsstrahlung-dcs

    \frac{d\sigma_{\text{br}}}{dE} = \frac{Z^2}{\beta^2} \frac{1}{E}
    \chi(Z, T, \kappa),

where :math:`\kappa = E/T` is the reduced photon energy and :math:`\chi(Z, T,
\kappa)` is the scaled bremsstrahlung cross section, which is experimentally
measured.

Because electrons are attracted to atomic nuclei whereas positrons are
repulsed, the cross section for positrons is smaller, though it approaches that
of electrons in the high energy limit. To obtain the positron cross section, we
multiply :eq:`bremsstrahlung-dcs` by the :math:`\kappa`-independent factor used
in Salvat_,

.. math::
    :label: positron-factor

    \begin{aligned}
    F_{\text{p}}(Z,T) =
    & 1 - \text{exp}(-1.2359\times 10^{-1}t + 6.1274\times 10^{-2}t^2 - 3.1516\times 10^{-2}t^3 \\
    & + 7.7446\times 10^{-3}t^4 - 1.0595\times 10^{-3}t^5 + 7.0568\times 10^{-5}t^6 \\
    & - 1.8080\times 10^{-6}t^7),
    \end{aligned}

where

.. math::
    :label: positron-factor-t

    t = \ln\left(1 + \frac{10^6}{Z^2}\frac{T}{\text{m}_\text{e}c^2} \right).

:math:`F_{\text{p}}(Z,T)` is the ratio of the radiative stopping powers for
positrons and electrons. Stopping power describes the average energy loss per
unit path length of a charged particle as it passes through matter:

.. math::
    :label: stopping-power

    -\frac{dT}{ds} = n \int E \frac{d\sigma}{dE} dE \equiv S(T),

where :math:`n` is the number density of the material and :math:`d\sigma/dE` is
the cross section differential in energy loss. The total stopping power
:math:`S(T)` can be separated into two components: the radiative stopping
power :math:`S_{\text{rad}}(T)`, which refers to energy loss due to
bremsstrahlung, and the collision stopping power :math:`S_{\text{col}}(T)`,
which refers to the energy loss due to inelastic collisions with bound
electrons in the material that result in ionization and excitation. The
radiative stopping power for electrons is given by

.. math::
    :label: radiative-stopping-power

    S_{\text{rad}}(T) = n \frac{Z^2}{\beta^2} T \int_0^1 \chi(Z,T,\kappa)
    d\kappa.


To obtain the radiative stopping power for positrons,
:eq:`radiative-stopping-power`  is multiplied by :eq:`positron-factor`.

While the models for photon interactions with matter described above can safely
assume interactions occur with free atoms, sampling the target atom based on
the macroscopic cross sections, molecular effects cannot necessarily be
disregarded for charged particle treatment. For compounds and mixtures, the
bremsstrahlung cross section is calculated using Bragg's additivity rule as

.. math::
    :label: material-bremsstrahlung-dcs

    \frac{d\sigma_{\text{br}}}{dE} = \frac{1}{\beta^2 E} \sum_i \gamma_i Z^2_i
    \chi(Z_i, T, \kappa),

where the sum is over the constituent elements and :math:`\gamma_i` is the
atomic fraction of the :math:`i`-th element. Similarly, the radiative stopping
power is calculated using Bragg's additivity rule as

.. math::
    :label: material-radiative-stopping-power

    S_{\text{rad}}(T) = \sum_i w_i S_{\text{rad},i}(T),

where :math:`w_i` is the mass fraction of the :math:`i`-th element and
:math:`S_{\text{rad},i}(T)` is found for element :math:`i` using
:eq:`radiative-stopping-power`. The collision stopping power, however, is a
function of certain quantities such as the mean excitation energy :math:`I` and
the density effect correction :math:`\delta_F` that depend on molecular
properties. These quantities cannot simply be summed over constituent elements
in a compound, but should instead be calculated for the material. The Bethe
formula can be used to find the collision stopping power of the material:

.. math::
    :label: material-collision-stopping-power

    S_{\text{col}}(T) = \frac{2 \pi r_e^2 m_e c^2}{\beta^2} N_A \frac{Z}{A_M}
    [\ln(T^2/I^2) + \ln(1 + \tau/2) + F(\tau) - \delta_F(T)],

where :math:`N_A` is Avogadro's number, :math:`A_M` is the molar mass,
:math:`\tau = T/m_e`, and :math:`F(\tau)` depends on the particle type. For
electrons,

.. math::
    :label: F-electron

    F_{-}(\tau) = (1 - \beta^2)[1 + \tau^2/8 - (2\tau + 1) \ln2],

while for positrons

.. math::
    :label: F-positron

    F_{+}(\tau) = 2\ln2 - (\beta^2/12)[23 + 14/(\tau + 2) + 10/(\tau + 2)^2 +
    4/(\tau + 2)^3].

The density effect correction :math:`\delta_F` takes into account the reduction
of the collision stopping power due to the polarization of the material the
charged particle is passing through by the electric field of the particle.
It can be evaluated using the method described by Sternheimer_, where the
equation for :math:`\delta_F` is

.. math::
    :label: density-effect-correction

    \delta_F(\beta) = \sum_{i=1}^n f_i \ln[(l_i^2 + l^2)/l_i^2] -
    l^2(1-\beta^2).

Here, :math:`f_i` is the oscillator strength of the :math:`i`-th transition,
given by :math:`f_i = n_i/Z`, where :math:`n_i` is the number of electrons in
the :math:`i`-th subshell. The frequency :math:`l` is the solution of the
equation

.. math::
    :label: density-effect-l

    \frac{1}{\beta^2} - 1 = \sum_{i=1}^{n} \frac{f_i}{\bar{\nu}_i^2 + l^2},

where :math:`\bar{v}_i` is defined as

.. math::
    :label: density-effect-nubar

    \bar{\nu}_i = h\nu_i \rho / h\nu_p.

The plasma energy :math:`h\nu_p` of the medium is given by

.. math::
    :label: plasma-frequency

    h\nu_p = \sqrt{\frac{(hc)^2 r_e \rho_m N_A Z}{\pi A}},

where :math:`A` is the atomic weight and :math:`\rho_m` is the density of the
material. In :eq:`density-effect-nubar`, :math:`h\nu_i` is the oscillator
energy, and :math:`\rho` is an adjustment factor introduced to give agreement
between the experimental values of the oscillator energies and the mean
excitation energy. The :math:`l_i` in :eq:`density-effect-correction` are
defined as

.. math::
    :label: density-effect-li

    \begin{aligned}
    l_i &= (\bar{\nu}_i^2 + 2/3f_i)^{1/2} ~~~~&\text{for}~~ \bar{\nu}_i > 0 \\
    l_n &= f_n^{1/2} ~~~~&\text{for}~~ \bar{\nu}_n = 0,
    \end{aligned}

where the second case applies to conduction electrons. For a conductor,
:math:`f_n` is given by :math:`n_c/Z`, where :math:`n_c` is the effective
number of conduction electrons, and :math:`v_n = 0`. The adjustment factor
:math:`\rho` is determined using the equation for the mean excitation energy:

.. math::
    :label: mean-excitation-energy

    \ln I = \sum_{i=1}^{n-1} f_i \ln[(h\nu_i\rho)^2 + 2/3f_i(h\nu_p)^2]^{1/2} +
    f_n \ln (h\nu_pf_n^{1/2}).

.. _ttb:


Thick-Target Bremsstrahlung Approximation
+++++++++++++++++++++++++++++++++++++++++

Since charged particles lose their energy on a much shorter distance scale than
neutral particles, not much error should be introduced by neglecting to
transport electrons. However, the bremsstrahlung emitted from high energy
electrons and positrons can travel far from the interaction site. Thus, even
without a full electron transport mode it is necessary to model bremsstrahlung.
We use a thick-target bremsstrahlung (TTB) approximation based on the models in
Salvat_ and Kaltiaisenaho_ for generating bremsstrahlung photons, which assumes
the charged particle loses all its energy in a single homogeneous material
region.

To model bremsstrahlung using the TTB approximation, we need to know the number
of photons emitted by the charged particle and the energy distribution of the
photons. These quantities can be calculated using the continuous slowing down
approximation (CSDA). The CSDA assumes charged particles lose energy
continuously along their trajectory with a rate of energy loss equal to the
total stopping power, ignoring fluctuations in the energy loss. The
approximation is useful for expressing average quantities that describe how
charged particles slow down in matter. For example, the CSDA range approximates
the average path length a charged particle travels as it slows to rest:

.. math::
    :label: csda-range

    R(T) = \int^T_0 \frac{dT'}{S(T')}.

Actual path lengths will fluctuate around :math:`R(T)`. The average number of
photons emitted per unit path length is given by the inverse bremsstrahlung
mean free path:

.. math::
    :label: inverse-bremsstrahlung-mfp

    \lambda_{\text{br}}^{-1}(T,E_{\text{cut}})
    = n\int_{E_{\text{cut}}}^T\frac{d\sigma_{\text{br}}}{dE}dE
    = n\frac{Z^2}{\beta^2}\int_{\kappa_{\text{cut}}}^1\frac{1}{\kappa}
    \chi(Z,T,\kappa)d\kappa.

The lower limit of the integral in :eq:`inverse-bremsstrahlung-mfp` is non-zero
because the bremsstrahlung differential cross section diverges for small photon
energies but is finite for photon energies above some cutoff energy
:math:`E_{\text{cut}}`. The mean free path
:math:`\lambda_{\text{br}}^{-1}(T,E_{\text{cut}})` is used to calculate the
photon number yield, defined as the average number of photons emitted with
energy greater than :math:`E_{\text{cut}}` as the charged particle slows down
from energy :math:`T` to :math:`E_{\text{cut}}`. The photon number yield is
given by

.. math::
    :label: photon-number-yield

    Y(T,E_{\text{cut}}) = \int^{R(T)}_{R(E_{\text{cut}})}
    \lambda_{\text{br}}^{-1}(T',E_{\text{cut}})ds = \int_{E_{\text{cut}}}^T
    \frac{\lambda_{\text{br}}^{-1}(T',E_{\text{cut}})}{S(T')}dT'.

:math:`Y(T,E_{\text{cut}})` can be used to construct the energy spectrum of
bremsstrahlung photons: the number of photons created with energy between
:math:`E_1` and :math:`E_2` by a charged particle with initial kinetic energy
:math:`T` as it comes to rest is given by :math:`Y(T,E_1) - Y(T,E_2)`.

To simulate the emission of bremsstrahlung photons, the total stopping power
and bremsstrahlung differential cross section for positrons and electrons must
be calculated for a given material using :eq:`material-bremsstrahlung-dcs` and
:eq:`material-radiative-stopping-power`. These quantities are used to build the
tabulated bremsstrahlung energy PDF and CDF for that material for each incident
energy :math:`T_k` on the energy grid. The following algorithm is then applied
to sample the photon energies:

1. For an incident charged particle with energy :math:`T`, sample the number of
   emitted photons as

   .. math::

       N = \lfloor Y(T,E_{\text{cut}}) + \xi_1 \rfloor.

2. Rather than interpolate the PDF between indices :math:`k` and :math:`k+1`
   for which :math:`T_k < T < T_{k+1}`, which is computationally expensive, use
   the composition method and sample from the PDF at either :math:`k` or
   :math:`k+1`. Using linear interpolation on a logarithmic scale, the PDF can
   be expressed as

   .. math::

       p_{\text{br}}(T,E) = \pi_k p_{\text{br}}(T_k,E) + \pi_{k+1}
       p_{\text{br}}(T_{k+1},E),

   where the interpolation weights are

   .. math::

       \pi_k = \frac{\ln T_{k+1} - \ln T}{\ln T_{k+1} - \ln T_k},~~~
       \pi_{k+1} = \frac{\ln T - \ln T_k}{\ln T_{k+1} - \ln T_k}.

   Sample either the index :math:`i = k` or :math:`i = k+1` according to the
   point probabilities :math:`\pi_{k}` and :math:`\pi_{k+1}`.

3. Determine the maximum value of the CDF :math:`P_{\text{br,max}}`.

3. Sample the photon energies using the inverse transform method with the
   tabulated CDF :math:`P_{\text{br}}(T_i, E)` i.e.,

   .. math::

       E = E_j \left[ (1 + a_j) \frac{\xi_2 P_{\text{br,max}} -
       P_{\text{br}}(T_i, E_j)} {E_j p_{\text{br}}(T_i, E_j)} + 1
       \right]^{\frac{1}{1 + a_j}}

   where the interpolation factor :math:`a_j` is given by

   .. math::

       a_j = \frac{\ln p_{\text{br}}(T_i,E_{j+1}) - \ln p_{\text{br}}(T_i,E_j)}
       {\ln E_{j+1} - \ln E_j}

   and :math:`P_{\text{br}}(T_i, E_j) \le \xi_2 P_{\text{br,max}} \le
   P_{\text{br}}(T_i, E_{j+1})`.

We ignore the range of the electron or positron, i.e., the bremsstrahlung
photons are produced in the same location that the charged particle was
created. The direction of the photons is assumed to be the same as the
direction of the incident charged particle, which is a reasonable approximation
at higher energies when the bremsstrahlung radiation is emitted at small
angles.


Electron-Positron Annihilation
------------------------------

When a positron collides with an electron, both particles are annihilated and
generally two photons with equal energy are created. If the kinetic energy of
the positron is high enough, the two photons can have different energies, and
the higher-energy photon is emitted preferentially in the direction of flight
of the positron. It is also possible to produce a single photon if the
interaction occurs with a bound electron, and in some cases three (or, rarely,
even more) photons can be emitted. However, the annihilation cross section is
largest for low-energy positrons, and as the positron energy decreases, the
angular distribution of the emitted photons becomes isotropic.

In OpenMC, we assume the most likely case in which a low-energy positron (which
has already lost most of its energy to bremsstrahlung radiation) interacts with
an electron which is free and at rest. Two photons with energy equal to the
electron rest mass energy :math:`m_e c^2 = 0.511` MeV are emitted isotropically
in opposite directions.

.. _methods_heavy_charged_particles:

-------------------------------------
Heavy Charged Particle Transport
-------------------------------------

Protons, deuterons, tritons, helions (:sup:`3`\ He nuclei), and alpha particles
are transported with the continuous slowing down approximation (CSDA),
following the condensed-history scheme of MCNP6 described by `Zieb et al.`_ A
heavy charged particle moves along a straight line and loses energy
continuously through collisions with atomic electrons. Energy straggling,
multiple Coulomb scattering, delta-ray production, and nuclear interactions are
not modeled.

Electronic Stopping Power
-------------------------

Above 2 MeV per atomic mass unit, the mass electronic stopping power is given by
the Bethe formula,

.. math::
    :label: bethe

    \frac{S}{\rho} = K z^2 \frac{Z}{A} \frac{1}{\beta^2} \left [ \frac{1}{2} \ln
    \frac{2 m_e c^2 \beta^2 \gamma^2 T_{max}}{I^2} - \beta^2 - \frac{\delta}{2}
    - \frac{C}{Z} + L_{Bloch} \right ],

where :math:`K = 4 \pi N_A r_e^2 m_e c^2 = 0.307075` MeV cm\ :sup:`2`/mol,
:math:`z` is the charge number of the particle, :math:`Z/A` is the ratio of
electrons to the mass of the material in mol/g, and

.. math::

    T_{max} = \frac{2 m_e c^2 \beta^2 \gamma^2}{1 + 2 \gamma m_e/M + (m_e/M)^2}

is the maximum energy transferred to a free electron by a particle of mass
:math:`M`. The mean excitation energy :math:`I` of a compound is obtained from
the elemental values of ICRU Report 37 with Bragg's additivity rule unless
specified by the user. The density effect correction :math:`\delta` follows the
general parametrization of `Sternheimer and Peierls`_, the shell correction
:math:`C` the empirical formula of Barkas and Berger, and the Bloch correction is

.. math::

    L_{Bloch} = -y^2 \sum_{n=1}^\infty \frac{1}{n (n^2 + y^2)}, \quad y = \frac{z
    \alpha}{\beta}.

Below 2 MeV per atomic mass unit, the elemental electronic stopping cross
sections of ICRU Report 49 are combined with Bragg's additivity rule. Protons,
deuterons, and tritons use the proton parametrization, and helions and alpha
particles use the alpha parametrization, evaluated at the same velocity. Above
:math:`E_2`, the energy corresponding to 2 MeV per atomic mass unit, the Bethe
stopping power is scaled by :math:`1 + (S_{low}/S_{Bethe} - 1) E_2/E`, where
the ratio is evaluated at :math:`E_2`, so that the stopping power is
continuous.

The mass stopping power and the CSDA range, Eq. :eq:`csda-range`, are tabulated
for each material on a logarithmic energy grid. Below the lowest energy of the
grid, the stopping power is assumed to be proportional to the velocity.

Continuous Slowing Down
-----------------------

A heavy charged particle is advanced through a material in a sequence of
substeps. As in MCNP6, an energy step over which the particle keeps a fraction
:math:`f` of its energy (the ``energy_fraction`` setting, by default 0.917) is
divided into :math:`m` substeps (the ``substeps`` setting, by default 10), so
the length of a substep is limited to :math:`[R(E) - R(fE)]/(m \rho)`. It is
also limited by the distance to the next boundary and the distance to the
energy cutoff. The
energy after a substep of length :math:`s` is obtained exactly within the CSDA
by inverting the range table,

.. math::

    E' = R^{-1} \left ( R(E) - \rho s \right ).

The energy lost over each substep is deposited along the substep and is scored
to ``heating`` tallies. When the particle reaches the energy cutoff, its
remaining energy is deposited at the point where it stops.

Multiple Coulomb Scattering
---------------------------

When the ``scattering`` option is enabled, the direction of the particle is
changed after each substep by multiple Coulomb scattering on the nuclei of the
material. The projected angular distribution is approximated by a Gaussian
whose width :math:`\theta_0` is given by the formula of G. R. Lynch and O. I.
Dahl (Nucl. Instr. Meth. B 58 (1991) 6),

.. math::

    \theta_0^2 = \frac{\chi_c^2}{1 + F^2} \left [ \frac{1 + v}{v} \ln (1 + v)
    - 1 \right ], \quad v = \frac{\Omega}{2(1 - F)}, \quad
    \Omega = \frac{\chi_c^2}{1.167 \chi_a^2}, \quad F = 0.98,

with the characteristic angle and the screening angle

.. math::

    \chi_c^2 = 0.157 \, \frac{z^2 t}{(p\beta)^2} \sum_i \frac{Z_i (Z_i + 1)
    X_i}{A_i}, \qquad \chi_{a,i}^2 = 2.007 \times 10^{-5} \, \frac{Z_i^{2/3}
    \left [ 1 + 3.34 (Z_i z \alpha / \beta)^2 \right ]}{p^2},

where :math:`t` is the mass thickness in g/cm\ :sup:`2`, :math:`p` the momentum
in MeV/c, :math:`X_i/A_i` the moles of element :math:`i` per gram, and
:math:`\ln \chi_a^2` is averaged over the elements with weights :math:`Z_i(Z_i
+ 1) X_i / A_i`.

Because :math:`\theta_0^2` is not proportional to the thickness, applying the
formula to each substep separately would make the width depend on the number of
substeps (the sum of the variances of :math:`N` substeps is smaller than the
variance of the whole path by roughly :math:`2 \times 0.038 \ln N`). Instead,
:math:`\chi_c^2` (evaluated with :math:`p\beta` at the mean energy of each
substep) and the :math:`\chi_c^2`-weighted :math:`\ln \chi_a^2` are
accumulated along the track of the particle since its birth, and after each
substep the direction is rotated by a Gaussian deflection whose variance is
:math:`\theta_0^2` of the whole track minus the variance already applied. The
angular width of the particle at any point therefore equals the Lynch-Dahl
width of the path travelled, independent of the substep size, also across
boundaries between materials. Two projected angles :math:`\theta_x,
\theta_y` are sampled from the Gaussian and the direction is rotated by the
polar angle :math:`\sqrt{\theta_x^2 + \theta_y^2}`.

After a deflection inside a cell, the distance to the boundary is computed
again for the new direction. When a substep ends on a boundary, the deflection
is applied before the surface is crossed if the particle still leaves through
that surface; otherwise (and at lattice boundaries) the variance is applied at
the beginning of the next flight. The lateral displacement within a substep is
not sampled explicitly; it builds up from the deflections of successive
substeps, so substeps should be short compared with the lateral scale of
interest.


.. _Kaltiaisenaho: https://aaltodoc.aalto.fi/bitstream/handle/123456789/21004/master_Kaltiaisenaho_Toni_2016.pdf
.. _Salvat: https://doi.org/10.1787/32da5043-en

.. _Sternheimer: https://doi.org/10.1103/PhysRevB.26.6067

.. _Sternheimer and Peierls: https://doi.org/10.1103/PhysRevB.3.3681

.. _Zieb et al.: https://doi.org/10.1016/j.nima.2018.01.002

Nuclear Reactions
-----------------

When the ``nuclear_reactions`` option is enabled, nonelastic nuclear reactions
of heavy charged particles are sampled from evaluated data, for example the
JENDL/DEU-2020 deuteron library distributed in MCNP6 ACE format. The ACE tables
are converted with :class:`openmc.data.IncidentChargedParticle`; the
production of each secondary particle (neutrons, photons, and light ions) is
stored as a yield relative to the nonelastic (MT 5) cross section and an
angle-energy distribution in the laboratory frame (ACE law 67): for each
incident energy, the cosine is sampled from a tabulated angular distribution
and the outgoing energy from distributions tabulated on a grid of cosines,
with stochastic interpolation between incident energies and between cosines.

Within each CSDA substep the macroscopic nonelastic cross section
:math:`\Sigma(E_0)` is evaluated at the energy at the start of the substep.
The distance to a reaction is sampled as :math:`d = -\ln\xi / (B\Sigma)`, where
:math:`B \ge 1` is the ``nuclear_bias`` factor; if :math:`d` is shorter than
the substep, the substep ends at the reaction site. There, a target nuclide and
reaction are selected, and for each product a number of particles is sampled
from its yield :math:`y(E)` (integer part plus a random rounding). The products
are banked with weight :math:`w/B` and directions obtained by rotating the
incident direction by the sampled cosine. With :math:`B = 1` (analog) the
incident particle is removed; otherwise it continues with weight
:math:`w(1 - 1/B)`, so that the expected weight removed per unit path length
remains :math:`w\Sigma`.

Tables of reactions on light nuclides, such as the CP2020 library of
proton, deuteron, triton, helion, and alpha reactions with :sup:`1,2,3`\ H,
:sup:`3,4`\ He, and :sup:`6,7`\ Li, give individual reactions (e.g. MT 50,
600, 650, 800 for two-body reactions to discrete levels, or MT 28, 111 for
breakup) with distributions in the center-of-mass frame: level kinematics
(law 33), tabulated energy and angle (law 4), N-body phase space (law 66), or
Kalbach-Mann systematics (law 44). The frame of each product is stored with
its distribution. The product energy :math:`E'` and cosine :math:`\mu'`
sampled in the center-of-mass frame are transformed to the laboratory with
non-relativistic kinematics for arbitrary masses: with the energy that a
product of mass :math:`m_b` moving with the center of mass would have,

.. math::

    E_c = \frac{m_a m_b}{(m_a + M)^2} E,

where :math:`m_a` and :math:`M` are the projectile and target masses and
:math:`E` the projectile energy,

.. math::

    E_\text{lab} = E' + E_c + 2\mu'\sqrt{E' E_c}, \qquad
    \mu_\text{lab} = \frac{\mu'\sqrt{E'} + \sqrt{E_c}}{\sqrt{E_\text{lab}}}.

This reduces to the neutron formula for :math:`m_a = m_b = 1`. The N-body
phase-space parameters, whose sampling assumes neutron masses, are rewritten
at conversion so that the maximum product energy is
:math:`(A_p - m_b)/A_p \cdot (M E/(m_a + M) + Q)` for total mass
:math:`A_p`. Reactions given without product data are assigned products
from the definition of their MT number: one emitted particle with two-body
kinematics, or several with N-body phase space, isotropic in the center-of-mass
frame. Products of reactions with non-physical Q values (:math:`|Q|` above
100 MeV) are not read.

Secondary neutrons can exceed the maximum energy of the neutron data (about
36 MeV for 20 MeV deuterons on lithium). Their cross sections are then
extrapolated from the last energy interval, so a neutron library extending to
higher energies, such as FENDL-3.2, should be used.

Reaction Rate Tallies
+++++++++++++++++++++

Track-length tallies of an ion (selected with a particle filter) score its
nuclear reaction rate when the ``nuclear_reactions`` option is enabled. For a
substep of length :math:`s` and weight :math:`w`, the score is
:math:`w s \Sigma_x(E_0)`, with the cross section evaluated at the energy
:math:`E_0` at the start of the substep, which is also used to sample the
reactions. The ``total`` score gives the total nonelastic rate (the sum of all
reactions in the data); an integer score gives the reaction with that MT
number, or, if the data have no such reaction, the sum over its components
for MT 4 (MT 50-91) and MT 103-107 (MT 600-649, ..., 800-849). With nuclide
bins, the microscopic cross section of each nuclide is multiplied by its atom
density. The bias factor does not change the expected rates, since the
particle weight is reduced by exactly the expected weight removed by
reactions. Ions have no collisions, so analog and collision estimators score
nothing for them.

Reactions Above the Data: INCL++
++++++++++++++++++++++++++++++++

Evaluated light-ion reaction data end at 200 MeV or below, and neutron data
at 20-200 MeV. When OpenMC is built with ``OPENMC_USE_INCL`` (against a
Geant4 installation, found with ``geant4-config``) and the ``incl`` option of
the ``csda`` settings is on, reactions above these energies are sampled with
the Liege intranuclear cascade model INCL++ followed by the Geant4
pre-compound and evaporation de-excitation:

- n, p, d, t, :sup:`3`\ He and alpha above ``incl_energy`` (200 MeV by
  default) react with any nuclide of the material; neutrons do so already
  above the top of the neutron data if that is lower.
- The inelastic cross sections are the Glauber-Gribov parametrizations of
  Geant4, tabulated for every nuclide of every material at initialization.
- Emitted n, p, d, t, :sup:`3`\ He and alpha particles (and photons, if
  photon transport is on) are banked as secondaries. Pions, heavier
  fragments and the residual nucleus are not transported, and their energy
  is not tallied.
- The Geant4 random number engine is seeded from the particle's random
  number stream before each reaction, so results are reproducible. Geant4
  is initialized in a separate thread, and every OpenMP thread is set up as
  a Geant4 worker with its own INCL++ instance.

.. code-block:: python

    settings.csda = {'nuclear_reactions': True, 'incl': True,
                     'incl_energy': 200e6, 'energy_bounds': [1e3, 2e9]}

The Geant4 data sets (``G4ENSDFSTATEDATA``, ``G4LEVELGAMMADATA``,
``G4INCLDATA``, ...) must be found through their environment variables.

Activation by Charged Particles
+++++++++++++++++++++++++++++++

Depletion with :class:`openmc.deplete.IndependentOperator` can include the
transmutation by protons, deuterons, tritons, :sup:`3`\ He and alpha
particles (``openmc.deplete.activation``):

- :class:`openmc.deplete.ChargedActivationData` reads the production cross
  section of every residual nucleus and light particle from an ENDF-6
  charged-particle evaluation: MF3 cross sections times the MF6 product
  yields; reactions without MF6 products give the residual of their MT
  number. Elastic scattering, sums and gas production MTs are not reactions.
  Final-state data (MF10) give the production of isomers, e.g. in the TENDL
  group files distributed with FISPACT-II; these files are also read for
  neutrons, with channels such as ``(n,x)W183_m1``.
- :func:`openmc.deplete.add_charged_channels` adds to a depletion chain one
  channel per residual, named e.g. ``(p,x)Re184``, from the target to the
  residual, and one channel per light particle, e.g. ``(p,gas)He4``, which
  leaves the target unchanged and only produces the light nuclide. Residuals
  without decay data in the chain are added as stable nuclides.
- :func:`openmc.deplete.charged_microxs` averages the channels over the
  groups of a tallied charged-particle flux (flat per unit lethargy within a
  group), and :func:`openmc.deplete.combine_microxs` places these groups after
  the neutron groups, so that the reaction rates
  :math:`\sum_g \sigma_g \phi_g` of the operator include all particles.

The fluxes are cell track-length tallies per source particle, and
``normalization_mode='source-rate'`` scales them with the beam current.

.. code-block:: python

    chain = openmc.deplete.Chain.from_xml('chain_endfb80.xml')
    data = [openmc.deplete.ChargedActivationData.from_endf(f)
            for f in proton_endf_files]
    openmc.deplete.add_charged_channels(chain, data)
    micro_p = openmc.deplete.charged_microxs(data, proton_edges)
    micro, flux = openmc.deplete.combine_microxs(
        [(micro_n, [neutron_flux.sum()]), (micro_p, proton_flux)])
    op = openmc.deplete.IndependentOperator(
        [target], [flux], [micro], chain_file=chain,
        normalization_mode='source-rate')

Displacements per Atom
++++++++++++++++++++++

:meth:`openmc.deplete.Results.get_dpa` gives the displacement rate and the
accumulated displacements per atom of a depleted material as in FISPACT-II.
The damage energy cross sections :math:`d_{i,g}` (MT 444, eV-b) of each
nuclide, read from ENDF-6 files with
:func:`openmc.deplete.damage_energy_from_endf` or from the HDF5 neutron data
with :func:`openmc.deplete.damage_energy_from_hdf5`, are combined with the
group fluxes :math:`\phi_g` of the transport in the NRT model:

.. math::

    \dot{D}(t) = \frac{\eta}{\sum_i N_i(t)} \sum_i N_i(t)
                 \frac{\sum_g d_{i,g} \phi_g}{2 E_d(Z_i)}

where :math:`N_i(t)` are the atoms after transmutation, :math:`\eta = 0.8`
and :math:`E_d` the displacement energies of FISPACT-II
(:data:`openmc.deplete.DISPLACEMENT_ENERGY`, 25 eV for other elements). The
rate is given per second or per year; the accumulated DPA integrates it over
the depletion steps with their source rates.

Light ions displace atoms mainly by Coulomb scattering on the nuclei.
:func:`openmc.deplete.coulomb_damage_xs` integrates the screened Coulomb
cross section (Lindhard scattering function with the Thomas-Fermi fit,
relativistic kinematics and maximum recoil energy),

.. math::

    \frac{d\sigma}{dT} = \frac{2\pi (Z_1 Z_2 e^2)^2}{M_2 c^2 \beta^2 T^2}
    \, 2 t^{1/2} f(t^{1/2}), \quad
    t = \frac{a^2 M_2 c^2 \beta^2 T}{8 (Z_1 Z_2 e^2)^2},

with the Robinson damage energy of the recoil and the NRT displacement
function, including one displacement between :math:`E_d` and
:math:`2E_d/\eta`. The heavy recoils of their nuclear reactions are added
with :func:`openmc.deplete.recoil_damage_from_endf` from the residual energy
distributions of the evaluations (MF6). Both return equivalent damage energy
cross sections that combine with the fluxes of each ion in
:func:`openmc.deplete.get_dpa` or :func:`openmc.deplete.dpa_per_source`.

Primary Knock-on Atoms
++++++++++++++++++++++

:func:`openmc.deplete.pka_spectra` folds recoil matrices
:math:`\sigma(g \to h)`, from incident group :math:`g` to recoil-energy
group :math:`h`, with the group fluxes of the transport,
:math:`P_h = \sum_g \sigma(g \to h) \phi_g`, in PKAs per second per
target atom, and sums them by recoil nuclide and element with the atom
fractions of the material (e.g. at each depletion step). Each recoil group
is converted to damage energy (Robinson partition) and NRT displacements,
either linear in the damage energy (as SPECTRA-PKA) or with the threshold of
the NRT function. Recoil matrices (:class:`openmc.deplete.PKAData`) are

- read from the NJOY-processed files distributed for SPECTRA-PKA, with the
  recoil of radiative capture estimated from momentum conservation with a
  single photon carrying the Q value;
- computed for the Coulomb scattering of light ions with the screened
  Coulomb cross section of the DPA module;
- computed from the energy distributions of the products of ENDF-6
  evaluations (MF6, laboratory frame).

The incident flux is rebinned to the groups of the matrices assuming a flux
constant per unit energy within each group.

Gas Production
++++++++++++++

The light nuclides emitted by reactions (H1, H2, H3, He3, He4) are channels
of the depletion chain and decay with it (e.g. H3 to He3), so the depleted
inventory holds the accumulated gas. :meth:`openmc.deplete.Results.get_gas`
returns it in appm (atoms per million atoms of the material), atoms or
atom/cm3, as the APPM output of FISPACT-II, and
:meth:`openmc.deplete.Results.get_gas_rate` the production rate in each
step. Inelastic scattering, which re-emits the projectile, produces no gas.

Ions of the beam that stop in the material are not produced by reactions.
:func:`openmc.deplete.stopped_fraction` estimates them per source ion as one
minus the ions removed by reactions (removal cross sections collapsed with
the ion flux) and the leakage; they are added with the ``implanted``
argument, e.g. ``implanted={'H1': f}`` for a proton beam.

Scoring Track-Length Tallies
++++++++++++++++++++++++++++

A track-length tally is scored on every substep only if its result can depend
on the energy or time within the flight. Tallies that score only ``flux``,
with any combination of cell, cell instance, distribcell, material, universe,
particle, and regular or rectilinear mesh filters, depend only on the path of
the particle. For these, the substeps are added up and scored once per
straight segment travelled at constant weight. A segment ends when a biased
reaction reduces the weight, when multiple scattering changes the direction,
and at the end of the flight. A 50 MeV deuteron takes about 1250 substeps with
the default settings, so this removes most of the cost of such tallies (mesh
ray tracing in particular). The results are those of per-substep scoring up to
round-off. Tallies are also only evaluated for the particle types admitted by
their particle filter, and a regular or rectilinear mesh scores a track that
starts and ends in the same element without ray tracing.
