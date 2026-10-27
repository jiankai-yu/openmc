//! \file incl_interface.h
//! Nuclear reactions above the range of the evaluated data, sampled with the
//! Liege intranuclear cascade model INCL++ followed by the Geant4
//! de-excitation (evaporation with Weisskopf-Ewing or GEM channels, fission,
//! photon evaporation), through Geant4 (built with OPENMC_USE_INCL).

#ifndef OPENMC_INCL_INTERFACE_H
#define OPENMC_INCL_INTERFACE_H

#include "openmc/particle_type.h"

namespace openmc {

class Particle;

//! Whether OpenMC was built with INCL++ support
bool incl_available();

//! Set up Geant4 particle definitions and the inelastic cross section tables
//! of the nuclides in all materials. Called once, after the nuclear data are
//! read, if settings::incl is on.
void incl_initialize();

//! Energy above which neutrons react through INCL++ [eV]: the lower of
//! settings::incl_energy and the top of the neutron data
double incl_neutron_energy();

//! Macroscopic inelastic cross section [1/cm] of a material for a particle
//! type at energy E [eV], from the Glauber-Gribov parametrizations of Geant4
//
//! \param i_material Index in model::materials
//! \param type Incident particle (n, p, d, t, 3He or alpha)
//! \param E Kinetic energy [eV]
//! \param density_mult Density multiplier of the cell
double incl_macro_xs(
  int i_material, ParticleType type, double E, double density_mult);

//! Sample a nuclear reaction of the particle in its material with INCL++ and
//! bank the light reaction products (n, p, d, t, 3He, alpha, and photons if
//! photon transport is on) with the given weight. Pions, heavier fragments
//! and the residual nucleus are not transported. If settings::incl_residues
//! is on, the production of all nuclei (Z >= 1) is scored.
void incl_sample(Particle& p, double wgt);

//! Add the residual nuclide production of the finished batch to the
//! accumulated results (if settings::incl_residues is on)
void incl_accumulate_residues();

//! Write the residual nuclide production per unit source weight (mean and
//! standard deviation over batches) of each material to residues.h5, with
//! the number of INCL++ reactions per unit source weight
void incl_write_residues();

} // namespace openmc

#endif // OPENMC_INCL_INTERFACE_H
