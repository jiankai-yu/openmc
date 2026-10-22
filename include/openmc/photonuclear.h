//! \file photonuclear.h
//! \brief Photonuclear reactions of transported photons

#ifndef OPENMC_PHOTONUCLEAR_H
#define OPENMC_PHOTONUCLEAR_H

#include "openmc/charged_reactions.h"
#include "openmc/memory.h"
#include "openmc/vector.h"

namespace openmc {

class Material;
class Particle;

//==============================================================================
// Global variables
//==============================================================================

namespace data {
//! Photonuclear data of each nuclide that has them. The data use the layout
//! of the charged-particle reaction data with the photon as projectile.
extern vector<unique_ptr<ChargedNuclide>> photonuclear_nuclides;
//! Index in data::nuclides of each entry of photonuclear_nuclides
extern vector<int> photonuclear_nuclide_index;
} // namespace data

//==============================================================================
// Non-member functions
//==============================================================================

//! Read photonuclear data for the nuclides of all materials and set up the
//! per-material data. Data are taken from libraries of type "photonuclear" in
//! cross_sections.xml; nuclides without data have no photonuclear reactions.
void read_photonuclear_data();

//! Macroscopic photonuclear cross section of a material in [1/cm]
//
//! \param[in] d Photonuclear data of the material (Material::photonuclear_)
//! \param[in] E Photon energy in [eV]
//! \param[in] density_mult Density multiplier of the current cell
double photonuclear_macro_xs(
  const ChargedMaterialData& d, double E, double density_mult);

//! Transform the energy and direction cosine of a product of a photonuclear
//! reaction from the center-of-mass to the laboratory frame (Lorentz boost
//! along the photon direction, target at rest)
//
//! \param[in] E_gamma Photon energy in [eV]
//! \param[in] m_target Target mass in [eV/c^2]
//! \param[in] m_product Product mass in [eV/c^2] (zero for a photon)
//! \param[in,out] E_out Kinetic energy of the product in [eV]
//! \param[in,out] mu Direction cosine of the product relative to the photon
void photon_cm_to_lab(
  double E_gamma, double m_target, double m_product, double& E_out, double& mu);

//! Sample a photonuclear reaction of a photon in its current material, bank
//! its neutrons, photons and (with CSDA transport) light ions, and absorb the
//! photon. Heavier residual nuclei deposit their energy locally.
//
//! \param[in,out] p Photon
void sample_photonuclear(Particle& p);

//! Free memory for photonuclear data
void free_memory_photonuclear();

} // namespace openmc

#endif // OPENMC_PHOTONUCLEAR_H
