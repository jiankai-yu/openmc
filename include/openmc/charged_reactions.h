//! \file charged_reactions.h
//! \brief Nuclear reactions of heavy charged particles transported with CSDA

#ifndef OPENMC_CHARGED_REACTIONS_H
#define OPENMC_CHARGED_REACTIONS_H

#include <set>
#include <string>
#include <unordered_map>

#include "hdf5.h"

#include "openmc/memory.h"
#include "openmc/particle_type.h"
#include "openmc/reaction_product.h"
#include "openmc/vector.h"

namespace openmc {

class Material;
class Particle;

//==============================================================================
//! Nonelastic reaction of a charged particle with a nuclide
//==============================================================================

struct ChargedReaction {
  int mt;                           //!< ENDF MT number
  double q_value;                   //!< Reaction Q value in [eV]
  int threshold;                    //!< Index of the first point of xs
  vector<double> xs;                //!< Cross section in [b]
  vector<ReactionProduct> products; //!< Reaction products

  //! Cross section at the interpolation point (i, f) of the energy grid
  double evaluate(int i, double f) const;
};

//==============================================================================
//! Nuclear reaction data for a charged particle incident on a nuclide
//==============================================================================

class ChargedNuclide {
public:
  //! Read data from the group of a nuclide in an HDF5 file
  ChargedNuclide(hid_t group, ParticleType incident);

  //! Find the interpolation point of an energy on the energy grid
  //! \param[in] E Kinetic energy in [eV]
  //! \param[out] i Index of the lower bounding energy
  //! \param[out] f Interpolation factor
  void energy_index(double E, int& i, double& f) const;

  //! Total nonelastic cross section in [b]
  double total(double E) const;

  std::string name_;      //!< Name of the target nuclide, e.g. "Li7"
  ParticleType incident_; //!< Incident particle
  double awr_;            //!< Target mass relative to the neutron mass
  vector<double> energy_; //!< Incident energies in [eV]
  vector<double> total_;  //!< Total nonelastic cross section in [b]
  vector<ChargedReaction> reactions_; //!< Nonelastic reactions
};

//==============================================================================
//! Nuclear reaction data of one charged particle type in one material
//==============================================================================

struct ChargedMaterialData {
  vector<int> nuclide;    //!< Indices in data::charged_nuclides
  vector<double> density; //!< Atom densities in [atom/b-cm]

  bool empty() const { return nuclide.empty(); }

  //! Macroscopic nonelastic cross section in [1/cm]
  //! \param[in] E Kinetic energy in [eV]
  //! \param[in] density_mult Density multiplier of the current cell
  double macro_xs(double E, double density_mult) const;
};

//==============================================================================
// Global variables
//==============================================================================

namespace data {
extern vector<unique_ptr<ChargedNuclide>> charged_nuclides;
//! Maps "particle:nuclide" (e.g. "deuteron:Li7") to index in charged_nuclides
extern std::unordered_map<std::string, int> charged_nuclide_map;
} // namespace data

//==============================================================================
// Non-member functions
//==============================================================================

//! Read nuclear reaction data of charged particles for all nuclides in the
//! model and set up the per-material data. Data are taken from libraries of
//! type "proton", "deuteron", "triton", "helion", or "alpha" in
//! cross_sections.xml. Nuclides without data have no nuclear reactions.
void read_charged_nuclear_data();

//! Set up the nuclear reaction data of charged particles in a material,
//! reading data of nuclides that have not been loaded yet
//
//! \param[in] mat Material
//! \param[out] missing If not null, names of nuclides without data are added
//! \return Whether data were found for any nuclide of the material
bool init_charged_material(Material& mat, std::set<std::string>* missing);

//! Sample a nonelastic reaction at the current position and energy of a
//! charged particle and bank its products
//
//! \param[in] p Charged particle
//! \param[in] d Reaction data of the particle type in the current material
//! \param[in] wgt Weight given to each product
void sample_charged_reaction(
  Particle& p, const ChargedMaterialData& d, double wgt);

//! Free memory for charged-particle reaction data
void free_memory_charged_reactions();

} // namespace openmc

#endif // OPENMC_CHARGED_REACTIONS_H
