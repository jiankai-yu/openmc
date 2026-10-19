//! \file boron_search.h
//! Critical boron concentration search during the eigenvalue iterations

#ifndef OPENMC_BORON_SEARCH_H
#define OPENMC_BORON_SEARCH_H

#include <cstdint>
#include <utility>

#include "hdf5.h"
#include "pugixml.hpp"

#include "openmc/vector.h"

namespace openmc {

//==============================================================================
//! On-the-fly critical boron concentration search
//!
//! After each generation, the boron concentration of the selected (water)
//! materials is corrected in proportion to the deviation of the generation
//! k-effective from its target,
//!
//!   C <- max(C + (k - k_target) * 1e5 * k_to_ppm, 0),
//!
//! with C in ppm of the water mass (H and O isotopes) of each material and
//! k_to_ppm the inverse boron worth in ppm per pcm. The critical boron
//! concentration is the average concentration over the active generations.
//==============================================================================

struct BoronSearch {
  bool active {false};
  double initial {0.0};        //!< Initial concentration [ppm]
  double k_to_ppm {0.1};       //!< Feedback gain [ppm per pcm]
  double k_target {1.0};       //!< Target k-effective
  double b10_fraction {0.184309848289843}; //!< B10 mass fraction of boron
  vector<int32_t> material_ids;            //!< Materials (empty: automatic)

  double ppm {0.0};       //!< Current concentration [ppm]
  vector<int> materials;  //!< Indices of the materials in model::materials
  vector<double> history; //!< Concentration used in each generation [ppm]
};

namespace simulation {
extern BoronSearch boron_search;
} // namespace simulation

//! Read the <boron_search> element of settings.xml
void read_boron_search(pugi::xml_node root);

//! Select the materials and apply the initial concentration
void boron_search_init();

//! Record the concentration of the generation just completed and correct it
//! with the generation k-effective
void boron_search_update();

//! Set the boron concentration [ppm] of the selected materials
void boron_search_apply(double ppm);

//! Mean and standard error of the concentration over the active generations
//! (the error accounts for the lag-1 autocorrelation of the iterates)
std::pair<double, double> boron_search_result();

//! Mean and standard error of the iterates of a search over the active
//! generations, or (current, 0) before the active generations
std::pair<double, double> search_average(
  const vector<double>& history, double current);

//! Write the search history to a statepoint file
void write_boron_search(hid_t file_id);

} // namespace openmc

#endif // OPENMC_BORON_SEARCH_H
