//! \file rod_search.h
//! Critical control rod position search during the eigenvalue iterations

#ifndef OPENMC_ROD_SEARCH_H
#define OPENMC_ROD_SEARCH_H

#include <cstdint>
#include <utility>

#include "hdf5.h"
#include "pugixml.hpp"

#include "openmc/constants.h"
#include "openmc/position.h"
#include "openmc/vector.h"

namespace openmc {

//==============================================================================
//! On-the-fly critical control rod position search
//!
//! A control group is a set of cells filled with universes (the rods of a
//! bank) that move together along one axis. Their displacement z [cm] from
//! the translations the cells have in the model is corrected after each
//! generation in proportion to the deviation of the generation k-effective
//! from its target,
//!
//!   z <- clamp(z - direction * (k - k_target) * 1e5 * gain, lower, upper),
//!
//! with the gain in cm per pcm (about the inverse of the largest
//! differential rod worth) and direction = +1 if a positive displacement
//! withdraws the rods. The critical position is the average displacement
//! over the active generations.
//==============================================================================

struct RodSearch {
  bool active {false};
  vector<int32_t> cell_ids; //!< Filled cells moved together
  int axis {2};             //!< Axis of the motion (0, 1, 2 = x, y, z)
  double initial {0.0};     //!< Initial displacement [cm]
  double lower {-INFTY};    //!< Lower limit of the displacement [cm]
  double upper {INFTY};     //!< Upper limit of the displacement [cm]
  double k_target {1.0};    //!< Target k-effective
  double gain {0.01};       //!< Feedback gain [cm per pcm]
  double direction {1.0};   //!< +1: a positive displacement withdraws
  double max_step {INFTY};  //!< Largest move in one generation [cm]

  double position {0.0};  //!< Current displacement [cm]
  vector<int> cells;      //!< Indices of the cells in model::cells
  vector<Position> base;  //!< Translations of the cells at zero displacement
  vector<double> history; //!< Displacement used in each generation [cm]
};

namespace simulation {
extern RodSearch rod_search;
} // namespace simulation

//! Read the <rod_search> element of settings.xml
void read_rod_search(pugi::xml_node root);

//! Select the cells and apply the initial displacement
void rod_search_init();

//! Record the displacement of the generation just completed and correct it
//! with the generation k-effective
void rod_search_update();

//! Move the cells of the control group to a displacement [cm]
void rod_search_apply(double position);

//! Mean and standard error of the displacement over the active generations
std::pair<double, double> rod_search_result();

//! Write the search history to a statepoint file
void write_rod_search(hid_t file_id);

} // namespace openmc

#endif // OPENMC_ROD_SEARCH_H
