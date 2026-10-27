#ifndef OPENMC_SECONDARY_WRITE_H
#define OPENMC_SECONDARY_WRITE_H

#include "openmc/particle_data.h"

namespace openmc {

class Particle;

//! Reserve space in the secondary particle bank according to user settings.
void secondary_write_reserve_bank();

//! Bank a secondary particle when it passes the user filters.
//!
//! \param p Particle creating the secondary
//! \param site Secondary particle as it is put in the secondary bank
void secondary_write_record(const Particle& p, const SourceSite& site);

//! Write the secondary particle file at the last batch or when the bank is
//! full. Only complete batches are written so that the file corresponds to a
//! known number of source particles.
void secondary_write_flush_bank();

} // namespace openmc

#endif // OPENMC_SECONDARY_WRITE_H
