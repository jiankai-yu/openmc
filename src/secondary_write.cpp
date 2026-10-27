#include "openmc/secondary_write.h"

#include <fmt/format.h>

#include "openmc/bank.h"
#include "openmc/cell.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/particle.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"
#include "openmc/state_point.h"

#ifdef OPENMC_MPI
#include <mpi.h>
#endif

namespace openmc {

namespace {

bool written {false};         //!< has the file been written?
int64_t n_batches_banked {0}; //!< number of complete batches in the bank
int64_t size_last_batch {0};  //!< bank size at the end of the last batch

} // namespace

void secondary_write_reserve_bank()
{
  written = false;
  n_batches_banked = 0;
  size_last_batch = 0;
  simulation::secondary_write_bank.reserve(
    settings::secondary_write_config.max_particles);
}

void secondary_write_record(const Particle& p, const SourceSite& site)
{
  const auto& cfg = settings::secondary_write_config;
  if (written || simulation::current_batch <= settings::n_inactive)
    return;

  if (!cfg.particles.empty() &&
      cfg.particles.count(site.particle.pdg_number()) == 0)
    return;
  if (site.E < cfg.energy_min || site.E > cfg.energy_max)
    return;

  if (!cfg.material_ids.empty()) {
    int i_mat = p.material();
    if (i_mat < 0 || cfg.material_ids.count(model::materials[i_mat]->id_) == 0)
      return;
  }

  // A cell matches at any level of the geometry
  if (!cfg.cell_ids.empty()) {
    bool found = false;
    for (int j = 0; j < p.n_coord(); ++j) {
      int i_cell = p.coord(j).cell();
      if (i_cell >= 0 && cfg.cell_ids.count(model::cells[i_cell]->id_) > 0) {
        found = true;
        break;
      }
    }
    if (!found)
      return;
  }

  simulation::secondary_write_bank.thread_safe_append(site);
}

void secondary_write_flush_bank()
{
  if (written || simulation::current_batch <= settings::n_inactive)
    return;

  auto& bank = simulation::secondary_write_bank;

  // A full bank may have dropped particles during this batch, in which case
  // the particles of this batch are removed on all processes
  int full = bank.full() ? 1 : 0;
#ifdef OPENMC_MPI
  MPI_Allreduce(MPI_IN_PLACE, &full, 1, MPI_INT, MPI_MAX, mpi::intracomm);
#endif
  if (full) {
    bank.resize(size_last_batch);
  } else {
    size_last_batch = bank.size();
    ++n_batches_banked;
  }

  bool last_batch = (simulation::current_batch == settings::n_batches);
  if (!full && !last_batch)
    return;

  if (full) {
    warning(fmt::format(
      "The secondary particle bank is full. Particles of batch {} and later "
      "batches are not written; increase max_particles to write all batches.",
      simulation::current_batch));
  }

  int64_t n_source =
    n_batches_banked * settings::n_particles * settings::gen_per_batch;

  auto index = mpi::calculate_parallel_index_vector(bank.size());
  span<SourceSite> bankspan(bank.begin(), bank.size());
  auto filename = settings::path_output + "secondary_source";
  write_source_point(
    filename, bankspan, index, settings::secondary_write_config.mcpl_write);

  // Number of source particles needed to normalize the secondary particles
  if (!settings::secondary_write_config.mcpl_write && mpi::master) {
    hid_t file_id = file_open(filename + ".h5", 'a');
    write_attribute(file_id, "n_source_particles", n_source);
    file_close(file_id);
  }
  write_message(
    "Secondary particles of {} source particles written.", n_source, 5);

  written = true;
  bank.clear();
}

} // namespace openmc
