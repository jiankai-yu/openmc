#include "openmc/charged_reactions.h"

#include "openmc/constants.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <set>
#include <unordered_map>

#include <fmt/core.h>

#include "openmc/cross_sections.h"
#include "openmc/csda.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/math_functions.h"
#include "openmc/nuclide.h"
#include "openmc/particle.h"
#include "openmc/random_lcg.h"
#include "openmc/search.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"

namespace openmc {

//==============================================================================
// Global variables
//==============================================================================

namespace data {
vector<unique_ptr<ChargedNuclide>> charged_nuclides;
std::unordered_map<std::string, int> charged_nuclide_map;
vector<vector<int>> charged_nuclide_index;
} // namespace data

namespace {

// Type of the data library holding reactions of an incident particle
Library::Type library_type(ParticleType type)
{
  if (type == ParticleType::proton())
    return Library::Type::proton;
  if (type == ParticleType::deuteron())
    return Library::Type::deuteron;
  if (type == ParticleType::triton())
    return Library::Type::triton;
  if (type == ParticleType::helion())
    return Library::Type::helion;
  return Library::Type::alpha;
}

constexpr std::array<ParticleType, N_CSDA_TYPES> CSDA_TYPES {
  ParticleType::proton(), ParticleType::deuteron(), ParticleType::triton(),
  ParticleType::helion(), ParticleType::alpha()};

// Weighted track length of each charged particle type in materials
// (track_total) and, per material, the part along which reactions with
// nuclides without data were not sampled (track_no_data, indexed by
// csda_index * n_materials + material)
vector<double> track_total;
vector<double> track_no_data;

// Particle types for which no library at all is in cross_sections.xml
std::set<std::string> types_without_library;

// Comma-separated list of names
std::string join(const vector<std::string>& names)
{
  std::string s;
  for (const auto& n : names)
    s += (s.empty() ? "" : ", ") + n;
  return s;
}

} // namespace

//==============================================================================
// ChargedReaction implementation
//==============================================================================

double ChargedReaction::evaluate(int i, double f) const
{
  int j = i - threshold;
  if (j < 0)
    return 0.0;
  if (j + 1 >= xs.size())
    return xs.back();
  return (1.0 - f) * xs[j] + f * xs[j + 1];
}

void cm_to_lab(double E, double m_projectile, double m_target, double m_product,
  double& E_out, double& mu)
{
  // Energy that a product of the given mass would have if moving with the
  // velocity of the center of mass
  double m_sum = m_projectile + m_target;
  double E_cm = m_projectile * m_product * E / (m_sum * m_sum);

  double E_lab = E_out + E_cm + 2.0 * mu * std::sqrt(E_out * E_cm);
  if (E_lab > 0.0) {
    mu = (mu * std::sqrt(E_out) + std::sqrt(E_cm)) / std::sqrt(E_lab);
    mu = std::clamp(mu, -1.0, 1.0);
  } else {
    E_lab = 0.0;
    mu = 1.0;
  }
  E_out = E_lab;
}

//==============================================================================
// ChargedNuclide implementation
//==============================================================================

ChargedNuclide::ChargedNuclide(hid_t group, ParticleType incident)
  : incident_ {incident}
{
  read_attribute(group, "atomic_weight_ratio", awr_);
  read_dataset(group, "energy", energy_);
  total_.assign(energy_.size(), 0.0);

  hid_t rxs_group = open_group(group, "reactions");
  for (const auto& name : group_names(rxs_group)) {
    hid_t rx_group = open_group(rxs_group, name.c_str());
    ChargedReaction rx;
    read_attribute(rx_group, "mt", rx.mt);
    read_attribute(rx_group, "Q_value", rx.q_value);

    // Elastic scattering is not treated as a nuclear reaction
    if (rx.mt == 2) {
      close_group(rx_group);
      continue;
    }

    hid_t dset = open_dataset(rx_group, "xs");
    read_attribute(dset, "threshold_idx", rx.threshold);
    read_dataset(dset, rx.xs);
    close_dataset(dset);

    int n_product;
    read_attribute(rx_group, "n_product", n_product);
    for (int j = 0; j < n_product; ++j) {
      hid_t pgroup = open_group(rx_group, fmt::format("product_{}", j));
      rx.products.emplace_back(pgroup);
      int cm = 0;
      if (attribute_exists(pgroup, "center_of_mass"))
        read_attribute(pgroup, "center_of_mass", cm);
      rx.center_of_mass.push_back(cm != 0);
      close_group(pgroup);
    }
    close_group(rx_group);

    for (int k = 0; k < rx.xs.size(); ++k)
      total_[rx.threshold + k] += rx.xs[k];
    reactions_.push_back(std::move(rx));
  }
  close_group(rxs_group);
}

void ChargedNuclide::energy_index(double E, int& i, double& f) const
{
  int n = energy_.size();
  if (E <= energy_.front()) {
    i = 0;
    f = 0.0;
  } else if (E >= energy_.back()) {
    i = n - 2;
    f = 1.0;
  } else {
    i = lower_bound_index(energy_.begin(), energy_.end(), E);
    f = (E - energy_[i]) / (energy_[i + 1] - energy_[i]);
  }
}

double ChargedNuclide::total(double E) const
{
  int i;
  double f;
  energy_index(E, i, f);
  return (1.0 - f) * total_[i] + f * total_[i + 1];
}

double ChargedNuclide::reaction_xs(int mt, double E) const
{
  int i;
  double f;
  energy_index(E, i, f);

  double xs = 0.0;
  bool found = false;
  for (const auto& rx : reactions_) {
    if (rx.mt == mt) {
      xs += rx.evaluate(i, f);
      found = true;
    }
  }
  if (found)
    return xs;

  // Redundant reactions: sum over the levels of the emitted particle
  int first, last;
  if (mt == 4) {
    first = 50;
    last = 91;
  } else if (mt >= 103 && mt <= 107) {
    first = 600 + 50 * (mt - 103);
    last = first + 49;
  } else {
    return 0.0;
  }
  for (const auto& rx : reactions_) {
    if (rx.mt >= first && rx.mt <= last)
      xs += rx.evaluate(i, f);
  }
  return xs;
}

//==============================================================================
// ChargedMaterialData implementation
//==============================================================================

double ChargedMaterialData::macro_xs(double E, double density_mult) const
{
  double xs = 0.0;
  for (int j = 0; j < nuclide.size(); ++j) {
    xs += density[j] * data::charged_nuclides[nuclide[j]]->total(E);
  }
  return xs * density_mult;
}

double ChargedMaterialData::macro_reaction_xs(
  int mt, double E, double density_mult) const
{
  double xs = 0.0;
  for (int j = 0; j < nuclide.size(); ++j) {
    xs += density[j] * data::charged_nuclides[nuclide[j]]->reaction_xs(mt, E);
  }
  return xs * density_mult;
}

//==============================================================================
// Non-member functions
//==============================================================================

bool init_charged_material(Material& mat, std::set<std::string>* missing)
{
  // Particle types for which any library is present
  std::set<Library::Type> available;
  for (const auto& lib : data::libraries) {
    available.insert(lib.type_);
  }

  bool any = false;
  mat.csda_nuclear_.assign(N_CSDA_TYPES, ChargedMaterialData {});
  for (auto type : CSDA_TYPES) {
    Library::Type lib_type = library_type(type);
    auto& d = mat.csda_nuclear_[csda_index(type)];
    std::string particle = csda_particle_name(type);

    // Atom fraction of the nuclides without data
    double density_total = 0.0;
    double density_missing = 0.0;
    for (int i = 0; i < mat.nuclide_.size(); ++i)
      density_total += mat.atom_density_(i);

    if (available.count(lib_type) == 0) {
      // No library of this particle type at all: no reactions in any material
      types_without_library.insert(particle);
      for (int i = 0; i < mat.nuclide_.size(); ++i)
        d.missing.push_back(data::nuclides[mat.nuclide_[i]]->name_);
      d.missing_fraction = mat.nuclide_.empty() ? 0.0 : 1.0;
      continue;
    }

    for (int i = 0; i < mat.nuclide_.size(); ++i) {
      const std::string& name = data::nuclides[mat.nuclide_[i]]->name_;
      std::string key = particle + ":" + name;

      auto it = data::charged_nuclide_map.find(key);
      if (it == data::charged_nuclide_map.end()) {
        auto lib = data::library_map.find({lib_type, name});
        if (lib == data::library_map.end()) {
          if (missing)
            missing->insert(fmt::format("{} + {}", particle, name));
          d.missing.push_back(name);
          density_missing += mat.atom_density_(i);
          continue;
        }
        const auto& filename = data::libraries[lib->second].path_;
        write_message(
          6, "Reading {} {} data from {}", name, particle, filename);
        hid_t file_id = file_open(filename, 'r');
        check_data_version(file_id);
        hid_t group = open_group(file_id, name.c_str());
        data::charged_nuclides.push_back(
          make_unique<ChargedNuclide>(group, type));
        data::charged_nuclides.back()->name_ = name;
        close_group(group);
        file_close(file_id);
        it = data::charged_nuclide_map
               .emplace(key, data::charged_nuclides.size() - 1)
               .first;
      }
      d.nuclide.push_back(it->second);
      d.density.push_back(mat.atom_density_(i));
      any = true;

      // Index for reaction rate tallies of individual nuclides
      auto& index = data::charged_nuclide_index;
      if (index.size() < N_CSDA_TYPES)
        index.resize(N_CSDA_TYPES);
      auto& row = index[csda_index(type)];
      if (row.size() < data::nuclides.size())
        row.resize(data::nuclides.size(), C_NONE);
      row[mat.nuclide_[i]] = it->second;
    }
    if (density_total > 0.0)
      d.missing_fraction = density_missing / density_total;
  }
  return any;
}

void read_charged_nuclear_data()
{
  types_without_library.clear();
  bool any = false;
  for (auto& mat : model::materials) {
    any |= init_charged_material(*mat, nullptr);
  }

  if (!any) {
    warning("Nuclear reactions of heavy charged particles are turned on, but "
            "no charged-particle reaction data were found in "
            "cross_sections.xml.");
  }

  std::string incl_note;
  if (settings::incl) {
    incl_note = fmt::format(" (INCL++ is used for all nuclides above {:.4g} "
                            "MeV.)",
      settings::incl_energy * 1e-6);
  }

  // Particle types without any library
  for (auto type : CSDA_TYPES) {
    std::string particle = csda_particle_name(type);
    if (any && types_without_library.count(particle)) {
      if (settings::incl_missing_data) {
        warning(fmt::format("No {} nuclear reaction data in "
                            "cross_sections.xml: all {} nuclear reactions are "
                            "sampled with INCL++ (incl_missing_data).",
          particle, particle));
      } else {
        warning(fmt::format("No {} nuclear reaction data in "
                            "cross_sections.xml: {}s slow down in every "
                            "material but have no nuclear reactions.{}",
          particle, particle, incl_note));
      }
    }
  }

  // Materials with nuclides without data, for particle types with a library
  for (const auto& mat : model::materials) {
    for (auto type : CSDA_TYPES) {
      std::string particle = csda_particle_name(type);
      if (types_without_library.count(particle))
        continue;
      const auto& d = mat->csda_nuclear_[csda_index(type)];
      if (d.missing.empty())
        continue;
      std::string label = mat->name().empty()
                            ? fmt::format("Material {}", mat->id())
                            : fmt::format("Material {} ({})", mat->id(),
                                mat->name());
      std::string Particle = particle;
      Particle[0] = std::toupper(Particle[0]);
      std::string effect =
        settings::incl_missing_data
          ? fmt::format("{} reactions with these nuclides are sampled with "
                        "INCL++ (incl_missing_data).",
              Particle)
          : fmt::format("{}s that enter this material slow down, but no "
                        "nuclear reactions are sampled with these nuclides.{} "
                        "The track length affected is reported at the end of "
                        "the run.",
              Particle, incl_note);
      warning(fmt::format(
        "{}: no {} nuclear reaction data for {} ({} of {} nuclides, {:.3g} % "
        "of the atoms). {}",
        label, particle, join(d.missing), d.missing.size(),
        mat->nuclide_.size(), 100.0 * d.missing_fraction, effect));
    }
  }
}

void reset_charged_track_counters()
{
  track_total.assign(N_CSDA_TYPES, 0.0);
  track_no_data.assign(N_CSDA_TYPES * model::materials.size(), 0.0);
}

void score_charged_track(
  ParticleType type, int i_material, double length, double length_no_data)
{
  if (track_total.empty())
    return;
  int t = csda_index(type);
#pragma omp atomic
  track_total[t] += length;
  if (length_no_data > 0.0) {
#pragma omp atomic
    track_no_data[t * model::materials.size() + i_material] += length_no_data;
  }
}

void report_charged_missing_data()
{
  if (track_total.empty())
    return;
  int n_mat = model::materials.size();

#ifdef OPENMC_MPI
  // Sum over ranks on the master
  vector<double> buffer(track_total.size());
  MPI_Reduce(track_total.data(), buffer.data(), track_total.size(),
    MPI_DOUBLE, MPI_SUM, 0, mpi::intracomm);
  if (mpi::master)
    track_total = buffer;
  buffer.resize(track_no_data.size());
  MPI_Reduce(track_no_data.data(), buffer.data(), track_no_data.size(),
    MPI_DOUBLE, MPI_SUM, 0, mpi::intracomm);
  if (mpi::master)
    track_no_data = buffer;
#endif
  if (!mpi::master)
    return;

  double n_source = static_cast<double>(settings::n_particles) *
                    simulation::current_batch * settings::gen_per_batch;
  if (n_source <= 0.0)
    return;

  for (auto type : CSDA_TYPES) {
    int t = csda_index(type);
    double total = track_total[t];
    double no_data = 0.0;
    for (int m = 0; m < n_mat; ++m)
      no_data += track_no_data[t * n_mat + m];
    if (no_data <= 0.0 || total <= 0.0)
      continue;

    std::string particle = csda_particle_name(type);
    std::string where;
    for (int m = 0; m < n_mat; ++m) {
      double l = track_no_data[t * n_mat + m];
      if (l <= 0.0)
        continue;
      const auto& mat = *model::materials[m];
      const auto& d = mat.csda_nuclear_[t];
      where += fmt::format(
        "{}material {}{}: {:.4g} cm per source particle, no data for {:.3g} % "
        "of the atoms",
        where.empty() ? "" : "; ", mat.id(),
        mat.name().empty() ? "" : " (" + mat.name() + ")", l / n_source,
        100.0 * d.missing_fraction);
    }
    warning(fmt::format(
      "{:.3g} % of the {} track length in materials ({:.4g} of {:.4g} cm per "
      "source particle) was in materials with nuclides that have no {} "
      "nuclear reaction data. No nuclear reactions were sampled with those "
      "nuclides, so their reaction products are missing from the results. "
      "By material: {}.",
      100.0 * no_data / total, particle, no_data / n_source, total / n_source,
      particle, where));
  }
}

void sample_charged_reaction(
  Particle& p, const ChargedMaterialData& d, double wgt)
{
  double E = p.E();
  uint64_t* seed = p.current_seed();

  // Select the target nuclide
  double total = 0.0;
  for (int j = 0; j < d.nuclide.size(); ++j) {
    total += d.density[j] * data::charged_nuclides[d.nuclide[j]]->total(E);
  }
  if (total <= 0.0)
    return;
  double cutoff = prn(seed) * total;
  int j = 0;
  double prob = 0.0;
  for (; j < d.nuclide.size() - 1; ++j) {
    prob += d.density[j] * data::charged_nuclides[d.nuclide[j]]->total(E);
    if (cutoff < prob)
      break;
  }
  const auto& nuc = *data::charged_nuclides[d.nuclide[j]];

  // Select the reaction
  int i;
  double f;
  nuc.energy_index(E, i, f);
  double xs_total = (1.0 - f) * nuc.total_[i] + f * nuc.total_[i + 1];
  if (xs_total <= 0.0)
    return;
  cutoff = prn(seed) * xs_total;
  prob = 0.0;
  const ChargedReaction* rx = &nuc.reactions_.back();
  for (const auto& r : nuc.reactions_) {
    prob += r.evaluate(i, f);
    if (cutoff < prob) {
      rx = &r;
      break;
    }
  }

  // Bank the reaction products. The angles of the products are given with
  // respect to the direction of the incident particle, in the laboratory or
  // the center-of-mass frame.
  double m_projectile = nuc.incident_.mass();
  double m_target = nuc.awr_ * MASS_NEUTRON_EV / AMU_EV;
  for (int j = 0; j < rx->products.size(); ++j) {
    const auto& product = rx->products[j];
    if (product.particle_.is_photon() && !settings::photon_transport)
      continue;
    double y = (*product.yield_)(E);
    int n = static_cast<int>(y + prn(seed));
    for (int k = 0; k < n; ++k) {
      double E_out;
      double mu;
      product.sample(E, E_out, mu, seed);
      if (rx->center_of_mass[j] && !product.particle_.is_photon()) {
        cm_to_lab(
          E, m_projectile, m_target, product.particle_.mass(), E_out, mu);
      }
      if (!(E_out > 0.0))
        continue;
      Direction u = rotate_angle(p.u(), mu, nullptr, seed);
      p.create_secondary(wgt, u, E_out, product.particle_);
    }
  }
}

double charged_micro_xs(ParticleType type, int i_nuclide, int mt, double E)
{
  const auto& index = data::charged_nuclide_index;
  int k = csda_index(type);
  if (k >= index.size() || i_nuclide >= index[k].size())
    return 0.0;
  int j = index[k][i_nuclide];
  if (j == C_NONE)
    return 0.0;
  const auto& nuc = *data::charged_nuclides[j];
  return (mt == 0) ? nuc.total(E) : nuc.reaction_xs(mt, E);
}

double charged_macro_xs(const Particle& p, int mt, double E)
{
  if (p.material() == MATERIAL_VOID)
    return 0.0;
  const auto& mat = *model::materials[p.material()];
  if (mat.csda_nuclear_.empty())
    return 0.0;
  const auto& d = mat.csda_nuclear_[csda_index(p.type())];
  return (mt == 0) ? d.macro_xs(E, p.density_mult())
                   : d.macro_reaction_xs(mt, E, p.density_mult());
}

void free_memory_charged_reactions()
{
  data::charged_nuclides.clear();
  data::charged_nuclide_map.clear();
  data::charged_nuclide_index.clear();
  track_total.clear();
  track_no_data.clear();
}

} // namespace openmc
