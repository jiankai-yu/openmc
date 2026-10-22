#include "openmc/photonuclear.h"

#include <cmath>
#include <set>
#include <string>
#include <unordered_map>

#include <fmt/core.h>

#include "openmc/constants.h"
#include "openmc/cross_sections.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/material.h"
#include "openmc/math_functions.h"
#include "openmc/nuclide.h"
#include "openmc/particle.h"
#include "openmc/random_lcg.h"
#include "openmc/settings.h"

namespace openmc {

//==============================================================================
// Global variables
//==============================================================================

namespace data {
vector<unique_ptr<ChargedNuclide>> photonuclear_nuclides;
vector<int> photonuclear_nuclide_index;
} // namespace data

namespace {

//! Index in photonuclear_nuclides of each nuclide name
std::unordered_map<std::string, int> photonuclear_map;

//! Transported type of a product: light nuclei given by name ("H1", "He4")
//! become the corresponding charged particles
ParticleType transported_type(ParticleType type)
{
  if (type == ParticleType {"H1"})
    return ParticleType::proton();
  if (type == ParticleType {"H2"})
    return ParticleType::deuteron();
  if (type == ParticleType {"H3"})
    return ParticleType::triton();
  if (type == ParticleType {"He3"})
    return ParticleType::helion();
  if (type == ParticleType {"He4"})
    return ParticleType::alpha();
  return type;
}

//! Whether a product of a photonuclear reaction is banked
bool is_banked(ParticleType type)
{
  if (type.is_neutron())
    return true;
  if (type.is_photon())
    return settings::photon_transport;
  if (type == ParticleType::proton() || type == ParticleType::deuteron() ||
      type == ParticleType::triton() || type == ParticleType::helion() ||
      type == ParticleType::alpha())
    return settings::csda_transport;
  return false;
}

} // namespace

//==============================================================================
// Non-member functions
//==============================================================================

void read_photonuclear_data()
{
  std::set<std::string> missing;
  bool any = false;
  for (auto& mat : model::materials) {
    auto& d = mat->photonuclear_;
    d = ChargedMaterialData {};
    for (int i = 0; i < mat->nuclide_.size(); ++i) {
      const std::string& name = data::nuclides[mat->nuclide_[i]]->name_;
      auto it = photonuclear_map.find(name);
      if (it == photonuclear_map.end()) {
        auto lib = data::library_map.find({Library::Type::photonuclear, name});
        if (lib == data::library_map.end()) {
          missing.insert(name);
          continue;
        }
        const auto& filename = data::libraries[lib->second].path_;
        write_message(
          6, "Reading {} photonuclear data from {}", name, filename);
        hid_t file_id = file_open(filename, 'r');
        check_data_version(file_id);
        hid_t group = open_group(file_id, name.c_str());
        data::photonuclear_nuclides.push_back(
          make_unique<ChargedNuclide>(group, ParticleType::photon()));
        data::photonuclear_nuclides.back()->name_ = name;
        data::photonuclear_nuclide_index.push_back(mat->nuclide_[i]);
        close_group(group);
        file_close(file_id);
        it =
          photonuclear_map.emplace(name, data::photonuclear_nuclides.size() - 1)
            .first;
      }
      d.nuclide.push_back(it->second);
      d.density.push_back(mat->atom_density_(i));
      any = true;
    }
  }

  if (!any) {
    warning("Photonuclear reactions are turned on, but no photonuclear data "
            "were found in cross_sections.xml.");
  }
  for (const auto& name : missing) {
    warning(fmt::format(
      "No photonuclear data for {}; no photonuclear reactions on it.", name));
  }
}

double photonuclear_macro_xs(
  const ChargedMaterialData& d, double E, double density_mult)
{
  double xs = 0.0;
  for (int j = 0; j < d.nuclide.size(); ++j) {
    xs += d.density[j] * data::photonuclear_nuclides[d.nuclide[j]]->total(E);
  }
  return xs * density_mult;
}

void photon_cm_to_lab(
  double E_gamma, double m_target, double m_product, double& E_out, double& mu)
{
  // Velocity of the center of mass of the photon and the target at rest
  double beta = E_gamma / (E_gamma + m_target);
  double gamma = 1.0 / std::sqrt(1.0 - beta * beta);

  double e_cm = E_out + m_product;
  double p_cm = std::sqrt(E_out * (E_out + 2.0 * m_product));
  double p_par = gamma * (p_cm * mu + beta * e_cm);
  double p_perp2 = p_cm * p_cm * std::max(1.0 - mu * mu, 0.0);
  double e_lab = gamma * (e_cm + beta * p_cm * mu);

  E_out = std::max(e_lab - m_product, 0.0);
  double p_lab = std::sqrt(p_par * p_par + p_perp2);
  mu = (p_lab > 0.0) ? std::max(-1.0, std::min(1.0, p_par / p_lab)) : 1.0;
}

void sample_photonuclear(Particle& p)
{
  const auto& d = model::materials[p.material()]->photonuclear_;
  double E = p.E();
  uint64_t* seed = p.current_seed();

  // Select the target nuclide
  double total = 0.0;
  for (int j = 0; j < d.nuclide.size(); ++j) {
    total += d.density[j] * data::photonuclear_nuclides[d.nuclide[j]]->total(E);
  }
  if (total <= 0.0)
    return;
  double cutoff = prn(seed) * total;
  int j = 0;
  double prob = 0.0;
  for (; j < d.nuclide.size() - 1; ++j) {
    prob += d.density[j] * data::photonuclear_nuclides[d.nuclide[j]]->total(E);
    if (cutoff < prob)
      break;
  }
  int i_nuc = d.nuclide[j];
  const auto& nuc = *data::photonuclear_nuclides[i_nuc];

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

  // Bank the products. Delayed photofission neutrons are emitted at once
  // (the time of emission is not tracked).
  double m_target = nuc.awr_ * MASS_NEUTRON_EV;
  double wgt = p.wgt();
  for (int k = 0; k < rx->products.size(); ++k) {
    const auto& product = rx->products[k];
    ParticleType type = transported_type(product.particle_);
    if (!is_banked(type))
      continue;
    double y = (*product.yield_)(E);
    int n = static_cast<int>(y + prn(seed));
    for (int m = 0; m < n; ++m) {
      double E_out;
      double mu;
      product.sample(E, E_out, mu, seed);
      if (rx->center_of_mass[k]) {
        photon_cm_to_lab(E, m_target, type.mass() * AMU_EV, E_out, mu);
      }
      if (!(E_out > 0.0))
        continue;
      Direction u = rotate_angle(p.u(), mu, nullptr, seed);
      p.create_secondary(wgt, u, E_out, type);
    }
  }

  // The photon is absorbed
  p.event() = TallyEvent::ABSORB;
  p.event_mt() = rx->mt;
  p.event_nuclide() = data::photonuclear_nuclide_index[i_nuc];
  p.wgt() = 0.0;
  p.E() = 0.0;
}

void free_memory_photonuclear()
{
  data::photonuclear_nuclides.clear();
  data::photonuclear_nuclide_index.clear();
  photonuclear_map.clear();
}

} // namespace openmc
