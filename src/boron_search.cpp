#include "openmc/boron_search.h"

#include <algorithm>
#include <cmath>
#include <string>

#include <fmt/core.h>

#include "openmc/capi.h"
#include "openmc/constants.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/nuclide.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"
#include "openmc/xml_interface.h"

namespace openmc {

namespace simulation {
BoronSearch boron_search;
} // namespace simulation

namespace {

//! Nuclides counted in the water mass
bool is_water_nuclide(const std::string& name)
{
  return name == "H1" || name == "H2" || name == "O16" || name == "O17" ||
         name == "O18";
}

//! Position of a nuclide in a material, or -1
int find_nuclide(const Material& mat, const std::string& name)
{
  for (int i = 0; i < mat.nuclide_.size(); ++i) {
    if (data::nuclides[mat.nuclide_[i]]->name_ == name)
      return i;
  }
  return -1;
}

//! Mass density [g/cm3] of nuclide i of a material
double mass_density(const Material& mat, int i)
{
  double awr = data::nuclides[mat.nuclide_[i]]->awr_;
  return mat.atom_density_(i) * awr * MASS_NEUTRON / N_AVOGADRO;
}

//! Recompute the total atom, mass and charge densities after a change of
//! nuclide densities
void update_totals(Material& mat)
{
  mat.density_ = 0.0;
  mat.density_gpcc_ = 0.0;
  mat.charge_density_ = 0.0;
  for (int i = 0; i < mat.nuclide_.size(); ++i) {
    const auto& nuc = data::nuclides[mat.nuclide_[i]];
    mat.density_ += mat.atom_density_(i);
    mat.density_gpcc_ += mass_density(mat, i);
    mat.charge_density_ += mat.atom_density_(i) * nuc->Z_;
  }
}

} // namespace

void read_boron_search(pugi::xml_node root)
{
  auto& bs = simulation::boron_search;
  bs = BoronSearch {};
  if (!check_for_node(root, "boron_search"))
    return;
  bs.active = true;
  auto node = root.child("boron_search");
  if (check_for_node(node, "initial"))
    bs.initial = std::stod(get_node_value(node, "initial"));
  if (check_for_node(node, "k_to_ppm"))
    bs.k_to_ppm = std::stod(get_node_value(node, "k_to_ppm"));
  if (check_for_node(node, "k_target"))
    bs.k_target = std::stod(get_node_value(node, "k_target"));
  if (check_for_node(node, "b10_fraction"))
    bs.b10_fraction = std::stod(get_node_value(node, "b10_fraction"));
  if (check_for_node(node, "materials"))
    bs.material_ids = get_node_array<int32_t>(node, "materials");
  if (bs.initial < 0.0)
    fatal_error("The initial boron concentration must not be negative.");
  if (bs.k_to_ppm <= 0.0)
    fatal_error("The boron search gain k_to_ppm must be positive.");
  if (bs.k_target <= 0.0)
    fatal_error("The target k-effective of the boron search must be positive.");
  if (bs.b10_fraction <= 0.0 || bs.b10_fraction > 1.0)
    fatal_error("The B10 mass fraction must be in (0, 1].");
}

namespace {

//! Resolve the materials of the search; returns an error message or ""
std::string select_materials()
{
  auto& bs = simulation::boron_search;
  bs.materials.clear();
  if (bs.material_ids.empty()) {
    // All materials with H1, O16 and B10
    for (int i = 0; i < model::materials.size(); ++i) {
      const auto& mat = *model::materials[i];
      if (find_nuclide(mat, "H1") >= 0 && find_nuclide(mat, "O16") >= 0 &&
          find_nuclide(mat, "B10") >= 0)
        bs.materials.push_back(i);
    }
    if (bs.materials.empty())
      return "Boron search: no material contains H1, O16 and B10.";
  } else {
    for (auto id : bs.material_ids) {
      auto it = model::material_map.find(id);
      if (it == model::material_map.end())
        return fmt::format("Boron search: material {} does not exist.", id);
      bs.materials.push_back(it->second);
    }
  }
  for (int i : bs.materials) {
    const auto& mat = *model::materials[i];
    if (find_nuclide(mat, "B10") < 0 || find_nuclide(mat, "B11") < 0)
      return fmt::format("Boron search: material {} must contain B10 and "
                         "B11 (at any concentration).",
        mat.id());
  }
  return "";
}

} // namespace

void boron_search_init()
{
  auto& bs = simulation::boron_search;
  if (!bs.active)
    return;
  if (settings::run_mode != RunMode::EIGENVALUE) {
    warning("The boron search is only used in eigenvalue calculations.");
    bs.active = false;
    return;
  }
  if (!settings::run_CE)
    fatal_error("The boron search needs continuous-energy data.");

  auto msg = select_materials();
  if (!msg.empty())
    fatal_error(msg);

  bs.history.clear();
  bs.ppm = bs.initial;
  boron_search_apply(bs.ppm);
  if (mpi::master && settings::verbosity >= 5) {
    fmt::print(" Boron search in {} material(s), initial concentration "
               "{:.1f} ppm, {:.4g} ppm/pcm\n",
      bs.materials.size(), bs.ppm, bs.k_to_ppm);
  }
}

void boron_search_apply(double ppm)
{
  auto& bs = simulation::boron_search;
  for (int index : bs.materials) {
    auto& mat = *model::materials[index];
    double rho_water = 0.0;
    for (int i = 0; i < mat.nuclide_.size(); ++i) {
      if (is_water_nuclide(data::nuclides[mat.nuclide_[i]]->name_))
        rho_water += mass_density(mat, i);
    }
    double rho_boron = rho_water * ppm * 1.0e-6;
    for (const auto& [name, fraction] :
      {std::pair<std::string, double> {"B10", bs.b10_fraction},
        std::pair<std::string, double> {"B11", 1.0 - bs.b10_fraction}}) {
      int i = find_nuclide(mat, name);
      double awr = data::nuclides[mat.nuclide_[i]]->awr_;
      mat.atom_density_(i) =
        rho_boron * fraction * N_AVOGADRO / (awr * MASS_NEUTRON);
    }
    update_totals(mat);
  }
}

void boron_search_update()
{
  auto& bs = simulation::boron_search;
  if (!bs.active || simulation::k_generation.empty())
    return;
  double k = simulation::k_generation.back();
  bs.history.push_back(bs.ppm);
  bs.ppm = std::max(bs.ppm + (k - bs.k_target) * 1.0e5 * bs.k_to_ppm, 0.0);
  boron_search_apply(bs.ppm);
}

std::pair<double, double> boron_search_result()
{
  const auto& bs = simulation::boron_search;
  return search_average(bs.history, bs.ppm);
}

std::pair<double, double> search_average(
  const vector<double>& history, double current)
{
  int n_skip = settings::n_inactive * settings::gen_per_batch;
  int n = static_cast<int>(history.size()) - n_skip;
  if (n < 1)
    return {current, 0.0};
  double sum = 0.0, sum_sq = 0.0;
  for (int i = n_skip; i < history.size(); ++i) {
    sum += history[i];
    sum_sq += history[i] * history[i];
  }
  double mean = sum / n;
  double var = std::max(sum_sq / n - mean * mean, 0.0);
  double std_err = n > 1 ? std::sqrt(var / (n - 1)) : 0.0;

  // The feedback correlates successive iterates (by 1 - gain * worth per
  // generation); widen the error with the lag-1 autocorrelation of an AR(1)
  // process
  if (n > 2 && var > 0.0) {
    double cov = 0.0;
    for (int i = n_skip + 1; i < history.size(); ++i)
      cov += (history[i] - mean) * (history[i - 1] - mean);
    double rho = std::clamp(cov / (n - 1) / var, 0.0, 0.99);
    std_err *= std::sqrt((1.0 + rho) / (1.0 - rho));
  }
  return {mean, std_err};
}

//==============================================================================
// C API
//==============================================================================

extern "C" int openmc_boron_search_set(bool active, double initial,
  double k_to_ppm, double k_target, double b10_fraction,
  const int32_t* material_ids, int32_t n)
{
  if (initial < 0.0 || k_to_ppm <= 0.0 || k_target <= 0.0 ||
      b10_fraction <= 0.0 || b10_fraction > 1.0 || n < 0) {
    set_errmsg("Invalid boron search settings: initial >= 0, k_to_ppm > 0, "
               "k_target > 0 and 0 < b10_fraction <= 1 are required.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  auto& bs = simulation::boron_search;
  bs.active = active;
  bs.initial = initial;
  bs.k_to_ppm = k_to_ppm;
  bs.k_target = k_target;
  bs.b10_fraction = b10_fraction;
  bs.material_ids.assign(material_ids, material_ids + n);
  bs.materials.clear();
  return 0;
}

extern "C" int openmc_boron_search_get(bool* active, double* initial,
  double* k_to_ppm, double* k_target, double* b10_fraction,
  const int32_t** material_ids, int32_t* n)
{
  const auto& bs = simulation::boron_search;
  *active = bs.active;
  *initial = bs.initial;
  *k_to_ppm = bs.k_to_ppm;
  *k_target = bs.k_target;
  *b10_fraction = bs.b10_fraction;
  *material_ids = bs.material_ids.data();
  *n = static_cast<int32_t>(bs.material_ids.size());
  return 0;
}

extern "C" int openmc_boron_search_result(
  double* ppm, double* ppm_err, double* current)
{
  const auto& bs = simulation::boron_search;
  if (!bs.active) {
    set_errmsg("The boron search is not active.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  auto [mean, err] = boron_search_result();
  *ppm = mean;
  *ppm_err = err;
  *current = bs.ppm;
  return 0;
}

extern "C" int openmc_boron_search_history(const double** history, size_t* n)
{
  const auto& bs = simulation::boron_search;
  *history = bs.history.data();
  *n = bs.history.size();
  return 0;
}

extern "C" int openmc_set_boron_concentration(double ppm)
{
  if (ppm < 0.0) {
    set_errmsg("The boron concentration must not be negative.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  if (!settings::run_CE) {
    set_errmsg("Boron concentrations need continuous-energy data.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  auto msg = select_materials();
  if (!msg.empty()) {
    set_errmsg(msg);
    return OPENMC_E_INVALID_ARGUMENT;
  }
  simulation::boron_search.ppm = ppm;
  boron_search_apply(ppm);
  return 0;
}

void write_boron_search(hid_t file_id)
{
  const auto& bs = simulation::boron_search;
  if (!bs.active)
    return;
  hid_t group = create_group(file_id, "boron_search");
  write_dataset(group, "ppm", bs.history);
  write_dataset(group, "current_ppm", bs.ppm);
  auto [mean, std_err] = boron_search_result();
  write_dataset(group, "critical_ppm", vector<double> {mean, std_err});
  write_attribute(group, "k_to_ppm", bs.k_to_ppm);
  write_attribute(group, "k_target", bs.k_target);
  write_attribute(group, "b10_fraction", bs.b10_fraction);
  vector<int32_t> ids;
  for (int i : bs.materials)
    ids.push_back(model::materials[i]->id());
  write_attribute(group, "materials", ids);
  close_group(group);
}

} // namespace openmc
