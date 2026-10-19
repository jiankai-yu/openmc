#include "openmc/rod_search.h"

#include <algorithm>
#include <cmath>
#include <string>

#include <fmt/core.h>

#include "openmc/boron_search.h"
#include "openmc/capi.h"
#include "openmc/cell.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/message_passing.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"
#include "openmc/xml_interface.h"

namespace openmc {

namespace simulation {
RodSearch rod_search;
} // namespace simulation

namespace {

//! Check the settings; returns an error message or ""
std::string check_settings(const RodSearch& rs)
{
  if (rs.cell_ids.empty())
    return "Rod search: no cells are given.";
  if (rs.axis < 0 || rs.axis > 2)
    return "Rod search: the axis must be x, y or z.";
  if (!(rs.lower <= rs.upper))
    return "Rod search: the lower limit is above the upper limit.";
  if (rs.initial < rs.lower || rs.initial > rs.upper)
    return "Rod search: the initial displacement is outside the limits.";
  if (rs.k_target <= 0.0)
    return "Rod search: the target k-effective must be positive.";
  if (rs.gain <= 0.0)
    return "Rod search: the gain must be positive.";
  if (rs.direction != 1.0 && rs.direction != -1.0)
    return "Rod search: the direction must be 1 or -1.";
  if (rs.max_step <= 0.0)
    return "Rod search: the largest step must be positive.";
  return "";
}

//! Resolve the cells of the control group; returns an error message or "".
//! The translations of the cells are taken as the zero displacement when the
//! cells are first selected.
std::string select_cells()
{
  auto& rs = simulation::rod_search;
  vector<int> cells;
  for (auto id : rs.cell_ids) {
    auto it = model::cell_map.find(id);
    if (it == model::cell_map.end())
      return fmt::format("Rod search: cell {} does not exist.", id);
    if (model::cells[it->second]->fill_ == C_NONE)
      return fmt::format("Rod search: cell {} is not filled with a universe "
                         "or lattice, so it cannot be moved.",
        id);
    cells.push_back(it->second);
  }
  if (cells != rs.cells || rs.base.size() != cells.size()) {
    rs.cells = cells;
    rs.base.clear();
    for (int i : cells)
      rs.base.push_back(model::cells[i]->translation_);
  }
  return "";
}

} // namespace

void read_rod_search(pugi::xml_node root)
{
  auto& rs = simulation::rod_search;
  rs = RodSearch {};
  if (!check_for_node(root, "rod_search"))
    return;
  rs.active = true;
  auto node = root.child("rod_search");
  if (check_for_node(node, "cells"))
    rs.cell_ids = get_node_array<int32_t>(node, "cells");
  if (check_for_node(node, "axis")) {
    auto axis = get_node_value(node, "axis", true, true);
    rs.axis = axis == "x" ? 0 : axis == "y" ? 1 : axis == "z" ? 2 : -1;
  }
  if (check_for_node(node, "initial"))
    rs.initial = std::stod(get_node_value(node, "initial"));
  if (check_for_node(node, "limits")) {
    auto limits = get_node_array<double>(node, "limits");
    if (limits.size() != 2)
      fatal_error("Rod search: the limits must be two values.");
    rs.lower = limits[0];
    rs.upper = limits[1];
  }
  if (check_for_node(node, "k_target"))
    rs.k_target = std::stod(get_node_value(node, "k_target"));
  if (check_for_node(node, "gain"))
    rs.gain = std::stod(get_node_value(node, "gain"));
  if (check_for_node(node, "direction"))
    rs.direction = std::stod(get_node_value(node, "direction"));
  if (check_for_node(node, "max_step"))
    rs.max_step = std::stod(get_node_value(node, "max_step"));
  auto msg = check_settings(rs);
  if (!msg.empty())
    fatal_error(msg);
}

void rod_search_init()
{
  auto& rs = simulation::rod_search;
  if (!rs.active)
    return;
  if (settings::run_mode != RunMode::EIGENVALUE) {
    warning("The rod search is only used in eigenvalue calculations.");
    rs.active = false;
    return;
  }
  if (simulation::boron_search.active)
    fatal_error("The boron and rod searches cannot run together: k-effective "
                "fixes only one of them. Turn one off.");

  auto msg = select_cells();
  if (!msg.empty())
    fatal_error(msg);

  rs.history.clear();
  rs.position = rs.initial;
  rod_search_apply(rs.position);
  if (mpi::master && settings::verbosity >= 5) {
    fmt::print(" Rod search with {} cell(s) along {}, initial displacement "
               "{:.3f} cm, {:.4g} cm/pcm\n",
      rs.cells.size(), "xyz"[rs.axis], rs.position, rs.gain);
  }
}

void rod_search_apply(double position)
{
  auto& rs = simulation::rod_search;
  for (int k = 0; k < rs.cells.size(); ++k) {
    Position t = rs.base[k];
    t[rs.axis] += position;
    model::cells[rs.cells[k]]->translation_ = t;
  }
}

void rod_search_update()
{
  auto& rs = simulation::rod_search;
  if (!rs.active || simulation::k_generation.empty())
    return;
  double k = simulation::k_generation.back();
  rs.history.push_back(rs.position);
  double step = -rs.direction * (k - rs.k_target) * 1.0e5 * rs.gain;
  step = std::clamp(step, -rs.max_step, rs.max_step);
  rs.position = std::clamp(rs.position + step, rs.lower, rs.upper);
  rod_search_apply(rs.position);
}

std::pair<double, double> rod_search_result()
{
  const auto& rs = simulation::rod_search;
  return search_average(rs.history, rs.position);
}

//==============================================================================
// C API
//==============================================================================

extern "C" int openmc_rod_search_set(bool active, const int32_t* cell_ids,
  int32_t n, int axis, double initial, double lower, double upper,
  double k_target, double gain, double direction, double max_step)
{
  RodSearch rs;
  rs.cell_ids.assign(cell_ids, cell_ids + std::max(n, 0));
  rs.axis = axis;
  rs.initial = initial;
  rs.lower = lower;
  rs.upper = upper;
  rs.k_target = k_target;
  rs.gain = gain;
  rs.direction = direction;
  rs.max_step = max_step;
  auto msg = check_settings(rs);
  if (!msg.empty()) {
    set_errmsg(msg);
    return OPENMC_E_INVALID_ARGUMENT;
  }
  // Keep the zero-displacement translations of the cells already selected
  auto& cur = simulation::rod_search;
  cur.active = active;
  cur.cell_ids = rs.cell_ids;
  cur.axis = axis;
  cur.initial = initial;
  cur.lower = lower;
  cur.upper = upper;
  cur.k_target = k_target;
  cur.gain = gain;
  cur.direction = direction;
  cur.max_step = max_step;
  return 0;
}

extern "C" int openmc_rod_search_get(bool* active, const int32_t** cell_ids,
  int32_t* n, int* axis, double* initial, double* lower, double* upper,
  double* k_target, double* gain, double* direction, double* max_step)
{
  const auto& rs = simulation::rod_search;
  *active = rs.active;
  *cell_ids = rs.cell_ids.data();
  *n = static_cast<int32_t>(rs.cell_ids.size());
  *axis = rs.axis;
  *initial = rs.initial;
  *lower = rs.lower;
  *upper = rs.upper;
  *k_target = rs.k_target;
  *gain = rs.gain;
  *direction = rs.direction;
  *max_step = rs.max_step;
  return 0;
}

extern "C" int openmc_rod_search_result(
  double* position, double* position_err, double* current)
{
  const auto& rs = simulation::rod_search;
  if (!rs.active) {
    set_errmsg("The rod search is not active.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  auto [mean, err] = rod_search_result();
  *position = mean;
  *position_err = err;
  *current = rs.position;
  return 0;
}

extern "C" int openmc_rod_search_history(const double** history, size_t* n)
{
  const auto& rs = simulation::rod_search;
  *history = rs.history.data();
  *n = rs.history.size();
  return 0;
}

extern "C" int openmc_set_rod_position(double position)
{
  auto& rs = simulation::rod_search;
  if (rs.cell_ids.empty()) {
    set_errmsg("Rod search: no cells are given.");
    return OPENMC_E_INVALID_ARGUMENT;
  }
  auto msg = select_cells();
  if (!msg.empty()) {
    set_errmsg(msg);
    return OPENMC_E_INVALID_ARGUMENT;
  }
  rs.position = position;
  rod_search_apply(position);
  return 0;
}

void write_rod_search(hid_t file_id)
{
  const auto& rs = simulation::rod_search;
  if (!rs.active)
    return;
  hid_t group = create_group(file_id, "rod_search");
  write_dataset(group, "position", rs.history);
  write_dataset(group, "current_position", rs.position);
  auto [mean, std_err] = rod_search_result();
  write_dataset(group, "critical_position", vector<double> {mean, std_err});
  write_attribute(group, "cells", rs.cell_ids);
  write_attribute(group, "axis", rs.axis);
  write_attribute(group, "limits", vector<double> {rs.lower, rs.upper});
  write_attribute(group, "k_target", rs.k_target);
  write_attribute(group, "gain", rs.gain);
  write_attribute(group, "direction", rs.direction);
  close_group(group);
}

} // namespace openmc
