#include "openmc/secondary_laboratory.h"

#include <algorithm> // for lower_bound, upper_bound
#include <cmath>
#include <iterator> // for distance

#include "openmc/tensor.h"

#include "openmc/hdf5_interface.h"
#include "openmc/math_functions.h"
#include "openmc/random_lcg.h"

namespace openmc {

namespace {

// Split a (3, N) dataset with 'offsets' and 'interpolation' attributes into
// tables
vector<LaboratoryAngleEnergy::Table> read_tables(hid_t group, const char* name)
{
  hid_t dset = open_dataset(group, name);
  vector<int> offsets;
  vector<int> interp;
  read_attribute(dset, "offsets", offsets);
  read_attribute(dset, "interpolation", interp);
  tensor::Tensor<double> data;
  read_dataset(dset, data);
  close_dataset(dset);

  int n_total = data.shape(1);
  vector<LaboratoryAngleEnergy::Table> tables(offsets.size());
  for (int i = 0; i < offsets.size(); ++i) {
    int j = offsets[i];
    int n = (i + 1 < offsets.size() ? offsets[i + 1] : n_total) - j;
    auto& t = tables[i];
    t.interpolation = int2interp(interp[i]);
    for (int k = j; k < j + n; ++k) {
      t.x.push_back(data(0, k));
      t.p.push_back(data(1, k));
      t.c.push_back(data(2, k));
    }
  }
  return tables;
}

} // namespace

//==============================================================================
// LaboratoryAngleEnergy::Table implementation
//==============================================================================

double LaboratoryAngleEnergy::Table::sample(uint64_t* seed) const
{
  // Sample value of the CDF, scaled in case the table is not normalized
  double r = prn(seed) * c.back();

  // Find the bin with c[i] <= r < c[i+1]
  auto it = std::upper_bound(c.begin(), c.end() - 1, r);
  int i = std::max(0, static_cast<int>(std::distance(c.begin(), it)) - 1);
  i = std::min(i, static_cast<int>(x.size()) - 2);

  double x_i = x[i];
  double p_i = p[i];
  double c_i = c[i];
  if (interpolation == Interpolation::histogram) {
    if (p_i > 0.0)
      return std::min(x_i + (r - c_i) / p_i, x[i + 1]);
    return x_i;
  }

  // Linear-linear interpolation
  double x_i1 = x[i + 1];
  double m = (p[i + 1] - p_i) / (x_i1 - x_i);
  double value;
  if (m == 0.0) {
    value = p_i > 0.0 ? x_i + (r - c_i) / p_i : x_i;
  } else {
    value =
      x_i +
      (std::sqrt(std::max(0.0, p_i * p_i + 2.0 * m * (r - c_i))) - p_i) / m;
  }
  return std::clamp(value, x_i, x_i1);
}

double LaboratoryAngleEnergy::Table::evaluate(double v) const
{
  if (v < x.front() || v > x.back())
    return 0.0;
  auto it = std::upper_bound(x.begin(), x.end() - 1, v);
  int i = std::max(0, static_cast<int>(std::distance(x.begin(), it)) - 1);
  i = std::min(i, static_cast<int>(x.size()) - 2);
  double norm = c.back() > 0.0 ? c.back() : 1.0;
  if (interpolation == Interpolation::histogram)
    return p[i] / norm;
  double f = (v - x[i]) / (x[i + 1] - x[i]);
  return (p[i] + f * (p[i + 1] - p[i])) / norm;
}

//==============================================================================
// LaboratoryAngleEnergy implementation
//==============================================================================

LaboratoryAngleEnergy::LaboratoryAngleEnergy(hid_t group)
{
  // Incident energies. Interpolation between incident energies is done by
  // stochastic selection of the bounding table, so the interpolation regions
  // are not needed.
  read_dataset(group, "energy", energy_);
  int n_energy = energy_.size();

  // Angular distributions
  auto mu_tables = read_tables(group, "mu");

  // Cosine grids
  hid_t dset = open_dataset(group, "mu_grid");
  vector<int> offsets;
  vector<int> interp;
  read_attribute(dset, "offsets", offsets);
  read_attribute(dset, "interpolation", interp);
  vector<double> grid;
  read_dataset(dset, grid);
  close_dataset(dset);

  // Outgoing energy distributions, ordered by incident energy and cosine
  auto e_tables = read_tables(group, "energy_out");

  int k = 0;
  for (int i = 0; i < n_energy; ++i) {
    LabTable d;
    d.mu = std::move(mu_tables[i]);
    d.interp_mu = int2interp(interp[i]);
    int j = offsets[i];
    int n = (i + 1 < n_energy ? offsets[i + 1] : grid.size()) - j;
    d.mu_grid.assign(grid.begin() + j, grid.begin() + j + n);
    for (int m = 0; m < n; ++m)
      d.energy_out.push_back(std::move(e_tables[k++]));
    distribution_.push_back(std::move(d));
  }
}

int LaboratoryAngleEnergy::sample_index(double E_in, uint64_t* seed) const
{
  int i;
  double r;
  get_energy_index(energy_, E_in, i, r);
  return r > prn(seed) ? i + 1 : i;
}

double LaboratoryAngleEnergy::sample_energy(
  const LabTable& d, double mu, uint64_t* seed) const
{
  const auto& g = d.mu_grid;
  int n = g.size();

  // Bounding cosines of the outgoing energy tables
  int j;
  if (mu <= g.front()) {
    j = 0;
  } else if (mu >= g.back()) {
    j = n - 1;
  } else {
    auto it = std::upper_bound(g.begin(), g.end(), mu);
    j = std::distance(g.begin(), it) - 1;
    if (d.interp_mu != Interpolation::histogram) {
      // Stochastic interpolation between neighbouring cosines
      double f = (mu - g[j]) / (g[j + 1] - g[j]);
      if (prn(seed) < f)
        ++j;
    }
  }

  // Use the nearest table with a non-zero distribution
  if (d.energy_out[j].empty()) {
    for (int dj = 1; dj < n; ++dj) {
      if (j + dj < n && !d.energy_out[j + dj].empty()) {
        j += dj;
        break;
      }
      if (j - dj >= 0 && !d.energy_out[j - dj].empty()) {
        j -= dj;
        break;
      }
    }
    if (d.energy_out[j].empty())
      return 0.0;
  }
  return d.energy_out[j].sample(seed);
}

void LaboratoryAngleEnergy::sample(
  double E_in, double& E_out, double& mu, uint64_t* seed) const
{
  const auto& d = distribution_[sample_index(E_in, seed)];
  mu = d.mu.empty() ? 2.0 * prn(seed) - 1.0 : d.mu.sample(seed);
  mu = std::clamp(mu, -1.0, 1.0);
  E_out = sample_energy(d, mu, seed);
}

double LaboratoryAngleEnergy::sample_energy_and_pdf(
  double E_in, double mu, double& E_out, uint64_t* seed) const
{
  const auto& d = distribution_[sample_index(E_in, seed)];
  E_out = sample_energy(d, mu, seed);
  return d.mu.empty() ? 0.5 : d.mu.evaluate(mu);
}

} // namespace openmc
