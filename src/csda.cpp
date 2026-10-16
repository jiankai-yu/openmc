#include "openmc/csda.h"

#include <algorithm> // for max, min, upper_bound
#include <cmath>

#include "openmc/array.h"
#include "openmc/atomic_mass.h"
#include "openmc/constants.h"
#include "openmc/error.h"

namespace openmc {

namespace {

//==============================================================================
// Data tables
//==============================================================================

// Mean excitation energies of the elements in [eV], Z = 1-98, from ICRU
// Report 37 (as tabulated in NIST ESTAR/PSTAR/ASTAR)
constexpr array<double, 98> MEAN_EXCITATION_ENERGY {19.2, 41.8, 40.0, 63.7,
  76.0, 81.0, 82.0, 95.0, 115.0, 137.0, 149.0, 156.0, 166.0, 173.0, 173.0,
  180.0, 174.0, 188.0, 190.0, 191.0, 216.0, 233.0, 245.0, 257.0, 272.0, 286.0,
  297.0, 311.0, 322.0, 330.0, 334.0, 350.0, 347.0, 348.0, 343.0, 352.0, 363.0,
  366.0, 379.0, 393.0, 417.0, 424.0, 428.0, 441.0, 449.0, 470.0, 470.0, 469.0,
  488.0, 488.0, 487.0, 485.0, 491.0, 482.0, 488.0, 491.0, 501.0, 523.0, 535.0,
  546.0, 560.0, 574.0, 580.0, 591.0, 614.0, 628.0, 650.0, 658.0, 674.0, 684.0,
  694.0, 705.0, 718.0, 727.0, 736.0, 746.0, 757.0, 790.0, 790.0, 800.0, 810.0,
  823.0, 823.0, 830.0, 825.0, 794.0, 827.0, 826.0, 841.0, 847.0, 878.0, 890.0,
  902.0, 921.0, 934.0, 939.0, 952.0, 966.0};

// Coefficients A1-A5 of the ICRU Report 49 parametrization of the electronic
// stopping cross section of the elements (Z = 1-92) for protons. The
// stopping cross section in [1e-15 eV cm^2/atom] is
//   S = S_low * S_high / (S_low + S_high)
//   S_low = A2 * T^0.45,  S_high = (A3/T) ln(1 + A4/T + A5*T)
// with T the proton kinetic energy in [keV] divided by the proton mass in [u].
// (A1 is the coefficient of an alternative low-energy form and is unused.)
constexpr array<array<double, 5>, 92> ICRU49_PROTON {{
  {1.254, 1.44, 242.6, 12000.0, 0.1159},
  {1.229, 1.397, 484.5, 5873.0, 0.05225},
  {1.411, 1.6, 725.6, 3013.0, 0.04578},
  {2.248, 2.59, 966.0, 153.8, 0.03475},
  {2.474, 2.815, 1206.0, 1060.0, 0.02855},
  {2.631, 2.601, 1701.0, 1279.0, 0.01638},
  {2.954, 3.35, 1683.0, 1900.0, 0.02513},
  {2.652, 3.0, 1920.0, 2000.0, 0.0223},
  {2.085, 2.352, 2157.0, 2634.0, 0.01816},
  {1.951, 2.199, 2393.0, 2699.0, 0.01568},
  {2.542, 2.869, 2628.0, 1854.0, 0.01472},
  {3.791, 4.293, 2862.0, 1009.0, 0.01397},
  {4.154, 4.739, 2766.0, 164.5, 0.02023},
  {4.914, 5.598, 3193.0, 232.7, 0.01419},
  {3.232, 3.647, 3561.0, 1560.0, 0.01267},
  {3.447, 3.891, 3792.0, 1219.0, 0.01211},
  {5.301, 6.008, 3969.0, 645.1, 0.01183},
  {5.731, 6.5, 4253.0, 530.0, 0.01123},
  {5.152, 5.833, 4482.0, 545.7, 0.01129},
  {5.521, 6.252, 4710.0, 553.3, 0.01112},
  {5.201, 5.884, 4938.0, 560.9, 0.009995},
  {4.858, 5.489, 5260.0, 651.1, 0.00893},
  {4.479, 5.055, 5391.0, 952.3, 0.009117},
  {3.983, 4.489, 5616.0, 1336.0, 0.008413},
  {3.469, 3.907, 5725.0, 1461.0, 0.008829},
  {3.519, 3.963, 6065.0, 1243.0, 0.007782},
  {3.14, 3.535, 6288.0, 1372.0, 0.007361},
  {3.553, 4.004, 6205.0, 555.1, 0.008763},
  {3.696, 4.194, 4649.0, 81.13, 0.02242},
  {4.21, 4.75, 6953.0, 295.2, 0.006809},
  {5.041, 5.697, 7173.0, 202.6, 0.006725},
  {5.554, 6.3, 6496.0, 110.0, 0.009689},
  {5.323, 6.012, 7611.0, 292.5, 0.006447},
  {5.874, 6.656, 7395.0, 117.5, 0.007684},
  {6.658, 7.536, 7694.0, 222.3, 0.006509},
  {6.413, 7.24, 11850.0, 153.7, 0.00288},
  {5.694, 6.429, 8478.0, 292.9, 0.006087},
  {6.339, 7.159, 8693.0, 330.3, 0.006003},
  {6.407, 7.234, 8907.0, 367.8, 0.005889},
  {6.734, 7.603, 9120.0, 405.2, 0.005765},
  {6.901, 7.791, 9333.0, 442.7, 0.005587},
  {6.424, 7.248, 9545.0, 480.2, 0.005376},
  {6.799, 7.671, 9756.0, 517.6, 0.005315},
  {6.109, 6.887, 9966.0, 555.1, 0.005151},
  {5.924, 6.677, 10180.0, 592.5, 0.004919},
  {5.238, 5.9, 10380.0, 630.0, 0.004758},
  {5.345, 6.038, 6790.0, 397.8, 0.01676},
  {5.814, 6.554, 10800.0, 355.5, 0.004626},
  {6.229, 7.024, 11010.0, 370.9, 0.00454},
  {6.409, 7.227, 11210.0, 386.4, 0.004474},
  {7.5, 8.48, 8608.0, 348.0, 0.009074},
  {6.979, 7.871, 11620.0, 392.4, 0.004402},
  {7.725, 8.716, 11830.0, 394.8, 0.004376},
  {8.337, 9.425, 10510.0, 269.6, 0.006206},
  {7.287, 8.218, 12230.0, 399.7, 0.004447},
  {7.899, 8.911, 12430.0, 402.1, 0.004511},
  {8.041, 9.071, 12630.0, 404.5, 0.00454},
  {7.488, 8.444, 12830.0, 406.9, 0.00442},
  {7.291, 8.219, 13030.0, 409.3, 0.004298},
  {7.098, 8.0, 13230.0, 411.8, 0.004182},
  {6.909, 7.786, 13430.0, 414.2, 0.004058},
  {6.728, 7.58, 13620.0, 416.6, 0.003976},
  {6.551, 7.38, 13820.0, 419.0, 0.003877},
  {6.739, 7.592, 14020.0, 421.4, 0.003863},
  {6.212, 6.996, 14210.0, 423.9, 0.003725},
  {5.517, 6.21, 14400.0, 426.3, 0.003632},
  {5.22, 5.874, 14600.0, 428.7, 0.003498},
  {5.071, 5.706, 14790.0, 433.0, 0.003405},
  {4.926, 5.542, 14980.0, 433.5, 0.003342},
  {4.788, 5.386, 15170.0, 435.9, 0.003292},
  {4.893, 5.505, 15360.0, 438.4, 0.003243},
  {5.028, 5.657, 15550.0, 440.8, 0.003195},
  {4.738, 5.329, 15740.0, 443.2, 0.003186},
  {4.587, 5.16, 15410.0, 415.3, 0.003406},
  {5.201, 5.851, 16120.0, 441.6, 0.003122},
  {5.071, 5.704, 16300.0, 440.9, 0.003082},
  {4.946, 5.563, 16490.0, 440.1, 0.002965},
  {4.477, 5.034, 16670.0, 439.3, 0.002871},
  {4.844, 5.458, 7852.0, 975.8, 0.02077},
  {4.307, 4.843, 17040.0, 487.8, 0.002882},
  {4.723, 5.311, 17220.0, 537.0, 0.002913},
  {5.319, 5.982, 17400.0, 586.3, 0.002871},
  {5.956, 6.7, 17800.0, 677.0, 0.00266},
  {6.158, 6.928, 17770.0, 586.3, 0.002812},
  {6.203, 6.979, 17950.0, 586.3, 0.002776},
  {6.181, 6.954, 18120.0, 586.3, 0.002748},
  {6.949, 7.82, 18300.0, 586.3, 0.002737},
  {7.506, 8.448, 18480.0, 586.3, 0.002727},
  {7.648, 8.609, 18660.0, 586.3, 0.002697},
  {7.711, 8.679, 18830.0, 586.3, 0.002641},
  {7.407, 8.336, 19010.0, 586.3, 0.002603},
  {7.29, 8.204, 19180.0, 586.3, 0.002673},
}};

// Coefficients A1-A5 of the ICRU Report 49 parametrization of the electronic
// stopping cross section of the elements (Z = 1-92) for alpha particles. The
// stopping cross section in [1e-15 eV cm^2/atom] is
//   S = S_low * S_high / (S_low + S_high)
//   S_low = A1 * (1000 T)^A2,  S_high = (A3/T) ln(1 + A4/T + A5*T)
// with T the alpha kinetic energy in [MeV].
constexpr array<array<double, 5>, 92> ICRU49_ALPHA {{
  {0.35485, 0.6456, 6.01525, 20.8933, 4.3515},
  {0.58, 0.59, 6.3, 130.0, 44.07},
  {1.42, 0.49, 12.25, 32.0, 9.161},
  {2.206, 0.51, 15.32, 0.25, 8.995},
  {3.691, 0.4128, 18.48, 50.72, 9.0},
  {3.83523, 0.42993, 12.6125, 227.41, 188.97},
  {1.9259, 0.555, 27.1513, 26.0665, 6.2768},
  {2.81015, 0.4759, 50.0253, 10.556, 1.0382},
  {1.533, 0.531, 40.44, 18.41, 2.718},
  {2.303, 0.4861, 37.01, 37.96, 5.092},
  {9.894, 0.3081, 23.65, 0.384, 92.93},
  {4.3, 0.47, 34.3, 3.3, 12.74},
  {2.5, 0.625, 45.7, 0.1, 4.359},
  {2.1, 0.65, 49.34, 1.788, 4.133},
  {1.729, 0.6562, 53.41, 2.405, 3.845},
  {1.402, 0.6791, 58.98, 3.528, 3.211},
  {1.117, 0.7044, 69.69, 3.705, 2.156},
  {2.291, 0.6284, 73.88, 4.478, 2.066},
  {8.554, 0.3817, 83.61, 11.84, 1.875},
  {6.297, 0.4622, 65.39, 10.14, 5.036},
  {5.307, 0.4918, 61.74, 12.4, 6.665},
  {4.71, 0.5087, 65.28, 8.806, 5.948},
  {6.151, 0.4524, 83.0, 18.31, 2.71},
  {6.57, 0.4322, 84.76, 15.53, 2.779},
  {5.738, 0.4492, 84.6, 14.18, 3.101},
  {5.013, 0.4707, 85.8, 16.55, 3.211},
  {4.32, 0.4947, 76.14, 10.85, 5.441},
  {4.652, 0.4571, 80.73, 22.0, 4.952},
  {3.114, 0.5236, 76.67, 7.62, 6.385},
  {3.114, 0.5236, 76.67, 7.62, 7.502},
  {3.114, 0.5236, 76.67, 7.62, 8.514},
  {5.746, 0.4662, 79.24, 1.185, 7.993},
  {2.792, 0.6346, 106.1, 0.2986, 2.331},
  {4.667, 0.5095, 124.3, 2.102, 1.667},
  {2.44, 0.6346, 105.0, 0.83, 2.851},
  {1.413, 0.7377, 147.9, 1.466, 1.016},
  {11.72, 0.3826, 102.8, 9.231, 4.371},
  {7.126, 0.4804, 119.3, 5.784, 2.454},
  {11.61, 0.3955, 146.7, 7.031, 1.423},
  {10.99, 0.41, 163.9, 7.1, 1.052},
  {9.241, 0.4275, 163.1, 7.954, 1.102},
  {9.276, 0.418, 157.1, 8.038, 1.29},
  {3.999, 0.6152, 97.6, 1.297, 5.792},
  {4.306, 0.5658, 97.99, 5.514, 5.754},
  {3.615, 0.6197, 86.26, 0.333, 8.689},
  {5.8, 0.49, 147.2, 6.903, 1.289},
  {5.6, 0.49, 130.0, 10.0, 2.844},
  {3.55, 0.6068, 124.7, 1.112, 3.119},
  {3.6, 0.62, 105.8, 0.1692, 6.026},
  {5.4, 0.53, 103.1, 3.931, 7.767},
  {3.97, 0.6459, 131.8, 0.2233, 2.723},
  {3.65, 0.64, 126.8, 0.6834, 3.411},
  {3.118, 0.6519, 164.9, 1.208, 1.51},
  {3.949, 0.6209, 200.5, 1.878, 0.9126},
  {14.4, 0.3923, 152.5, 8.354, 2.597},
  {10.99, 0.4599, 138.4, 4.811, 3.726},
  {16.6, 0.3773, 224.1, 6.28, 0.9121},
  {10.54, 0.4533, 159.3, 4.832, 2.529},
  {10.33, 0.4502, 162.0, 5.132, 2.444},
  {10.15, 0.4471, 165.6, 5.378, 2.328},
  {9.976, 0.4439, 168.0, 5.721, 2.258},
  {9.804, 0.4408, 176.2, 5.675, 1.997},
  {14.22, 0.363, 228.4, 7.024, 1.016},
  {9.952, 0.4318, 233.5, 5.065, 0.9244},
  {9.272, 0.4345, 210.0, 4.911, 1.258},
  {10.13, 0.4146, 225.7, 5.525, 1.055},
  {8.949, 0.4304, 213.3, 5.071, 1.221},
  {11.94, 0.3783, 247.2, 6.655, 0.849},
  {8.472, 0.4405, 195.5, 4.051, 1.604},
  {8.301, 0.4399, 203.7, 3.667, 1.459},
  {6.567, 0.4858, 193.0, 2.65, 1.66},
  {5.951, 0.5016, 196.1, 2.662, 1.589},
  {7.495, 0.4523, 251.4, 3.433, 0.8619},
  {6.335, 0.4825, 255.1, 2.834, 0.8228},
  {4.314, 0.5558, 214.8, 2.354, 1.263},
  {4.02, 0.5681, 219.9, 2.402, 1.191},
  {3.836, 0.5765, 210.2, 2.742, 1.305},
  {4.68, 0.5247, 244.7, 2.749, 0.8962},
  {2.892, 0.6204, 208.6, 2.415, 1.416},
  {2.892, 0.6204, 208.6, 2.415, 1.416},
  {4.728, 0.5522, 217.0, 3.091, 1.386},
  {6.18, 0.52, 170.0, 4.0, 3.224},
  {9.0, 0.47, 198.0, 3.8, 2.032},
  {2.324, 0.6997, 216.0, 1.599, 1.399},
  {1.961, 0.7286, 223.0, 1.621, 1.296},
  {1.75, 0.7427, 350.1, 0.9789, 0.5507},
  {10.31, 0.4613, 261.2, 4.738, 0.9899},
  {7.962, 0.519, 235.7, 4.347, 1.313},
  {6.227, 0.5645, 231.9, 3.961, 1.379},
  {5.246, 0.5947, 228.6, 4.027, 1.432},
  {5.408, 0.5811, 235.7, 3.961, 1.358},
  {5.218, 0.5828, 245.0, 3.838, 1.25},
}};

//==============================================================================
// Constants
//==============================================================================

// Coefficient K = 4 pi N_A r_e^2 m_e c^2 of the Bethe formula in [eV cm^2/mol]
constexpr double BETHE_K {0.307075e6};

// Kinetic energy per atomic mass unit in [eV/u] above which the Bethe formula
// is used
constexpr double BETHE_ENERGY_PER_U {2.0e6};

// Minimum value of beta*gamma for which the Barkas-Berger shell correction
// formula is valid
constexpr double SHELL_ETA_MIN {0.13};

// Units of the ICRU 49 stopping cross sections in [eV cm^2]
constexpr double ICRU49_UNITS {1.0e-15};

// Number of atoms per mole (N_AVOGADRO is given in units of 1e24/mol)
constexpr double ATOMS_PER_MOL {N_AVOGADRO * 1.0e24};

//! Barkas-Berger shell correction C (to be divided by Z) for mean excitation
//! energy I [eV] and eta = beta*gamma >= SHELL_ETA_MIN
double shell_correction_barkas_berger(double I, double eta)
{
  double e2 = 1.0 / (eta * eta);
  double e4 = e2 * e2;
  double e6 = e4 * e2;
  return (0.422377 * e2 + 0.0304043 * e4 - 0.00038106 * e6) * 1.0e-6 * I * I +
         (3.858019 * e2 - 0.1667989 * e4 + 0.00157955 * e6) * 1.0e-9 * I * I *
           I;
}

//! Shell correction C, extended below the range of validity of the
//! Barkas-Berger formula by scaling with eta^2
double shell_correction(double I, double eta)
{
  if (eta >= SHELL_ETA_MIN) {
    return shell_correction_barkas_berger(I, eta);
  }
  double r = eta / SHELL_ETA_MIN;
  return shell_correction_barkas_berger(I, SHELL_ETA_MIN) * r * r;
}

//! Bloch correction to the stopping number for y = z*alpha/beta
double bloch_correction(double y)
{
  double y2 = y * y;
  double sum = 0.0;
  for (int n = 1; n <= 1000; ++n) {
    double term = 1.0 / (n * (n * n + y2));
    sum += term;
    if (term < 1.0e-10 * sum)
      break;
  }
  return -y2 * sum;
}

//! Interpolate a tabulated function on a uniform logarithmic grid, returning
//! the fractional index (extrapolates linearly outside the grid)
void grid_position(
  double x, double x_min, double inv_dx, int n, int& i, double& f)
{
  double pos = (x - x_min) * inv_dx;
  i = std::min(std::max(static_cast<int>(std::floor(pos)), 0), n - 2);
  f = pos - i;
}

} // namespace

//==============================================================================
// StoppingMedium implementation
//==============================================================================

void StoppingMedium::finalize(double I)
{
  electrons_per_g = 0.0;
  double atoms = 0.0;
  double sum_log_I = 0.0;
  for (int i = 0; i < Z.size(); ++i) {
    electrons_per_g += atoms_per_g[i] * Z[i];
    atoms += atoms_per_g[i];
    sum_log_I += atoms_per_g[i] * Z[i] * std::log(mean_excitation_energy(Z[i]));
  }
  mean_Z = electrons_per_g / atoms;
  log_I = (I > 0.0) ? std::log(I) : sum_log_I / electrons_per_g;

  // Sternheimer-Peierls parameters from the plasma energy (R.M. Sternheimer
  // and R.F. Peierls, Phys. Rev. B 3, 3681 (1971))
  double plasma_energy =
    28.816 * std::sqrt(density * electrons_per_g / ATOMS_PER_MOL);
  C_bar = 1.0 + 2.0 * (log_I - std::log(plasma_energy));
  if (!gas) {
    if (std::exp(log_I) < 100.0) {
      X1 = 2.0;
      X0 = (C_bar < 3.681) ? 0.2 : 0.326 * C_bar - 1.0;
    } else {
      X1 = 3.0;
      X0 = (C_bar < 5.215) ? 0.2 : 0.326 * C_bar - 1.5;
    }
  } else {
    X1 = 4.0;
    if (C_bar < 10.0) {
      X0 = 1.6;
    } else if (C_bar < 10.5) {
      X0 = 1.7;
    } else if (C_bar < 11.0) {
      X0 = 1.8;
    } else if (C_bar < 11.5) {
      X0 = 1.9;
    } else if (C_bar < 12.25) {
      X0 = 2.0;
    } else if (C_bar < 13.804) {
      X0 = 2.0;
      X1 = 5.0;
    } else {
      X0 = 0.326 * C_bar - 2.5;
      X1 = 5.0;
    }
  }
}

//==============================================================================
// CsdaTable implementation
//==============================================================================

CsdaTable::CsdaTable(ParticleType type, const StoppingMedium& medium,
  double E_min, double E_max, int points_per_decade)
  : E_min_ {E_min}, E_max_ {E_max}
{
  int n =
    static_cast<int>(std::ceil(std::log10(E_max / E_min) * points_per_decade)) +
    1;
  n = std::max(n, 2);
  log_E_min_ = std::log(E_min);
  double dlog_E = std::log(E_max / E_min) / (n - 1);
  inv_dlog_E_ = 1.0 / dlog_E;

  log_E_.resize(n);
  log_S_.resize(n);
  log_R_.resize(n);

  // Integrate the range R(E) = int dE/S = int (E/S) d(ln E) with the
  // trapezoidal rule. Below E_min, the stopping power is assumed to vary as
  // sqrt(E) (free electron gas), which gives R(E_min) = 2 E_min / S(E_min).
  double R = 0.0;
  double f_prev = 0.0;
  for (int i = 0; i < n; ++i) {
    double log_E = log_E_min_ + i * dlog_E;
    double E = std::exp(log_E);
    double S = electronic_stopping_power(type, E, medium);
    if (S <= 0.0) {
      fatal_error("Non-positive stopping power for " + type.str() + " at " +
                  std::to_string(E) + " eV.");
    }
    double f = E / S;
    if (i == 0) {
      R = 2.0 * f;
    } else {
      R += 0.5 * (f + f_prev) * dlog_E;
    }
    f_prev = f;

    log_E_[i] = log_E;
    log_S_[i] = std::log(S);
    log_R_[i] = std::log(R);
  }
}

double CsdaTable::stopping_power(double E) const
{
  if (E < E_min_) {
    return std::exp(log_S_[0]) * std::sqrt(E / E_min_);
  }
  int i;
  double f;
  grid_position(std::log(E), log_E_min_, inv_dlog_E_, log_E_.size(), i, f);
  return std::exp(log_S_[i] + f * (log_S_[i + 1] - log_S_[i]));
}

double CsdaTable::range(double E) const
{
  if (E <= 0.0)
    return 0.0;
  if (E < E_min_) {
    return std::exp(log_R_[0]) * std::sqrt(E / E_min_);
  }
  int i;
  double f;
  grid_position(std::log(E), log_E_min_, inv_dlog_E_, log_E_.size(), i, f);
  return std::exp(log_R_[i] + f * (log_R_[i + 1] - log_R_[i]));
}

double CsdaTable::energy_after(double E, double t) const
{
  double R = this->range(E) - t;
  if (R <= 0.0)
    return 0.0;

  double R_min = std::exp(log_R_[0]);
  if (R < R_min) {
    double r = R / R_min;
    return E_min_ * r * r;
  }

  // Invert R(E), which is linear in log-log between grid points
  double log_R = std::log(R);
  int n = log_R_.size();
  auto it = std::upper_bound(log_R_.begin(), log_R_.end(), log_R);
  int i =
    std::min(std::max(static_cast<int>(it - log_R_.begin()) - 1, 0), n - 2);
  double f = (log_R - log_R_[i]) / (log_R_[i + 1] - log_R_[i]);
  return std::exp(log_E_[i] + f * (log_E_[i + 1] - log_E_[i]));
}

//==============================================================================
// Non-member functions
//==============================================================================

double mean_excitation_energy(int Z)
{
  int i = std::min(std::max(Z, 1), 98) - 1;
  return MEAN_EXCITATION_ENERGY[i];
}

double proton_stopping_icru49(int Z, double E)
{
  int i = std::min(std::max(Z, 1), 92) - 1;
  const auto& a = ICRU49_PROTON[i];

  // Kinetic energy in [keV] per proton mass in [u]
  double T = E * 1.0e-3 / MASS_PROTON;

  // Below 10 keV (40 keV for carbon), the stopping power is assumed to be
  // proportional to velocity (free electron gas)
  double factor = 1.0;
  double T_low = (Z == 6) ? 40.0 : 10.0;
  if (T < T_low) {
    factor = std::sqrt(T / T_low);
    T = T_low;
  }

  double S_low = a[1] * std::pow(T, 0.45);
  double S_high = a[2] / T * std::log(1.0 + a[3] / T + a[4] * T);
  double S = S_low * S_high / (S_low + S_high) * factor;
  return std::max(S, 0.0) * ICRU49_UNITS;
}

double alpha_stopping_icru49(int Z, double E)
{
  int i = std::min(std::max(Z, 1), 92) - 1;
  const auto& a = ICRU49_ALPHA[i];

  // Kinetic energy in [MeV]
  double T = E * 1.0e-6;

  double S;
  if (T < 0.001) {
    // Below 1 keV, the stopping power is assumed to be proportional to
    // velocity (free electron gas)
    double S_low = a[0];
    double S_high =
      a[2] * 1000.0 * std::log(1.0 + a[3] * 1000.0 + a[4] * 0.001);
    S = S_low * S_high / (S_low + S_high) * std::sqrt(T * 1000.0);
  } else {
    double S_low = a[0] * std::pow(T * 1000.0, a[1]);
    double S_high = a[2] / T * std::log(1.0 + a[3] / T + a[4] * T);
    S = S_low * S_high / (S_low + S_high);
  }
  return std::max(S, 0.0) * ICRU49_UNITS;
}

double density_effect_sternheimer(
  double beta_gamma, const StoppingMedium& medium)
{
  constexpr double TWO_LN10 {4.605170185988092};
  double X = std::log10(beta_gamma);
  if (X < medium.X0) {
    return 0.0;
  }
  double delta = TWO_LN10 * X - medium.C_bar;
  if (X < medium.X1) {
    double a = (medium.C_bar - TWO_LN10 * medium.X0) /
               std::pow(medium.X1 - medium.X0, 3);
    delta += a * std::pow(medium.X1 - X, 3);
  }
  return std::max(delta, 0.0);
}

double bethe_stopping_power(
  ParticleType type, double E, const StoppingMedium& medium)
{
  double M = type.mass() * AMU_EV;
  double z = type.charge_number();

  double gamma = 1.0 + E / M;
  double beta_sq = 1.0 - 1.0 / (gamma * gamma);
  double bg_sq = beta_sq * gamma * gamma;
  double r = MASS_ELECTRON_EV / M;

  // Maximum energy transfer to a free electron in a single collision
  double T_max =
    2.0 * MASS_ELECTRON_EV * bg_sq / (1.0 + 2.0 * gamma * r + r * r);

  double eta = std::sqrt(bg_sq);
  double delta = density_effect_sternheimer(eta, medium);
  double I = std::exp(medium.log_I);
  double C = shell_correction(I, eta);

  // Stopping number
  double L = 0.5 * (std::log(2.0 * MASS_ELECTRON_EV * bg_sq * T_max) -
                     2.0 * medium.log_I) -
             beta_sq - 0.5 * delta - C / medium.mean_Z;
  L += bloch_correction(z / (FINE_STRUCTURE * std::sqrt(beta_sq)));

  return BETHE_K * medium.electrons_per_g / ATOMS_PER_MOL * z * z / beta_sq * L;
}

double electronic_stopping_power(
  ParticleType type, double E, const StoppingMedium& medium)
{
  double mass_u = type.mass();
  double E_bethe = BETHE_ENERGY_PER_U * mass_u;

  // ICRU 49 parametrization with Bragg's additivity rule. Hydrogen isotopes
  // use the proton data and helium isotopes the alpha data, at the same
  // velocity.
  auto low_energy = [&](double E_ion) {
    double S = 0.0;
    if (type.charge_number() == 1) {
      double E_p = E_ion * MASS_PROTON / mass_u;
      for (int i = 0; i < medium.Z.size(); ++i) {
        S += medium.atoms_per_g[i] * proton_stopping_icru49(medium.Z[i], E_p);
      }
    } else {
      double E_a = E_ion * MASS_ALPHA / mass_u;
      for (int i = 0; i < medium.Z.size(); ++i) {
        S += medium.atoms_per_g[i] * alpha_stopping_icru49(medium.Z[i], E_a);
      }
    }
    return S;
  };

  if (E < E_bethe) {
    return low_energy(E);
  }

  // Scale the Bethe formula so that it joins the low-energy parametrization
  // continuously at E_bethe, with the correction vanishing as 1/E
  double ratio =
    low_energy(E_bethe) / bethe_stopping_power(type, E_bethe, medium);
  return bethe_stopping_power(type, E, medium) *
         (1.0 + (ratio - 1.0) * E_bethe / E);
}

//==============================================================================
// Multiple Coulomb scattering (Lynch and Dahl, Nucl. Instr. Meth. B 58 (1991)
// 6)
//==============================================================================

void scattering_parameters(const ScatteringMedium& medium, int z, double p,
  double beta, double t, double& chi_c2, double& ln_chi_a2)
{
  // Characteristic angle: chi_c^2 = 4 pi N_A e^4 z^2 sum[Z(Z+1) X/A] t / (p
  // beta c)^2, where 4 pi N_A e^4 = 0.157 MeV^2 cm^2/mol
  double pv = p * beta;
  chi_c2 = 0.157 * z * z * medium.total_weight * t / (pv * pv);

  // Screening angle of each constituent, chi_a^2 = 2.007e-5 Z^(2/3) [1 +
  // 3.34 (Z z alpha / beta)^2] / p^2, combined as a Z(Z+1)-weighted mean of
  // its logarithm
  constexpr double ALPHA {7.2973525693e-3};
  ln_chi_a2 = 0.0;
  for (int i = 0; i < medium.Z.size(); ++i) {
    double Z = medium.Z[i];
    double q = Z * z * ALPHA / beta;
    double chi_a2 =
      2.007e-5 * std::pow(Z, 2.0 / 3.0) * (1.0 + 3.34 * q * q) / (p * p);
    ln_chi_a2 += medium.weight[i] * std::log(chi_a2);
  }
  ln_chi_a2 /= medium.total_weight;
}

double lynch_dahl_variance(double chi_c2, double ln_chi_a2)
{
  if (chi_c2 <= 0.0)
    return 0.0;
  constexpr double F {0.98};
  double omega = chi_c2 / (1.167 * std::exp(ln_chi_a2));
  double v = 0.5 * omega / (1.0 - F);
  // For small v, (1 + v)/v ln(1 + v) - 1 = v/2 - v^2/6 + ...
  double g =
    (v < 1.0e-4) ? v * (0.5 - v / 6.0) : (1.0 + v) / v * std::log1p(v) - 1.0;
  return chi_c2 / (1.0 + F * F) * g;
}

std::string csda_particle_name(ParticleType type)
{
  switch (type.pdg_number()) {
  case PDG_PROTON:
    return "proton";
  case PDG_DEUTERON:
    return "deuteron";
  case PDG_TRITON:
    return "triton";
  case PDG_HELION:
    return "helion";
  case PDG_ALPHA:
    return "alpha";
  default:
    return type.str();
  }
}

} // namespace openmc
