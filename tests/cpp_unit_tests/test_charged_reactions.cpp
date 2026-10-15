#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "openmc/charged_reactions.h"

using namespace openmc;

namespace {

// Masses in [u]
constexpr double M_N = 1.008664916;
constexpr double M_D = 2.013553213;
constexpr double M_T = 3.015500716;
constexpr double M_ALPHA = 4.001506179;

// Lab energy of the ejectile b of a two-body reaction a + A -> b + B at lab
// angle cos_theta (forward solution, nonrelativistic)
double two_body(
  double E, double ma, double mA, double mb, double mB, double Q, double mu)
{
  double a = std::sqrt(ma * mb * E) * mu;
  double disc = a * a + (mB + mb) * (mB * Q + (mB - ma) * E);
  double root = (a + std::sqrt(disc)) / (mB + mb);
  return root * root;
}

} // namespace

TEST_CASE("CM to lab transformation reduces to the neutron formula")
{
  // Equal projectile and product masses: E_lab = E' + (E + 2 mu sqrt(A E E'))
  // / (A + 1)^2 for E' measured in CM (OpenMC neutron scattering)
  double A = 11.8969;
  double E = 2.0e6;
  double E_cm = 1.5e6;
  double mu_cm = 0.3;
  double E_out = E_cm;
  double mu = mu_cm;
  cm_to_lab(E, 1.0, A, 1.0, E_out, mu);
  double E_ref = E_cm + (E + 2.0 * mu_cm * (A + 1.0) * std::sqrt(E * E_cm)) /
                          ((A + 1.0) * (A + 1.0));
  REQUIRE(E_out == Catch::Approx(E_ref).epsilon(1e-12));
  double mu_ref =
    mu_cm * std::sqrt(E_cm / E_ref) + 1.0 / (A + 1.0) * std::sqrt(E / E_ref);
  REQUIRE(mu == Catch::Approx(mu_ref).epsilon(1e-12));
}

TEST_CASE("CM to lab transformation gives D-T two-body kinematics")
{
  // d + T -> n + He4 at 1 MeV: transform the CM neutron energy and angle and
  // compare with the lab two-body solution at the resulting lab angle
  // Nonrelativistic kinematics conserves mass, so the residual mass is taken
  // as m_d + m_T - m_n (it differs from the alpha mass by Q/c^2)
  double Q = 17.589e6;
  double E = 1.0e6;
  double m_total = M_D + M_T;
  double m_res = m_total - M_N;
  double E_avail = M_T / m_total * E + Q;
  double E_cm = m_res / (M_N + m_res) * E_avail;
  for (double mu_cm : {-1.0, -0.5, 0.0, 0.5, 1.0}) {
    double E_out = E_cm;
    double mu = mu_cm;
    cm_to_lab(E, M_D, M_T, M_N, E_out, mu);
    double ref = two_body(E, M_D, M_T, M_N, m_res, Q, mu);
    REQUIRE(E_out == Catch::Approx(ref).epsilon(1e-9));
  }
  // At zero degrees the neutron energy of 1 MeV D-T is about 16.76 MeV
  double E_out = E_cm;
  double mu = 1.0;
  cm_to_lab(E, M_D, M_T, M_N, E_out, mu);
  REQUIRE(E_out == Catch::Approx(16.76e6).epsilon(2e-3));
  REQUIRE(mu == Catch::Approx(1.0));
}

TEST_CASE("CM to lab transformation of a product at rest in CM")
{
  // A product at rest in CM moves with the center of mass
  double E_out = 0.0;
  double mu = -0.7;
  cm_to_lab(4.0e6, M_D, M_T, M_ALPHA, E_out, mu);
  double v2 = M_D * M_ALPHA * 4.0e6 / ((M_D + M_T) * (M_D + M_T));
  REQUIRE(E_out == Catch::Approx(v2));
  REQUIRE(mu == Catch::Approx(1.0));
}
