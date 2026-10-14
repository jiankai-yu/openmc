#include <cmath>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "openmc/atomic_mass.h"
#include "openmc/constants.h"
#include "openmc/csda.h"
#include "openmc/particle_type.h"

using Catch::Approx;
using namespace openmc;

namespace {

constexpr double ATOMS_PER_MOL {N_AVOGADRO * 1.0e24};

//! Liquid water with I = 75 eV as used by NIST PSTAR
StoppingMedium water()
{
  StoppingMedium m;
  double molar_mass = 2 * 1.00794 + 15.9994;
  m.Z = {1, 8};
  m.atoms_per_g = {2 * ATOMS_PER_MOL / molar_mass, ATOMS_PER_MOL / molar_mass};
  m.density = 1.0;
  m.finalize(75.0);
  return m;
}

//! Aluminum with the elemental mean excitation energy (166 eV)
StoppingMedium aluminum()
{
  StoppingMedium m;
  m.Z = {13};
  m.atoms_per_g = {ATOMS_PER_MOL / 26.9815};
  m.density = 2.699;
  m.finalize(-1.0);
  return m;
}

// Convert [eV cm^2/g] to [MeV cm^2/g]
double mev(double S)
{
  return S * 1.0e-6;
}

} // namespace

TEST_CASE("Mean excitation energies")
{
  REQUIRE(mean_excitation_energy(1) == 19.2);
  REQUIRE(mean_excitation_energy(8) == 95.0);
  REQUIRE(mean_excitation_energy(13) == 166.0);
  REQUIRE(mean_excitation_energy(82) == 823.0);
  REQUIRE(aluminum().log_I == Approx(std::log(166.0)));
}

TEST_CASE("Proton electronic stopping power in water matches PSTAR")
{
  auto m = water();
  auto p = ParticleType::proton();

  // NIST PSTAR electronic mass stopping powers [MeV cm^2/g]. Below a few MeV,
  // Bragg's additivity rule with elemental data overestimates the stopping
  // power of water, for which PSTAR uses water-specific fits.
  REQUIRE(
    mev(electronic_stopping_power(p, 1.0e6, m)) == Approx(260.8).epsilon(0.03));
  REQUIRE(mev(electronic_stopping_power(p, 10.0e6, m)) ==
          Approx(45.67).epsilon(0.015));
  REQUIRE(mev(electronic_stopping_power(p, 100.0e6, m)) ==
          Approx(7.289).epsilon(0.01));
  REQUIRE(mev(electronic_stopping_power(p, 200.0e6, m)) ==
          Approx(4.492).epsilon(0.01));
}

TEST_CASE("Proton electronic stopping power in aluminum matches PSTAR")
{
  auto m = aluminum();
  auto p = ParticleType::proton();
  REQUIRE(mev(electronic_stopping_power(p, 100.0e6, m)) ==
          Approx(5.678).epsilon(0.01));
}

TEST_CASE("Stopping power is continuous at the Bethe transition")
{
  auto m = water();
  for (auto type : {ParticleType::proton(), ParticleType::alpha()}) {
    double E = 2.0e6 * type.mass();
    double below = electronic_stopping_power(type, E * (1.0 - 1.0e-9), m);
    double above = electronic_stopping_power(type, E, m);
    REQUIRE(below == Approx(above).epsilon(1.0e-6));
  }

  // The stopping power is positive down to very low energies
  for (double E = 10.0; E < 2.0e6; E *= 1.5) {
    REQUIRE(electronic_stopping_power(ParticleType::proton(), E, m) > 0.0);
  }
}

TEST_CASE("Stopping power scales with charge squared at equal velocity")
{
  auto m = water();
  auto p = ParticleType::proton();

  // Deuteron at the same velocity as a 50 MeV proton
  auto d = ParticleType::deuteron();
  double E_p = 50.0e6;
  double E_d = E_p * d.mass() / p.mass();
  REQUIRE(electronic_stopping_power(d, E_d, m) ==
          Approx(electronic_stopping_power(p, E_p, m)).epsilon(0.005));

  // Alpha at the same velocity as a 100 MeV proton
  auto a = ParticleType::alpha();
  double E_a = 100.0e6 * a.mass() / p.mass();
  REQUIRE(electronic_stopping_power(a, E_a, m) ==
          Approx(4.0 * electronic_stopping_power(p, 100.0e6, m)).epsilon(0.01));
}

TEST_CASE("CSDA range table")
{
  auto m = water();
  auto p = ParticleType::proton();
  CsdaTable table {p, m, 1.0e3, 1.0e9, 200};

  SECTION("Ranges match PSTAR CSDA ranges [g/cm^2]")
  {
    REQUIRE(table.range(10.0e6) == Approx(0.1230).epsilon(0.01));
    REQUIRE(table.range(100.0e6) == Approx(7.718).epsilon(0.005));
    REQUIRE(table.range(150.0e6) == Approx(15.77).epsilon(0.005));
    REQUIRE(table.range(200.0e6) == Approx(25.96).epsilon(0.005));
  }

  SECTION("Range is monotonic and consistent with the stopping power")
  {
    double R_prev = 0.0;
    for (double E = 1.0e3; E < 1.0e9; E *= 1.37) {
      double R = table.range(E);
      REQUIRE(R > R_prev);
      R_prev = R;
    }
    // dR/dE = 1/S
    double E = 50.0e6;
    double h = 1.0e-3 * E;
    double dRdE = (table.range(E + h) - table.range(E - h)) / (2.0 * h);
    REQUIRE(dRdE == Approx(1.0 / table.stopping_power(E)).epsilon(1.0e-3));
  }

  SECTION("Energy after a thickness inverts the range")
  {
    for (double E : {5.0e3, 1.0e6, 30.0e6, 150.0e6}) {
      for (double frac : {0.0, 0.1, 0.5, 0.9}) {
        double t = frac * table.range(E);
        double E_after = table.energy_after(E, t);
        REQUIRE(
          table.range(E_after) == Approx(table.range(E) - t).epsilon(1.0e-9));
      }
    }
    REQUIRE(table.energy_after(100.0e6, 0.0) == Approx(100.0e6));
    REQUIRE(table.energy_after(100.0e6, table.range(100.0e6)) == 0.0);
    REQUIRE(table.energy_after(100.0e6, 1.0e3) == 0.0);
  }

  SECTION("Below the table, stopping power varies as sqrt(E)")
  {
    double S_min = table.stopping_power(1.0e3);
    REQUIRE(table.stopping_power(250.0) == Approx(0.5 * S_min));
    REQUIRE(table.range(250.0) == Approx(0.5 * table.range(1.0e3)));
  }
}

TEST_CASE("Heavy charged particle types")
{
  REQUIRE(ParticleType::proton().transport_index() == 4);
  REQUIRE(ParticleType::alpha().transport_index() == N_TRANSPORT_TYPES - 1);
  REQUIRE(ParticleType::helion().is_heavy_charged());
  REQUIRE(!ParticleType::electron().is_heavy_charged());
  REQUIRE(ParticleType::alpha().charge_number() == 2);
  REQUIRE(ParticleType::triton().charge_number() == 1);
  REQUIRE(ParticleType {"helion"} == ParticleType::helion());
  REQUIRE(ParticleType {"He3"} == ParticleType::helion());
  REQUIRE(csda_index(ParticleType::alpha()) == N_CSDA_TYPES - 1);
  REQUIRE(csda_particle_name(ParticleType::deuteron()) == "deuteron");
}
