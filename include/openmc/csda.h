//! \file csda.h
//! \brief Continuous slowing down approximation (CSDA) for heavy charged
//! particles (protons, deuterons, tritons, helions, and alphas)

#ifndef OPENMC_CSDA_H
#define OPENMC_CSDA_H

#include <string>

#include "openmc/particle_type.h"
#include "openmc/vector.h"

namespace openmc {

//==============================================================================
//! Composition and bulk properties of a medium needed to compute the
//! electronic stopping power of heavy charged particles
//==============================================================================

struct StoppingMedium {
  vector<int> Z;               //!< Atomic number of each constituent
  vector<double> atoms_per_g;  //!< Atoms of each constituent per gram
  double electrons_per_g {0.}; //!< Electrons per gram
  double mean_Z {0.};          //!< Atom-averaged atomic number
  double density {0.};         //!< Mass density in [g/cm^3]
  double log_I {0.};           //!< Log of mean excitation energy in [eV]
  bool gas {false};            //!< Use the density effect for gases?

  // Sternheimer-Peierls density effect parameters
  double C_bar {0.};
  double X0 {0.};
  double X1 {0.};

  //! Set derived quantities (electron density, I, density effect)
  //
  //! \param[in] I Mean excitation energy in [eV]; if negative, it is obtained
  //!   from elemental values with Bragg's additivity rule
  void finalize(double I);
};

//==============================================================================
//! Tabulated mass stopping power and CSDA range of one particle type in one
//! medium
//==============================================================================

class CsdaTable {
public:
  CsdaTable() = default;

  //! Build the table on a logarithmic energy grid
  //
  //! \param[in] type Heavy charged particle type
  //! \param[in] medium Stopping medium
  //! \param[in] E_min Minimum kinetic energy in [eV]
  //! \param[in] E_max Maximum kinetic energy in [eV]
  //! \param[in] points_per_decade Number of grid points per energy decade
  CsdaTable(ParticleType type, const StoppingMedium& medium, double E_min,
    double E_max, int points_per_decade);

  //! Mass electronic stopping power in [eV cm^2/g]
  double stopping_power(double E) const;

  //! CSDA range in [g/cm^2]
  double range(double E) const;

  //! Kinetic energy in [eV] after traversing a mass thickness of t [g/cm^2]
  //! starting from energy E. Returns zero if t is at least the range.
  double energy_after(double E, double t) const;

  double energy_min() const { return E_min_; }
  double energy_max() const { return E_max_; }
  bool empty() const { return log_E_.empty(); }

private:
  double E_min_ {0.};
  double E_max_ {0.};
  double log_E_min_ {0.};
  double inv_dlog_E_ {0.};
  vector<double> log_E_; //!< Log of kinetic energy
  vector<double> log_S_; //!< Log of mass stopping power
  vector<double> log_R_; //!< Log of CSDA range
};

//==============================================================================
//! Composition of a medium for multiple Coulomb scattering (Lynch and Dahl,
//! Nucl. Instr. Meth. B 58 (1991) 6)
//==============================================================================

struct ScatteringMedium {
  vector<int> Z;            //!< Atomic number of each constituent
  vector<double> weight;    //!< Z(Z+1) times moles per gram [mol/g]
  double total_weight {0.}; //!< Sum of the weights [mol/g]

  bool empty() const { return Z.empty(); }
};

//! Increment of the multiple scattering parameters over a path
//
//! \param[in] medium Scattering medium
//! \param[in] z Charge number of the particle
//! \param[in] p Momentum in [MeV/c]
//! \param[in] beta Speed relative to the speed of light
//! \param[in] t Mass thickness of the path in [g/cm^2]
//! \param[out] chi_c2 Characteristic angle squared chi_c^2 [rad^2]
//! \param[out] ln_chi_a2 Log of the screening angle squared ln(chi_a^2),
//!   averaged over the constituents with their Z(Z+1) weights
void scattering_parameters(const ScatteringMedium& medium, int z, double p,
  double beta, double t, double& chi_c2, double& ln_chi_a2);

//! Width of the Gaussian approximation of the projected angular distribution
//! from the Lynch-Dahl formula (F = 0.98)
//
//! \param[in] chi_c2 Characteristic angle squared [rad^2]
//! \param[in] ln_chi_a2 Log of the screening angle squared
//! \return Variance theta_0^2 of the projected angle [rad^2]
double lynch_dahl_variance(double chi_c2, double ln_chi_a2);

//==============================================================================
// Non-member functions
//==============================================================================

//! Mean excitation energy of an element in [eV] (ICRU Report 37)
double mean_excitation_energy(int Z);

//! Electronic stopping cross section of an element for protons from the
//! ICRU Report 49 parametrization
//
//! \param[in] Z Atomic number of the target
//! \param[in] E Proton kinetic energy in [eV]
//! \return Stopping cross section in [eV cm^2/atom]
double proton_stopping_icru49(int Z, double E);

//! Electronic stopping cross section of an element for alpha particles from
//! the ICRU Report 49 parametrization
//
//! \param[in] Z Atomic number of the target
//! \param[in] E Alpha kinetic energy in [eV]
//! \return Stopping cross section in [eV cm^2/atom]
double alpha_stopping_icru49(int Z, double E);

//! Mass electronic stopping power from the Bethe formula with shell, density
//! effect, and Bloch corrections
//
//! \param[in] type Heavy charged particle type
//! \param[in] E Kinetic energy in [eV]
//! \param[in] medium Stopping medium
//! \return Mass stopping power in [eV cm^2/g]
double bethe_stopping_power(
  ParticleType type, double E, const StoppingMedium& medium);

//! Mass electronic stopping power combining the ICRU 49 parametrization at
//! low energy with the Bethe formula at high energy
//
//! \param[in] type Heavy charged particle type
//! \param[in] E Kinetic energy in [eV]
//! \param[in] medium Stopping medium
//! \return Mass stopping power in [eV cm^2/g]
double electronic_stopping_power(
  ParticleType type, double E, const StoppingMedium& medium);

//! Sternheimer-Peierls density effect correction
//
//! \param[in] beta_gamma Product of particle beta and gamma
//! \param[in] medium Stopping medium
double density_effect_sternheimer(
  double beta_gamma, const StoppingMedium& medium);

//! Name used for a heavy charged particle in settings (e.g. "proton")
std::string csda_particle_name(ParticleType type);

//! Index of a heavy charged particle in per-material CSDA table arrays
inline int csda_index(ParticleType type)
{
  return type.transport_index() - ParticleType::proton().transport_index();
}

//! Number of heavy charged particle types transported with CSDA
constexpr int N_CSDA_TYPES {5};

} // namespace openmc

#endif // OPENMC_CSDA_H
