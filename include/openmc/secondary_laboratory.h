//! \file secondary_laboratory.h
//! Laboratory angle-energy distribution (ACE law 67)

#ifndef OPENMC_SECONDARY_LABORATORY_H
#define OPENMC_SECONDARY_LABORATORY_H

#include "hdf5.h"

#include "openmc/angle_energy.h"
#include "openmc/endf.h"
#include "openmc/vector.h"

namespace openmc {

//==============================================================================
//! Angle-energy distribution given in the laboratory frame as a tabulated
//! angular distribution p(mu|E) and outgoing energy distributions p(E'|mu,E)
//! on a grid of cosines. Corresponds to ACE law 67 as used by the incident
//! charged-particle tables of MCNP6 and PHITS.
//==============================================================================

class LaboratoryAngleEnergy : public AngleEnergy {
public:
  //! Tabulated one-dimensional distribution with its CDF
  struct Table {
    Interpolation interpolation;
    vector<double> x; //!< Abscissa (mu or E' [eV])
    vector<double> p; //!< Probability density
    vector<double> c; //!< Cumulative distribution
    bool empty() const { return c.empty() || c.back() <= 0.0; }

    //! Sample a value from the table
    double sample(uint64_t* seed) const;

    //! Evaluate the probability density
    double evaluate(double x) const;
  };

  //! Distributions at a single incident energy
  struct LabTable {
    Table mu;                 //!< Angular distribution
    Interpolation interp_mu;  //!< Interpolation between cosines of mu_grid
    vector<double> mu_grid;   //!< Cosines of the outgoing energy tables
    vector<Table> energy_out; //!< Outgoing energy distribution per cosine
  };

  explicit LaboratoryAngleEnergy(hid_t group);

  //! Sample distribution for an angle and energy
  //! \param[in] E_in Incoming energy in [eV]
  //! \param[out] E_out Outgoing energy in [eV]
  //! \param[out] mu Outgoing cosine with respect to current direction
  //! \param[inout] seed Pseudorandom seed pointer
  void sample(
    double E_in, double& E_out, double& mu, uint64_t* seed) const override;

  //! Sample an outgoing energy and evaluate the angular PDF
  //! \param[in] E_in Incoming energy in [eV]
  //! \param[in] mu Scattering cosine with respect to current direction
  //! \param[out] E_out Outgoing energy in [eV]
  //! \param[inout] seed Pseudorandom seed pointer
  //! \return Probability density for the scattering cosine
  double sample_energy_and_pdf(
    double E_in, double mu, double& E_out, uint64_t* seed) const override;

  const vector<double>& energy() const { return energy_; }
  const vector<LabTable>& distribution() const { return distribution_; }

private:
  //! Sample the index of the incident energy table
  int sample_index(double E_in, uint64_t* seed) const;

  //! Sample the outgoing energy given the cosine
  double sample_energy(const LabTable& d, double mu, uint64_t* seed) const;

  vector<double> energy_;         //!< Incident energies [eV]
  vector<LabTable> distribution_; //!< Distributions at each energy
};

} // namespace openmc

#endif // OPENMC_SECONDARY_LABORATORY_H
