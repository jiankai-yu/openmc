#include "openmc/incl_interface.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <map>
#include <mutex>
#include <thread>
#include <tuple>

#include <fmt/core.h>

#include "openmc/constants.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/nuclide.h"
#include "openmc/particle.h"
#include "openmc/random_lcg.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"
#include "openmc/vector.h"

#ifdef OPENMC_INCL_ENABLED
#include "G4Alpha.hh"
#include "G4BaryonConstructor.hh"
#include "G4BosonConstructor.hh"
#include "G4ComponentGGHadronNucleusXsc.hh"
#include "G4ComponentGGNuclNuclXsc.hh"
#include "G4DeexPrecoParameters.hh"
#include "G4Deuteron.hh"
#include "G4DynamicParticle.hh"
#include "G4Evaporation.hh"
#include "G4EvaporationLevelDensityParameter.hh"
#include "G4ExcitationHandler.hh"
#include "G4Fragment.hh"
#include "G4GEMCoulombBarrier.hh"
#include "G4GEMProbability.hh"
#include "G4GenericIon.hh"
#include "G4NucleiProperties.hh"
#include "G4PhysicsModelCatalog.hh"
#include "G4RandomDirection.hh"
#include "G4VEvaporationChannel.hh"
// GEM emission probabilities of the 66 ejectiles
#include "G4AlphaGEMProbability.hh"
#include "G4B10GEMProbability.hh"
#include "G4B11GEMProbability.hh"
#include "G4B12GEMProbability.hh"
#include "G4B13GEMProbability.hh"
#include "G4B8GEMProbability.hh"
#include "G4Be10GEMProbability.hh"
#include "G4Be11GEMProbability.hh"
#include "G4Be12GEMProbability.hh"
#include "G4Be7GEMProbability.hh"
#include "G4Be9GEMProbability.hh"
#include "G4C10GEMProbability.hh"
#include "G4C11GEMProbability.hh"
#include "G4C12GEMProbability.hh"
#include "G4C13GEMProbability.hh"
#include "G4C14GEMProbability.hh"
#include "G4C15GEMProbability.hh"
#include "G4C16GEMProbability.hh"
#include "G4DeuteronGEMProbability.hh"
#include "G4F17GEMProbability.hh"
#include "G4F18GEMProbability.hh"
#include "G4F19GEMProbability.hh"
#include "G4F20GEMProbability.hh"
#include "G4F21GEMProbability.hh"
#include "G4HadFinalState.hh"
#include "G4HadProjectile.hh"
#include "G4HadronicParameters.hh"
#include "G4He3.hh"
#include "G4He3GEMProbability.hh"
#include "G4He6GEMProbability.hh"
#include "G4He8GEMProbability.hh"
#include "G4INCLXXInterface.hh"
#include "G4IonConstructor.hh"
#include "G4IonTable.hh"
#include "G4Ions.hh"
#include "G4LeptonConstructor.hh"
#include "G4Li6GEMProbability.hh"
#include "G4Li7GEMProbability.hh"
#include "G4Li8GEMProbability.hh"
#include "G4Li9GEMProbability.hh"
#include "G4MesonConstructor.hh"
#include "G4Mg22GEMProbability.hh"
#include "G4Mg23GEMProbability.hh"
#include "G4Mg24GEMProbability.hh"
#include "G4Mg25GEMProbability.hh"
#include "G4Mg26GEMProbability.hh"
#include "G4Mg27GEMProbability.hh"
#include "G4Mg28GEMProbability.hh"
#include "G4N12GEMProbability.hh"
#include "G4N13GEMProbability.hh"
#include "G4N14GEMProbability.hh"
#include "G4N15GEMProbability.hh"
#include "G4N16GEMProbability.hh"
#include "G4N17GEMProbability.hh"
#include "G4Na21GEMProbability.hh"
#include "G4Na22GEMProbability.hh"
#include "G4Na23GEMProbability.hh"
#include "G4Na24GEMProbability.hh"
#include "G4Na25GEMProbability.hh"
#include "G4Ne18GEMProbability.hh"
#include "G4Ne19GEMProbability.hh"
#include "G4Ne20GEMProbability.hh"
#include "G4Ne21GEMProbability.hh"
#include "G4Ne22GEMProbability.hh"
#include "G4Ne23GEMProbability.hh"
#include "G4Ne24GEMProbability.hh"
#include "G4Neutron.hh"
#include "G4NeutronGEMProbability.hh"
#include "G4NuclearLevelData.hh"
#include "G4Nucleus.hh"
#include "G4O14GEMProbability.hh"
#include "G4O15GEMProbability.hh"
#include "G4O16GEMProbability.hh"
#include "G4O17GEMProbability.hh"
#include "G4O18GEMProbability.hh"
#include "G4O19GEMProbability.hh"
#include "G4O20GEMProbability.hh"
#include "G4ParticleTable.hh"
#include "G4PreCompoundModel.hh"
#include "G4ProcessManager.hh"
#include "G4Proton.hh"
#include "G4ProtonGEMProbability.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4Triton.hh"
#include "G4TritonGEMProbability.hh"
#include "G4Version.hh"
#include "Randomize.hh"
#endif

namespace openmc {

namespace {

// Incident particles handled by INCL++
const std::array<ParticleType, 6> INCL_TYPES {ParticleType::neutron(),
  ParticleType::proton(), ParticleType::deuteron(), ParticleType::triton(),
  ParticleType::helion(), ParticleType::alpha()};

// Inelastic cross sections are tabulated on a logarithmic grid
constexpr double XS_E_MIN {1.0e6};  // [eV]
constexpr double XS_E_MAX {1.0e11}; // [eV]
constexpr int XS_N {601};

struct Target {
  int Z;
  int A;
  double density;                           //!< Atom density [atom/b-cm]
  std::array<int, N_TRANSPORT_TYPES> table; //!< Index in xs_tables, or -1
};

vector<vector<Target>> material_targets; //!< Targets of each material
vector<vector<double>> xs_tables;        //!< Inelastic cross sections [b]
double log_e_min;
double dlog_e;
double neutron_threshold {INFTY};

// Residual nuclide production: (material index, Z, A, excitation energy
// rounded to 1 eV) -> weight. Each thread fills its own map during a batch;
// the maps are merged into per-batch sums at the end of every batch.
using ResidueKey = std::tuple<int, int, int, int64_t>;
using ResidueMap = std::map<ResidueKey, double>;
thread_local ResidueMap* thread_residues {nullptr};
vector<ResidueMap*> all_thread_residues;
std::mutex residue_mutex;
std::map<ResidueKey, std::array<double, 2>> residue_results; //!< sum, sum^2
int residue_realizations {0};

//! Inelastic cross section of a target [b], interpolated in log(E)
double table_xs(int table, double E)
{
  double x = (std::log(E) - log_e_min) / dlog_e;
  x = std::clamp(x, 0.0, static_cast<double>(XS_N - 1));
  int i = std::min(static_cast<int>(x), XS_N - 2);
  double f = x - i;
  const auto& t = xs_tables[table];
  return (1.0 - f) * t[i] + f * t[i + 1];
}

#ifdef OPENMC_INCL_ENABLED

std::atomic<int> next_worker {0};

void build_xs_tables();
thread_local G4INCLXXInterface* thread_incl {nullptr};

//! Emission of one ejectile in the generalized evaporation model (GEM) of
//! Furihata (Nucl. Instrum. Meth. B 171 (2000) 251). The emission width, the
//! Coulomb barrier and the level densities are those of G4GEMChannel, but
//! the kinetic energy is sampled from its exact distribution. G4GEMChannel
//! samples it by rejection with an envelope that does not bound the density
//! and returns a uniform energy after 100 rejections, which happens for most
//! emissions from the highly excited remnants of the cascade: ejectiles then
//! take away far too much energy (too few evaporation neutrons and a spurious
//! tail up to hundreds of MeV).
class GEMChannel : public G4VEvaporationChannel {
public:
  GEMChannel(int A, int Z, G4GEMProbability* prob)
    : G4VEvaporationChannel("GEM"), A_(A), Z_(Z), prob_(prob), barrier_(A, Z)
  {
    prob_->SetCoulomBarrier(&barrier_);
    mass_ = G4NucleiProperties::GetNuclearMass(A, Z);
    nuc_data_ = G4NuclearLevelData::GetInstance();
    sec_id_ = G4PhysicsModelCatalog::GetModelID("model_G4GEMChannel");
  }
  ~GEMChannel() override { delete prob_; }

  //! Total emission width (as G4GEMChannel::GetEmissionProbability)
  G4double GetEmissionProbability(G4Fragment* f) override
  {
    int A = f->GetA_asInt();
    int Z = f->GetZ_asInt();
    res_A_ = A - A_;
    res_Z_ = Z - Z_;
    width_ = 0.0;
    if (res_A_ < res_Z_ || res_Z_ < 0 || res_A_ < A_)
      return 0.0;
    double U = f->GetExcitationEnergy() - nuc_data_->GetPairingCorrection(Z, A);
    if (U <= 0.0)
      return 0.0;
    res_mass_ = G4NucleiProperties::GetNuclearMass(res_A_, res_Z_);
    double E_tot = f->GetGroundStateMass() + U;
    barrier_value_ = barrier_.GetCoulombBarrier(res_A_, res_Z_, U);
    if (E_tot <= res_mass_ + mass_ + barrier_value_)
      return 0.0;
    t_max_ = ((E_tot - res_mass_) * (E_tot + res_mass_) + mass_ * mass_) /
               (2.0 * E_tot) -
             mass_ - barrier_value_;
    if (t_max_ > 0.0)
      width_ = prob_->EmissionProbability(*f, t_max_);
    return width_;
  }

  //! Emit the ejectile isotropically in the rest frame of the nucleus (as
  //! G4GEMChannel::EmittedFragment) with a sampled kinetic energy
  G4Fragment* EmittedFragment(G4Fragment* f) override
  {
    double E = sample_energy(*f) + mass_;
    G4LorentzVector p_ej(
      G4RandomDirection() * std::sqrt((E - mass_) * (E + mass_)), E);
    G4LorentzVector p_res = f->GetMomentum();
    p_ej.boost(p_res.boostVector());
    auto* ejectile = new G4Fragment(A_, Z_, p_ej);
    ejectile->SetCreatorModelID(sec_id_);
    p_res -= p_ej;
    f->SetZandA_asInt(res_Z_, res_A_);
    f->SetMomentum(p_res);
    f->SetCreatorModelID(sec_id_);
    return ejectile;
  }

  void Dump() const override {}

private:
  //! Sample the kinetic energy of the ejectile, eps in [V, V + t_max], from
  //! P(eps) ~ (eps + beta) rho(U_res), where rho is the level density of the
  //! residual nucleus with excitation U_res = V + t_max - eps (constant
  //! temperature below Ex, Fermi gas above; Furihata's eqs. 13-15), with the
  //! inverse cumulative distribution on a grid that is fine near the barrier
  double sample_energy(const G4Fragment& f)
  {
    constexpr int N = 256;
    constexpr double X_MIN = 1.0e-6;
    double beta = prob_->CalcBetaParam(f);
    double delta0 = nuc_data_->GetPairingCorrection(res_Z_, res_A_);
    double Ux = (2.5 + 150.0 / res_A_) * MeV;
    double Ex = Ux + delta0;
    double e_max = t_max_ + barrier_value_;

    auto log_density = [&](double eps) {
      double x = eps + beta;
      double u = e_max - eps - delta0;
      if (x <= 0.0)
        return -INFTY;
      double a = level_density_.LevelDensityParameter(res_A_, res_Z_, u);
      double rho;
      if (e_max - eps < Ex) {
        double T = 1.0 / (std::sqrt(a / Ux) - 1.5 / Ux);
        double E0 = Ex - T * (std::log(T) - 0.25 * std::log(a) -
                               1.25 * std::log(Ux) + 2.0 * std::sqrt(a * Ux));
        rho = (e_max - eps - E0) / T - std::log(T);
      } else {
        rho = 2.0 * std::sqrt(a * u) - 0.25 * std::log(a * u * u * u * u * u);
      }
      return std::log(x) + rho;
    };

    std::array<double, N> eps, w;
    double w_max = -INFTY;
    for (int i = 0; i < N; ++i) {
      double x = i == 0 ? 0.0
                        : X_MIN * std::pow(1.0 / X_MIN,
                                    static_cast<double>(i - 1) / (N - 2));
      eps[i] = barrier_value_ + x * t_max_;
      w[i] = log_density(eps[i]);
      w_max = std::max(w_max, w[i]);
    }
    if (w_max == -INFTY)
      return barrier_value_ + G4UniformRand() * t_max_;
    std::array<double, N> cdf;
    cdf[0] = 0.0;
    for (int i = 0; i < N; ++i)
      w[i] = std::exp(w[i] - w_max);
    for (int i = 1; i < N; ++i)
      cdf[i] = cdf[i - 1] + 0.5 * (w[i - 1] + w[i]) * (eps[i] - eps[i - 1]);

    // Bin of the cumulative distribution, then the linear density in it
    double c = G4UniformRand() * cdf[N - 1];
    int i = std::lower_bound(cdf.begin() + 1, cdf.end(), c) - cdf.begin() - 1;
    i = std::clamp(i, 0, N - 2);
    double h = eps[i + 1] - eps[i];
    double f0 = w[i];
    double f1 = w[i + 1];
    double r = (c - cdf[i]) / (cdf[i + 1] - cdf[i]);
    double s;
    if (std::abs(f1 - f0) < 1.0e-8 * (f0 + f1)) {
      s = r;
    } else {
      // Solve f0 s + (f1 - f0) s^2 / 2 = r (f0 + f1) / 2 for s in [0, 1]
      double d = f1 - f0;
      s = (-f0 + std::sqrt(f0 * f0 + r * d * (f0 + f1))) / d;
    }
    return eps[i] + std::clamp(s, 0.0, 1.0) * h;
  }

  int A_;
  int Z_;
  G4GEMProbability* prob_;
  G4GEMCoulombBarrier barrier_;
  G4EvaporationLevelDensityParameter level_density_;
  G4NuclearLevelData* nuc_data_;
  double mass_;
  int sec_id_;
  // State of the last call of GetEmissionProbability
  int res_A_ {0};
  int res_Z_ {0};
  double res_mass_ {0.0};
  double barrier_value_ {0.0};
  double t_max_ {0.0};
  double width_ {0.0};
};

//! Access to the channels of G4Evaporation (a protected member of its base)
struct EvaporationAccess : G4VEvaporation {
  static auto channels() { return &EvaporationAccess::theChannels; }
};

//! Replace the 66 particle channels of a G4Evaporation that uses the GEM
//! channel factory with GEMChannel, in the same order (photon evaporation
//! and fission, the first two channels, are kept)
void use_gem_channels(G4Evaporation* evap)
{
  auto* channels = evap->*EvaporationAccess::channels();
  if (!channels || channels->size() != 68) {
    fatal_error("Unexpected number of GEM evaporation channels in Geant4.");
  }
  std::size_t k = 2;
  auto add = [&](G4GEMProbability* prob, int A, int Z) {
    delete (*channels)[k];
    auto* ch = new GEMChannel(A, Z, prob);
    ch->Initialise();
    (*channels)[k++] = ch;
  };
  add(new G4NeutronGEMProbability, 1, 0);
  add(new G4ProtonGEMProbability, 1, 1);
  add(new G4DeuteronGEMProbability, 2, 1);
  add(new G4TritonGEMProbability, 3, 1);
  add(new G4He3GEMProbability, 3, 2);
  add(new G4AlphaGEMProbability, 4, 2);
  add(new G4He6GEMProbability, 6, 2);
  add(new G4He8GEMProbability, 8, 2);
  add(new G4Li6GEMProbability, 6, 3);
  add(new G4Li7GEMProbability, 7, 3);
  add(new G4Li8GEMProbability, 8, 3);
  add(new G4Li9GEMProbability, 9, 3);
  add(new G4Be7GEMProbability, 7, 4);
  add(new G4Be9GEMProbability, 9, 4);
  add(new G4Be10GEMProbability, 10, 4);
  add(new G4Be11GEMProbability, 11, 4);
  add(new G4Be12GEMProbability, 12, 4);
  add(new G4B8GEMProbability, 8, 5);
  add(new G4B10GEMProbability, 10, 5);
  add(new G4B11GEMProbability, 11, 5);
  add(new G4B12GEMProbability, 12, 5);
  add(new G4B13GEMProbability, 13, 5);
  add(new G4C10GEMProbability, 10, 6);
  add(new G4C11GEMProbability, 11, 6);
  add(new G4C12GEMProbability, 12, 6);
  add(new G4C13GEMProbability, 13, 6);
  add(new G4C14GEMProbability, 14, 6);
  add(new G4C15GEMProbability, 15, 6);
  add(new G4C16GEMProbability, 16, 6);
  add(new G4N12GEMProbability, 12, 7);
  add(new G4N13GEMProbability, 13, 7);
  add(new G4N14GEMProbability, 14, 7);
  add(new G4N15GEMProbability, 15, 7);
  add(new G4N16GEMProbability, 16, 7);
  add(new G4N17GEMProbability, 17, 7);
  add(new G4O14GEMProbability, 14, 8);
  add(new G4O15GEMProbability, 15, 8);
  add(new G4O16GEMProbability, 16, 8);
  add(new G4O17GEMProbability, 17, 8);
  add(new G4O18GEMProbability, 18, 8);
  add(new G4O19GEMProbability, 19, 8);
  add(new G4O20GEMProbability, 20, 8);
  add(new G4F17GEMProbability, 17, 9);
  add(new G4F18GEMProbability, 18, 9);
  add(new G4F19GEMProbability, 19, 9);
  add(new G4F20GEMProbability, 20, 9);
  add(new G4F21GEMProbability, 21, 9);
  add(new G4Ne18GEMProbability, 18, 10);
  add(new G4Ne19GEMProbability, 19, 10);
  add(new G4Ne20GEMProbability, 20, 10);
  add(new G4Ne21GEMProbability, 21, 10);
  add(new G4Ne22GEMProbability, 22, 10);
  add(new G4Ne23GEMProbability, 23, 10);
  add(new G4Ne24GEMProbability, 24, 10);
  add(new G4Na21GEMProbability, 21, 11);
  add(new G4Na22GEMProbability, 22, 11);
  add(new G4Na23GEMProbability, 23, 11);
  add(new G4Na24GEMProbability, 24, 11);
  add(new G4Na25GEMProbability, 25, 11);
  add(new G4Mg22GEMProbability, 22, 12);
  add(new G4Mg23GEMProbability, 23, 12);
  add(new G4Mg24GEMProbability, 24, 12);
  add(new G4Mg25GEMProbability, 25, 12);
  add(new G4Mg26GEMProbability, 26, 12);
  add(new G4Mg27GEMProbability, 27, 12);
  add(new G4Mg28GEMProbability, 28, 12);
}

//! Evaporation channels of the Geant4 de-excitation selected in the settings
//! ('gem' uses the GEM channel factory of Geant4 with GEMChannel)
G4DeexChannelType deexcitation_type()
{
  if (settings::incl_deexcitation == "gem" ||
      settings::incl_deexcitation == "g4gem")
    return fGEM;
  if (settings::incl_deexcitation == "gemvi")
    return fGEMVI;
  if (settings::incl_deexcitation == "evaporation")
    return fEvaporation;
  return fCombined;
}

//! Score the production of a nucleus with the given weight
void score_residue(int i_material, int Z, int A, double E_exc, double wgt)
{
  if (!thread_residues) {
    thread_residues = new ResidueMap;
    std::lock_guard<std::mutex> lock(residue_mutex);
    all_thread_residues.push_back(thread_residues);
  }
  (*thread_residues)[{i_material, Z, A, std::llround(E_exc)}] += wgt;
}

const G4ParticleDefinition* g4_definition(ParticleType type)
{
  switch (type.pdg_number()) {
  case PDG_NEUTRON:
    return G4Neutron::Definition();
  case PDG_PROTON:
    return G4Proton::Definition();
  case PDG_DEUTERON:
    return G4Deuteron::Definition();
  case PDG_TRITON:
    return G4Triton::Definition();
  case PDG_HELION:
    return G4He3::Definition();
  case PDG_ALPHA:
    return G4Alpha::Definition();
  default:
    return nullptr;
  }
}

//! Give GenericIon a process manager: Geant4 creates ions (reaction
//! residues) only then. A Geant4 run manager would normally do this.
void ready_generic_ion()
{
  G4ParticleDefinition* gi = G4GenericIon::GenericIon();
  if (!gi->GetProcessManager())
    gi->SetProcessManager(new G4ProcessManager(gi));
}

//! INCL++ interface of the calling thread. Geant4 is initialized in a
//! separate master thread, so every OpenMC thread is set up as a Geant4
//! worker thread; workers create ions (reaction residues) under a lock.
G4INCLXXInterface* thread_interface()
{
  if (!thread_incl) {
    G4Threading::G4SetThreadId(next_worker++);
    const_cast<G4PDefManager&>(G4ParticleDefinition::GetSubInstanceManager())
      .NewSubInstances();
    G4ParticleTable::GetParticleTable()->WorkerG4ParticleTable();
    G4IonTable::GetIonTable()->WorkerG4IonTable();
    ready_generic_ion();
    // The de-excitation model is registered as "PRECO", where INCL++ finds
    // it. Its evaporation channels are created here, before INCL++ sets its
    // own level density in the fission channel, so that the change of
    // channels at initialization of the handler does not undo it.
    auto* preco = new G4PreCompoundModel();
    auto* evap = dynamic_cast<G4Evaporation*>(
      preco->GetExcitationHandler()->GetEvaporation());
    if (evap) {
      switch (deexcitation_type()) {
      case fGEM:
        evap->SetGEMChannel();
        if (settings::incl_deexcitation == "gem")
          use_gem_channels(evap);
        break;
      case fGEMVI:
        evap->SetGEMVIChannel();
        break;
      case fEvaporation:
        evap->SetDefaultChannel();
        break;
      default:
        evap->SetCombinedChannel();
      }
    }
    // Never deleted: Geant4 objects must outlive the thread-local data
    // that Geant4 itself destroys at thread exit
    thread_incl = new G4INCLXXInterface(preco);
  }
  return thread_incl;
}

double g4_inelastic_xs(ParticleType type, double E, int Z, int A)
{
  static G4ComponentGGHadronNucleusXsc hadron;
  static G4ComponentGGNuclNuclXsc nucleus;
  const G4ParticleDefinition* def = g4_definition(type);
  double E_MeV = E * 1.0e-6 * MeV;
  double xs =
    (type == ParticleType::neutron() || type == ParticleType::proton())
      ? hadron.GetInelasticElementCrossSection(def, E_MeV, Z, A)
      : nucleus.GetInelasticElementCrossSection(def, E_MeV, Z, A);
  return xs / barn;
}

//! OpenMC particle type of a reaction product, or C_NONE if the product is
//! not transported
bool openmc_type(const G4ParticleDefinition* def, ParticleType& type)
{
  switch (def->GetPDGEncoding()) {
  case 2112:
    type = ParticleType::neutron();
    return true;
  case 2212:
    type = ParticleType::proton();
    return true;
  case 1000010020:
    type = ParticleType::deuteron();
    return true;
  case 1000010030:
    type = ParticleType::triton();
    return true;
  case 1000020030:
    type = ParticleType::helion();
    return true;
  case 1000020040:
    type = ParticleType::alpha();
    return true;
  case 22:
    type = ParticleType::photon();
    return settings::photon_transport;
  default:
    return false;
  }
}

#endif

} // namespace

bool incl_available()
{
#ifdef OPENMC_INCL_ENABLED
  return true;
#else
  return false;
#endif
}

double incl_neutron_energy()
{
  return neutron_threshold;
}

void incl_initialize()
{
  if (!settings::incl)
    return;
#ifndef OPENMC_INCL_ENABLED
  fatal_error("INCL++ reactions were requested, but OpenMC was built "
              "without INCL support (OPENMC_USE_INCL).");
#else
  // Energy above which neutrons react through INCL++: neutron data are not
  // used beyond their range
  int neutron = ParticleType::neutron().transport_index();
  double e_neutron = settings::incl_neutron_energy > 0.0
                       ? settings::incl_neutron_energy
                       : settings::incl_energy;
  neutron_threshold = std::min(e_neutron, data::energy_max[neutron]);

  // Geant4 master initialization in its own thread, which ends afterwards:
  // particle definitions and the inelastic cross section tables
  std::thread g4_master([] {
    G4BosonConstructor().ConstructParticle();
    G4LeptonConstructor().ConstructParticle();
    G4MesonConstructor().ConstructParticle();
    G4BaryonConstructor().ConstructParticle();
    G4IonConstructor().ConstructParticle();
    G4ShortLivedConstructor().ConstructParticle();
    ready_generic_ion();
    G4ParticleTable::GetParticleTable()->SetReadiness();
    G4IonTable::GetIonTable()->InitializeLightIons();
    G4HadronicParameters::Instance()->SetVerboseLevel(0);
    // Parameters of the de-excitation can only be changed by the master
    // thread before initialization; the worker handlers read them
    auto* deex = G4NuclearLevelData::GetInstance()->GetParameters();
    deex->SetDeexChannelsType(deexcitation_type());
    if (settings::incl_level_density > 0.0)
      deex->SetLevelDensity(settings::incl_level_density / MeV);
    build_xs_tables();
  });
  g4_master.join();

  residue_results.clear();
  residue_realizations = 0;
  for (auto* m : all_thread_residues)
    m->clear();

  write_message(5,
    "Nuclear reactions of n, p, d, t, 3He and alpha with INCL++ (Geant4 "
    "{}.{}.{}) above {:.4g} MeV (neutrons above {:.4g} MeV), de-excitation "
    "with {} evaporation channels",
    G4VERSION_NUMBER / 100, (G4VERSION_NUMBER / 10) % 10, G4VERSION_NUMBER % 10,
    settings::incl_energy * 1e-6, neutron_threshold * 1e-6,
    settings::incl_deexcitation);
#endif
}

#ifdef OPENMC_INCL_ENABLED
namespace {

//! Inelastic cross section tables of the nuclides in each material
void build_xs_tables()
{
  log_e_min = std::log(XS_E_MIN);
  dlog_e = std::log(XS_E_MAX / XS_E_MIN) / (XS_N - 1);
  std::map<std::tuple<int, int, int>, int> table_index;
  material_targets.clear();
  material_targets.resize(model::materials.size());
  for (int m = 0; m < model::materials.size(); ++m) {
    const auto& mat = *model::materials[m];
    for (int j = 0; j < mat.nuclide_.size(); ++j) {
      const auto& nuc = *data::nuclides[mat.nuclide_[j]];
      if (nuc.Z_ < 1 || nuc.A_ < 1) {
        warning(fmt::format("INCL++ reactions are not sampled for {}: "
                            "elemental data have no mass number.",
          nuc.name_));
        continue;
      }
      Target t {nuc.Z_, nuc.A_, mat.atom_density_(j), {}};
      t.table.fill(-1);
      for (auto type : INCL_TYPES) {
        auto key = std::make_tuple(type.pdg_number(), nuc.Z_, nuc.A_);
        auto it = table_index.find(key);
        if (it == table_index.end()) {
          vector<double> xs(XS_N);
          for (int i = 0; i < XS_N; ++i) {
            xs[i] = g4_inelastic_xs(
              type, std::exp(log_e_min + i * dlog_e), nuc.Z_, nuc.A_);
          }
          xs_tables.push_back(std::move(xs));
          it = table_index.emplace(key, xs_tables.size() - 1).first;
        }
        t.table[type.transport_index()] = it->second;
      }
      material_targets[m].push_back(t);
    }
  }
}

} // namespace
#endif

double incl_macro_xs(
  int i_material, ParticleType type, double E, double density_mult)
{
  int ti = type.transport_index();
  double xs = 0.0;
  for (const auto& t : material_targets[i_material]) {
    if (t.table[ti] >= 0)
      xs += t.density * table_xs(t.table[ti], E);
  }
  return xs * density_mult;
}

void incl_sample(Particle& p, double wgt)
{
#ifdef OPENMC_INCL_ENABLED
  const auto& targets = material_targets[p.material()];
  int ti = p.type().transport_index();
  double E = p.E();
  uint64_t* seed = p.current_seed();

  // Select the target nuclide
  double total = 0.0;
  for (const auto& t : targets) {
    if (t.table[ti] >= 0)
      total += t.density * table_xs(t.table[ti], E);
  }
  if (total <= 0.0)
    return;
  double cutoff = prn(seed) * total;
  const Target* target = &targets.back();
  double prob = 0.0;
  for (const auto& t : targets) {
    if (t.table[ti] < 0)
      continue;
    prob += t.density * table_xs(t.table[ti], E);
    if (cutoff < prob) {
      target = &t;
      break;
    }
  }

  // Seed the Geant4 random number engine of this thread from the particle's
  // random number stream, so that results are reproducible and threads are
  // independent
  G4Random::setTheSeed(static_cast<long>(prn(seed) * 2147483646.0) + 1);

  // Run the cascade and de-excitation
  // Geant4 hadronic models return the final state in the projectile frame
  // (projectile along +z, see G4HadProjectile); directions are rotated back
  // to the lab frame with rotateUz, as G4HadronicProcess does
  const auto& u = p.u();
  const G4ThreeVector u_lab(u.x, u.y, u.z);
  G4DynamicParticle dp(g4_definition(p.type()), u_lab, E * 1.0e-6 * MeV);
  G4HadProjectile projectile(dp);
  G4Nucleus nucleus(target->A, target->Z);
  G4HadFinalState* fs = thread_interface()->ApplyYourself(projectile, nucleus);

  // The projectile may come out unchanged (no reaction in the cascade)
  if (fs->GetStatusChange() == isAlive) {
    G4ThreeVector d = fs->GetMomentumChange();
    d.rotateUz(u_lab);
    p.create_secondary(wgt, {d.x(), d.y(), d.z()},
      fs->GetEnergyChange() / MeV * 1.0e6, p.type());
  }

  // Count the reactions (Z = A = 0) that were not transparent
  if (settings::incl_residues &&
      (fs->GetStatusChange() != isAlive || fs->GetNumberOfSecondaries() > 0))
    score_residue(p.material(), 0, 0, 0.0, wgt);

  // Bank the light reaction products and score the production of nuclei
  // (residual nuclei, fragments and light ions, excluding neutrons)
  for (int k = 0; k < static_cast<int>(fs->GetNumberOfSecondaries()); ++k) {
    G4DynamicParticle* s = fs->GetSecondary(k)->GetParticle();
    if (settings::incl_residues) {
      const G4ParticleDefinition* def = s->GetDefinition();
      int Z = def->GetAtomicNumber();
      if (Z >= 1) {
        const auto* ion = dynamic_cast<const G4Ions*>(def);
        double E_exc = ion ? ion->GetExcitationEnergy() / eV : 0.0;
        score_residue(p.material(), Z, def->GetAtomicMass(), E_exc, wgt);
      }
    }
    ParticleType type;
    double E_out = s->GetKineticEnergy() / MeV * 1.0e6;
    if (openmc_type(s->GetDefinition(), type) && E_out > 0.0) {
      G4ThreeVector d = s->GetMomentumDirection();
      d.rotateUz(u_lab);
      p.create_secondary(wgt, {d.x(), d.y(), d.z()}, E_out, type);
    }
    delete s;
  }
  fs->Clear();
#else
  fatal_error("OpenMC was built without INCL support (OPENMC_USE_INCL).");
#endif
}

void incl_accumulate_residues()
{
  if (!settings::incl || !settings::incl_residues)
    return;
  if (simulation::current_batch <= settings::n_inactive) {
    for (auto* m : all_thread_residues)
      m->clear();
    return;
  }

  // Production per unit source weight in this batch
  ResidueMap batch;
  for (auto* m : all_thread_residues) {
    for (const auto& [key, w] : *m)
      batch[key] += w;
    m->clear();
  }
  // Nuclides missing from this batch were scored zero
  for (const auto& [key, w] : batch)
    residue_results.try_emplace(key, std::array<double, 2> {0.0, 0.0});
  for (auto& [key, r] : residue_results) {
    auto it = batch.find(key);
    double x = it == batch.end() ? 0.0 : it->second / simulation::total_weight;
    r[0] += x;
    r[1] += x * x;
  }
  ++residue_realizations;
}

void incl_write_residues()
{
  if (!settings::incl || !settings::incl_residues || !mpi::master)
    return;
  if (mpi::n_procs > 1) {
    warning("Residual nuclide production is only scored on the master "
            "process with MPI.");
  }

  std::string filename = settings::path_output + "residues.h5";
  hid_t file = file_open(filename, 'w');
  write_attribute(file, "filetype", "residues");
  write_attribute(file, "n_realizations", residue_realizations);
  write_attribute(file, "deexcitation", settings::incl_deexcitation.c_str());
  write_attribute(file, "incl_energy", settings::incl_energy);

  int n = residue_realizations;
  auto mean_std = [n](const std::array<double, 2>& r) {
    double mu = r[0] / n;
    double sd =
      n > 1 ? std::sqrt(std::max(0.0, r[1] / n - mu * mu) / (n - 1)) : 0.0;
    return std::array<double, 2> {mu, sd};
  };
  for (int m = 0; m < model::materials.size(); ++m) {
    vector<int> Z, A;
    vector<double> E_exc, mean, std_dev;
    vector<double> reactions {0.0, 0.0};
    for (const auto& [key, r] : residue_results) {
      const auto& [i_mat, z, a, e] = key;
      if (i_mat != m)
        continue;
      auto [mu, sd] = mean_std(r);
      if (z == 0) {
        reactions = {mu, sd};
        continue;
      }
      Z.push_back(z);
      A.push_back(a);
      E_exc.push_back(static_cast<double>(e));
      mean.push_back(mu);
      std_dev.push_back(sd);
    }
    if (Z.empty())
      continue;
    hid_t group =
      create_group(file, fmt::format("material {}", model::materials[m]->id()));
    write_dataset(group, "reactions", reactions);
    write_dataset(group, "Z", Z);
    write_dataset(group, "A", A);
    write_dataset(group, "excitation_energy", E_exc);
    write_dataset(group, "mean", mean);
    write_dataset(group, "std_dev", std_dev);
    close_group(group);
  }
  file_close(file);
  write_message(5,
    "Residual nuclide production per source particle written to {}", filename);
}

} // namespace openmc
