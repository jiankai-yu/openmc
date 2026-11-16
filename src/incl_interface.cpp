#include "openmc/incl_interface.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <map>
#include <thread>
#include <tuple>

#include <fmt/core.h>

#include "openmc/charged_reactions.h"
#include "openmc/constants.h"
#include "openmc/cross_sections.h"
#include "openmc/hdf5_interface.h"
#include "openmc/xml_interface.h"
#include "openmc/csda.h"
#include "openmc/error.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/nuclide.h"
#include "openmc/particle.h"
#include "openmc/random_lcg.h"
#include "openmc/settings.h"
#include "openmc/vector.h"

#ifdef OPENMC_INCL_ENABLED
#include "G4Alpha.hh"
#include "G4BaryonConstructor.hh"
#include "G4BosonConstructor.hh"
#include "G4ComponentGGHadronNucleusXsc.hh"
#include "G4ComponentGGNuclNuclXsc.hh"
#include "G4Deuteron.hh"
#include "G4DynamicParticle.hh"
#include "G4GenericIon.hh"
#include "G4HadFinalState.hh"
#include "G4HadProjectile.hh"
#include "G4HadronicParameters.hh"
#include "G4He3.hh"
#include "G4INCLXXInterface.hh"
#include "G4IonConstructor.hh"
#include "G4IonTable.hh"
#include "G4LeptonConstructor.hh"
#include "G4MesonConstructor.hh"
#include "G4Neutron.hh"
#include "G4Nucleus.hh"
#include "G4ParticleTable.hh"
#include "G4ProcessManager.hh"
#include "G4Proton.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4Triton.hh"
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
  //! No nuclear reaction data for this particle type (heavy charged
  //! particles only)
  std::array<bool, N_TRANSPORT_TYPES> no_data;
};

//! Whether a nuclide has no nuclear reaction data for a heavy charged
//! particle type
bool charged_data_missing(ParticleType type, int i_nuclide)
{
  if (!type.is_heavy_charged())
    return false;
  const auto& index = data::charged_nuclide_index;
  int t = csda_index(type);
  if (t >= static_cast<int>(index.size()) ||
      i_nuclide >= static_cast<int>(index[t].size()))
    return true;
  return index[t][i_nuclide] == C_NONE;
}

vector<vector<Target>> material_targets; //!< Targets of each material
vector<vector<double>> xs_tables;        //!< Inelastic cross sections [b]
double log_e_min;
double dlog_e;
double neutron_threshold {INFTY};

//! Inelastic cross section of a target [b], interpolated in log(E)
//! Paths of the charged-particle libraries of settings::incl_xs_library,
//! by particle type and nuclide name
std::map<std::pair<Library::Type, std::string>, std::string> xs_library;
int n_library_tables {0}; //!< Tables taken from the library

Library::Type charged_library_type(ParticleType type)
{
  if (type == ParticleType::proton())
    return Library::Type::proton;
  if (type == ParticleType::deuteron())
    return Library::Type::deuteron;
  if (type == ParticleType::triton())
    return Library::Type::triton;
  if (type == ParticleType::helion())
    return Library::Type::helion;
  return Library::Type::alpha;
}

//! Read the library list of settings::incl_xs_library
void read_xs_library()
{
  xs_library.clear();
  if (settings::incl_xs_library.empty())
    return;
  std::filesystem::path filename {settings::incl_xs_library};
  pugi::xml_document doc;
  if (!doc.load_file(filename.c_str())) {
    fatal_error(fmt::format(
      "Could not read the INCL++ cross section library {}.", filename.string()));
  }
  auto root = doc.document_element();
  std::string directory = check_for_node(root, "directory")
                            ? get_node_value(root, "directory")
                            : filename.parent_path().string();
  for (const auto& node : root.children("library")) {
    Library lib(node, directory);
    for (const auto& m : lib.materials_)
      xs_library[{lib.type_, m}] = lib.path_;
  }
}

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
    // Never deleted: Geant4 objects must outlive the thread-local data
    // that Geant4 itself destroys at thread exit
    thread_incl = new G4INCLXXInterface();
  }
  return thread_incl;
}

//! Deuteron-nucleus total reaction cross section [b] of Minomo, Washiyama
//! and Ogata, J. Nucl. Sci. Technol. 54, 127 (2017), Eqs. (3)-(7) and
//! Table 1, fitted to CDCC calculations for 10 MeV <= E <= 1 GeV and targets
//! from C-12 (PHITS icrdm = 1)
//
//! \param E_MeV Deuteron kinetic energy [MeV]
//! \param Z Target atomic number
//! \param A Target mass number
double mwo_deuteron_xs(double E_MeV, int Z, int A)
{
  auto f = [E_MeV](double p1, double p2, double p3) {
    return p1 / (1.0 + p2 * std::exp(-E_MeV / p3));
  };
  double R_d = f(0.306, -0.923, 590.0);    // [fm]
  double R_A = f(1.33, -0.112, 248.0);     // [fm]
  double delta = f(0.00204, -0.788, 453.0); // [fm]
  double r = R_d + R_A * std::cbrt(static_cast<double>(A)) + delta * A;
  double coulomb = std::exp(-0.272 * Z / E_MeV);
  return PI * r * r * coulomb * 0.01; // fm^2 -> b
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
  if (!settings::incl && !settings::incl_missing_data)
    return;
#ifndef OPENMC_INCL_ENABLED
  fatal_error("INCL++ reactions were requested, but OpenMC was built "
              "without INCL support (OPENMC_USE_INCL).");
#else
  // Energy above which neutrons react through INCL++: neutron data are not
  // used beyond their range
  int neutron = ParticleType::neutron().transport_index();
  if (settings::incl) {
    neutron_threshold =
      std::min(settings::incl_energy, data::energy_max[neutron]);
  }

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
    build_xs_tables();
  });
  g4_master.join();

  if (settings::incl) {
    write_message(5,
      "Nuclear reactions of n, p, d, t, 3He and alpha with INCL++ (Geant4 "
      "{}.{}.{}) above {:.4g} MeV (neutrons above {:.4g} MeV)",
      G4VERSION_NUMBER / 100, (G4VERSION_NUMBER / 10) % 10,
      G4VERSION_NUMBER % 10, settings::incl_energy * 1e-6,
      neutron_threshold * 1e-6);
  }
  if (!settings::incl_xs_library.empty()) {
    write_message(5,
      "INCL++ reaction cross sections from {} for {} particle-nuclide pairs "
      "(models elsewhere)",
      settings::incl_xs_library, n_library_tables);
  }
  if (settings::incl_deuteron_xs == "mwo") {
    write_message(5, "Deuteron reaction cross sections for INCL++: Minomo, "
                     "Washiyama and Ogata (2017) for A >= 12");
  }
  if (settings::incl_missing_data) {
    write_message(5,
      "Nuclear reactions of p, d, t, 3He and alpha with nuclides without "
      "reaction data: INCL++ (Geant4 {}.{}.{}) above {:.4g} MeV",
      G4VERSION_NUMBER / 100, (G4VERSION_NUMBER / 10) % 10,
      G4VERSION_NUMBER % 10, XS_E_MIN * 1e-6);
  }
#endif
}

#ifdef OPENMC_INCL_ENABLED
namespace {

//! Inelastic cross section tables of the nuclides in each material
//! Value of a cross section tabulated on the INCL++ grid at energy E [eV]
double table_value(const vector<double>& t, double E)
{
  double x = (std::log(E) - log_e_min) / dlog_e;
  x = std::clamp(x, 0.0, static_cast<double>(XS_N - 1));
  int i = std::min(static_cast<int>(x), XS_N - 2);
  double f = x - i;
  return (1.0 - f) * t[i] + f * t[i + 1];
}

void build_xs_tables()
{
  read_xs_library();
  n_library_tables = 0;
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
      Target t {nuc.Z_, nuc.A_, mat.atom_density_(j), {}, {}};
      t.table.fill(-1);
      t.no_data.fill(false);
      for (auto type : INCL_TYPES) {
        t.no_data[type.transport_index()] =
          charged_data_missing(type, mat.nuclide_[j]);
      }
      for (auto type : INCL_TYPES) {
        auto key = std::make_tuple(type.pdg_number(), nuc.Z_, nuc.A_);
        auto it = table_index.find(key);
        if (it == table_index.end()) {
          vector<double> xs(XS_N);
          for (int i = 0; i < XS_N; ++i) {
            xs[i] = g4_inelastic_xs(
              type, std::exp(log_e_min + i * dlog_e), nuc.Z_, nuc.A_);
          }
          // MWO deuteron reaction cross sections (A >= 12); below 10 MeV the
          // Geant4 values are scaled to join the formula continuously
          if (type == ParticleType::deuteron() &&
              settings::incl_deuteron_xs == "mwo" && nuc.A_ >= 12) {
            constexpr double E_JOIN {10.0}; // [MeV]
            double g4_join =
              g4_inelastic_xs(type, E_JOIN * 1.0e6, nuc.Z_, nuc.A_);
            double scale = g4_join > 0.0
                             ? mwo_deuteron_xs(E_JOIN, nuc.Z_, nuc.A_) / g4_join
                             : 0.0;
            for (int i = 0; i < XS_N; ++i) {
              double E_MeV = std::exp(log_e_min + i * dlog_e) * 1.0e-6;
              xs[i] = E_MeV >= E_JOIN
                        ? mwo_deuteron_xs(E_MeV, nuc.Z_, nuc.A_)
                        : xs[i] * scale;
            }
          }
          // Nonelastic cross sections of an evaluated library within its
          // energy range; above it the model values are scaled to join it
          auto lib = xs_library.end();
          if (type.is_heavy_charged())
            lib = xs_library.find({charged_library_type(type), nuc.name_});
          if (lib != xs_library.end()) {
            hid_t file = file_open(lib->second, 'r');
            hid_t group = open_group(file, nuc.name_.c_str());
            ChargedNuclide data(group, type);
            close_group(group);
            file_close(file);
            double E_top = data.energy_.back();
            double x_top = data.total(E_top);
            double m_top = table_value(xs, E_top);
            for (int i = 0; i < XS_N; ++i) {
              double E = std::exp(log_e_min + i * dlog_e);
              xs[i] = E <= E_top ? data.total(E)
                                 : (m_top > 0.0 ? xs[i] * x_top / m_top : 0.0);
            }
            ++n_library_tables;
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

double incl_missing_macro_xs(
  int i_material, ParticleType type, double E, double density_mult)
{
  if (E < XS_E_MIN || material_targets.empty())
    return 0.0;
  int ti = type.transport_index();
  double xs = 0.0;
  for (const auto& t : material_targets[i_material]) {
    if (t.no_data[ti] && t.table[ti] >= 0)
      xs += t.density * table_xs(t.table[ti], E);
  }
  return xs * density_mult;
}

void incl_sample(Particle& p, double wgt, bool missing_only)
{
#ifdef OPENMC_INCL_ENABLED
  const auto& targets = material_targets[p.material()];
  int ti = p.type().transport_index();
  double E = p.E();
  uint64_t* seed = p.current_seed();

  // Select the target nuclide (among those without data if missing_only)
  auto eligible = [&](const Target& t) {
    return t.table[ti] >= 0 && (!missing_only || t.no_data[ti]);
  };
  double total = 0.0;
  for (const auto& t : targets) {
    if (eligible(t))
      total += t.density * table_xs(t.table[ti], E);
  }
  if (total <= 0.0)
    return;
  double cutoff = prn(seed) * total;
  const Target* target = nullptr;
  double prob = 0.0;
  for (const auto& t : targets) {
    if (!eligible(t))
      continue;
    target = &t;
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

  // Bank the light reaction products
  for (int k = 0; k < static_cast<int>(fs->GetNumberOfSecondaries()); ++k) {
    G4DynamicParticle* s = fs->GetSecondary(k)->GetParticle();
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

} // namespace openmc
