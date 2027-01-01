/*
** dseams-plumed: the d-SEAMS topological ice score as a PLUMED action.
**
** SPDX-License-Identifier: MIT
*/
#include "colvar/Colvar.h"
#include "config/version.h"
#include "core/ActionRegister.h"
#include "tools/Pbc.h"

#include <bop.hpp>
#include <cage_affiliation.hpp>
#include <cage_enum.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#ifdef SEAMS_HAS_RGSAFEMATH
#include <rgsafemath.h>
#else
#include <cmath>
#endif
#include <topo_fingerprint.hpp>

#include <algorithm>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

//! Feature query for the linked seams-core engine.
//!
//! DSEAMS_CAGES itself never opens a structure file: frames come from the
//! MD engine through PLUMED's own getPosition()/getBox(), and the only file
//! this action reads is a plain-text LIBRARY of topology keys (std::ifstream,
//! not a molecular structure format). seams-core's chemfiles (PDB/GRO/DCD)
//! and readcon-core (.con) readers are therefore unused here, exactly as
//! scripts/generate_nest_source.py notes when it drops that code from the
//! PLUMED-NEST archive.
//!
//! The meson build still links the full seams-core engine (dependencies:
//! [yds_dep] in meson.build), which hands this translation unit the same
//! -DSEAMS_HAS_CHEMFILES / -DSEAMS_HAS_READCON compile_args it built
//! libyodaLib with (subprojects/seams-core/src/meson.build, yds_dep). These
//! two exported C functions let a caller that only has the built
//! libdseams_plumed.so (dlopen + dlsym, no PLUMED process required) ask
//! which readers that linked engine supports, the way a library exposes
//! has_chemfiles()/has_readcon() feature flags. See README.org, Install.
extern "C" {
bool dseams_plumed_has_chemfiles() {
#ifdef SEAMS_HAS_CHEMFILES
  return true;
#else
  return false;
#endif
}

bool dseams_plumed_has_readcon() {
#ifdef SEAMS_HAS_READCON
  return true;
#else
  return false;
#endif
}
}

namespace PLMD {
namespace colvar {

//+PLUMEDOC COLVAR DSEAMS_CAGES
/*
Per-frame topological ice score of d-SEAMS on a group of oxygen atoms.

Builds the mutual and union four-nearest-neighbour graphs, the primitive
six-membered rings and the seeded cage assignment (hexagonal and
double-diamond cages), optionally completed over edge-sharing rings, and
reports molecule counts and the largest connected ice cluster. CHILL+ on
the cutoff graph is reported next to it. The counts are integers with no
derivatives: they serve PRINT, COMMITTOR basins and analysis, not biasing.

Ions are not part of the hydrogen-bond network. With IONS the graph is
built on the oxygens alone and each ion is read against it: the water
within ION_CUTOFF of the ion is its first shell, and the ion counts as in
ice when every shell molecule carries a cage label, in liquid when none
does, and at the front otherwise. That is the brine-rejection observable
of a growing front in an electrolyte (TIP4P/2005 with the Madrid 2019
ions, for instance).

\par Examples

\plumedfile
LOAD FILE=./libdseams_plumed.so
ice: DSEAMS_CAGES ATOMS=1-4096 CUTOFF=3.5 COMPLETE
PRINT ARG=ice.nice,ice.nmax,ice.nic,ice.nih,ice.chillice,ice.chillmax STRIDE=100 FILE=ICE
COMMITTOR ARG=ice.nmax STRIDE=100 BASIN_LL1=0 BASIN_UL1=20 BASIN_LL2=800 BASIN_UL2=100000
brine: DSEAMS_CAGES ATOMS=1-3000 IONS=3001-3060 ION_CUTOFF=3.5 COMPLETE
PRINT ARG=brine.nice,brine.nmax,brine.nionice,brine.nionfront,brine.nionliq STRIDE=500 FILE=BRINE
hyd: DSEAMS_CAGES ATOMS=1-2944 LIBRARY=sI_sII.keys HOPS=3
PRINT ARG=hyd.nnamed,hyd.nclasses STRIDE=500 FILE=HYDRATE
sod: DSEAMS_CAGES ATOMS=1-324 CUTOFF=3.5 SIGNATURE=sodalite
PRINT ARG=sod.ncages STRIDE=100 FILE=SOD
\endplumedfile

*/
//+ENDPLUMEDOC

class DseamsCages : public Colvar {
  double cutoff_ = 3.5;     // Angstrom, cutoff graph for CHILL+ and the fallback
  double candidate_ = 5.5;  // Angstrom, candidate shell for the k-nearest walk
  int k_ = 4;
  double lengthScale_ = 10.0;  // internal length unit -> Angstrom (nm default)
  bool complete_ = false;
  int nOxygen_ = 0;
  int nIon_ = 0;
  int nGuest_ = 0;
  double guestRadius_ = 4.0;
  double ionCutoff_ = 3.5;  // Angstrom, first water shell of an ion
  int hops_ = 3;
  bool haveLibrary_ = false;
  topo::KeyLibrary library_;                 ///< the deepest library, at HOPS
  std::vector<topo::KeyLibrary> libraries_;  ///< every library when several are given
  std::string signatureSpec_;
  std::vector<std::string> names_;

public:
  static void registerKeywords(Keywords &keys);
  explicit DseamsCages(const ActionOptions &);
  void calculate() override;
};

PLUMED_REGISTER_ACTION(DseamsCages, "DSEAMS_CAGES")

namespace {
// Master (2.11) deprecates the three-argument form and asks for a value
// type. 2.9 and 2.10 only declare the three-argument form.
void addCount(Keywords &keys, const char *name, const char *descr) {
#if PLUMED_VERSION_MAJOR > 2 || (PLUMED_VERSION_MAJOR == 2 && PLUMED_VERSION_MINOR >= 11)
  keys.addOutputComponent(name, "default", "scalar", descr);
#else
  keys.addOutputComponent(name, "default", descr);
#endif
}

// Euclidean distance in 3D: certified Blue norm when linked with rgsafemath
// via seams-core, or a standalone scaled norm in the PLUMED-NEST amalgamation.
double distance3(const Vector &d) {
#ifdef SEAMS_HAS_RGSAFEMATH
  const double dv[3] = {d[0], d[1], d[2]};
  return rgsafemath_blue_norm2(dv, 3);
#else
  const double ax = std::fabs(d[0]);
  const double ay = std::fabs(d[1]);
  const double az = std::fabs(d[2]);
  const double scale = std::max(ax, std::max(ay, az));
  if (scale == 0.0) {
    return 0.0;
  }
  const double sx = ax / scale;
  const double sy = ay / scale;
  const double sz = az / scale;
  return scale * std::sqrt(sx * sx + sy * sy + sz * sz);
#endif
}

// Order-independent coordinate sum for cage centroids: exact superaccumulator
// via rgsafemath when available, Neumaier compensated sum in the NEST build.
struct ReproCoordSum {
#ifdef SEAMS_HAS_RGSAFEMATH
  rgsafemath_repro_acc_t acc;
  ReproCoordSum() : acc(rgsafemath_repro_acc_init()) {}
  void add(double x) { rgsafemath_repro_acc_add_slice(&acc, &x, 1); }
  double value() { return rgsafemath_repro_acc_finalize(&acc); }
#else
  double sum = 0.0;
  double comp = 0.0;
  void add(double x) {
    const double t = sum + x;
    comp += (std::fabs(sum) >= std::fabs(x)) ? ((sum - t) + x) : ((x - t) + sum);
    sum = t;
  }
  double value() const { return sum + comp; }
#endif
};
} // namespace

void DseamsCages::registerKeywords(Keywords &keys) {
  Colvar::registerKeywords(keys);
  keys.add("atoms", "ATOMS", "the oxygen atoms of the water molecules");
  keys.add("compulsory", "CUTOFF", "3.5",
           "neighbour cutoff in Angstrom for the CHILL+ graph");
  keys.add("compulsory", "CANDIDATE", "5.5",
           "candidate shell in Angstrom for the four-nearest walk");
  keys.add("compulsory", "K", "4", "neighbours per molecule in the bonded graph");
  keys.add("compulsory", "LENGTH_SCALE", "10.0",
           "factor from the PLUMED length unit to Angstrom (10 for nm)");
  keys.addFlag("COMPLETE", false,
               "fill the last vertex of six-rings whose other vertices carry a label");
  keys.add("atoms", "IONS", "ions read against the water assignment; not part of the graph");
  keys.add("compulsory", "ION_CUTOFF", "3.5",
           "radius in Angstrom of an ion's first water shell");
  addCount(keys, "nice", "molecules in a hexagonal or double-diamond cage");
  addCount(keys, "nmax", "largest connected cluster of cage molecules");
  addCount(keys, "nclus", "number of connected cage clusters");
  addCount(keys, "nic", "molecules in a double-diamond cage only");
  addCount(keys, "nih", "molecules in a hexagonal cage only");
  addCount(keys, "nmixed", "molecules in both cage types");
  addCount(keys, "chillice", "CHILL+ cubic plus hexagonal molecules");
  addCount(keys, "chillmax", "largest CHILL+ bulk-ice cluster");
  addCount(keys, "chillinterfacial", "CHILL+ interfacial molecules");
  addCount(keys, "sixrings", "primitive six-membered rings on the union graph");
  addCount(keys, "nionice", "ions whose first water shell is all cage molecules");
  addCount(keys, "nionfront", "ions with a mixed first shell");
  addCount(keys, "nionliq", "ions with no cage molecule in the first shell");
  keys.add("optional", "LIBRARY",
           "a topology key library (seams fingerprint --emit-library) whose labels name "
           "molecules by their rooted neighbourhood on the mutual graph; several files, "
           "comma separated, built at different hop counts name each molecule by the "
           "deepest that knows it");
  keys.add("compulsory", "HOPS", "3", "bonds from the centre in each local topology key");
  keys.add("optional", "SIGNATURE",
           "ring-size census (4:6,6:8) or named table "
           "(sodalite|alpha|512|51262|51264|51268|sh|sH|hc|ddc); "
           "ncages is the number of closed polyhedra");
  addCount(keys, "nclasses", "distinct local topology classes on the mutual graph");
  addCount(keys, "nnamed", "molecules whose local key the LIBRARY names");
  addCount(keys, "ncages", "closed polyhedra matching SIGNATURE; 0 when SIGNATURE is unset");
  keys.add("atoms", "GUESTS",
           "one atom per guest molecule (methane carbon, THF oxygen, an ion) placed in the "
           "SIGNATURE cages by the periodic centroid of each cage's vertices");
  keys.add("compulsory", "GUEST_RADIUS", "4.0",
           "a guest belongs to the nearest cage centre within this distance (A)");
  addCount(keys, "noccupied", "SIGNATURE cages holding at least one guest");
  addCount(keys, "nmultiple", "SIGNATURE cages holding more than one guest");
  addCount(keys, "nfreeguest", "guests in no SIGNATURE cage");
}

DseamsCages::DseamsCages(const ActionOptions &ao) : PLUMED_COLVAR_INIT(ao) {
  std::vector<AtomNumber> atoms;
  parseAtomList("ATOMS", atoms);
  if (atoms.empty()) {
    error("ATOMS must name at least one oxygen");
  }
  parse("CUTOFF", cutoff_);
  parse("CANDIDATE", candidate_);
  parse("K", k_);
  parse("LENGTH_SCALE", lengthScale_);
  parseFlag("COMPLETE", complete_);
  std::vector<AtomNumber> ions;
  parseAtomList("IONS", ions);
  parse("ION_CUTOFF", ionCutoff_);
  parse("HOPS", hops_);
  std::string libraryPath;
  parse("SIGNATURE", signatureSpec_);
  std::vector<AtomNumber> guests;
  parseAtomList("GUESTS", guests);
  parse("GUEST_RADIUS", guestRadius_);
  if (!guests.empty() && signatureSpec_.empty()) {
    error("GUESTS needs a SIGNATURE to enumerate the cages");
  }
  parse("LIBRARY", libraryPath);
  if (!libraryPath.empty()) {
    std::size_t start = 0;
    while (start <= libraryPath.size()) {
      std::size_t comma = libraryPath.find(',', start);
      if (comma == std::string::npos) {
        comma = libraryPath.size();
      }
      std::string path = libraryPath.substr(start, comma - start);
      start = comma + 1;
      const std::size_t first = path.find_first_not_of(" \t\r");
      if (first == std::string::npos) {
        continue;
      }
      const std::size_t last = path.find_last_not_of(" \t\r");
      path = path.substr(first, last - first + 1);
      std::ifstream in(path);
      if (!in) {
        error("cannot read LIBRARY " + path);
      }
      std::stringstream buf;
      buf << in.rdbuf();
      libraries_.push_back(topo::readLibrary(buf.str()));
    }
    if (libraries_.empty()) {
      error("LIBRARY names no file");
    }
    std::sort(libraries_.begin(), libraries_.end(),
              [](const topo::KeyLibrary &a, const topo::KeyLibrary &b) { return a.hops > b.hops; });
    library_ = libraries_.front();
    haveLibrary_ = true;
    if (library_.hops != hops_) {
      error("the deepest LIBRARY was built at a different HOPS");
    }
    for (std::size_t i = 1; i < libraries_.size(); ++i) {
      if (libraries_[i].hops == libraries_[i - 1].hops) {
        error("two LIBRARY files share a hop count");
      }
      if (libraries_[i].colored != library_.colored) {
        error("LIBRARY files differ in coloring");
      }
    }
  }
  bool nopbc = false;
  parseFlag("NOPBC", nopbc);
  if (nopbc) {
    error("NOPBC is not supported: cage, ion, and guest distances use the periodic box");
  }
  if (!(lengthScale_ > 0.0)) {
    error("LENGTH_SCALE must be positive");
  }
  if (!(cutoff_ > 0.0) || !(candidate_ > 0.0) || !(ionCutoff_ > 0.0) ||
      !(guestRadius_ > 0.0)) {
    error("CUTOFF, CANDIDATE, ION_CUTOFF, and GUEST_RADIUS must be positive");
  }
  if (k_ < 1) {
    error("K must be at least 1");
  }
  if (hops_ < 0) {
    error("HOPS must be non-negative");
  }
  std::set<AtomNumber> used(atoms.begin(), atoms.end());
  if (used.size() != atoms.size()) {
    error("ATOMS contains a repeated atom");
  }
  for (const auto &at : ions) {
    if (!used.insert(at).second) error("IONS overlaps ATOMS");
  }
  for (const auto &at : guests) {
    if (!used.insert(at).second) error("GUESTS overlaps ATOMS or IONS");
  }
  checkRead();
  nOxygen_ = static_cast<int>(atoms.size());
  nIon_ = static_cast<int>(ions.size());
  nGuest_ = static_cast<int>(guests.size());
  // PLUMED reserves the underscore in component names
  names_ = {"nice", "nmax", "nclus", "nic", "nih", "nmixed",
            "chillice", "chillmax", "chillinterfacial", "sixrings",
            "nionice", "nionfront", "nionliq", "nclasses", "nnamed",
            "ncages", "noccupied", "nmultiple", "nfreeguest"};
  for (const auto &n : names_) {
    addComponent(n);
    componentIsNotPeriodic(n);
  }
  atoms.insert(atoms.end(), ions.begin(), ions.end());
  atoms.insert(atoms.end(), guests.begin(), guests.end());
  requestAtoms(atoms);
  log.printf("  %d oxygens, cutoff %.3f A, k=%d within %.3f A, completion %s\n",
             nOxygen_, cutoff_, k_, candidate_, complete_ ? "on" : "off");
  if (nIon_ > 0) {
    log.printf("  %d ions read against the assignment, first shell %.3f A\n", nIon_,
               ionCutoff_);
  }
  if (nGuest_ > 0) {
    log.printf("  %d guests placed in the %s cages within %.3f A of a centre\n", nGuest_,
               signatureSpec_.c_str(), guestRadius_);
  }
  if (haveLibrary_) {
    for (const auto &lib : libraries_) {
      log.printf("  key library with %zu keys (%s, %d hops)\n", lib.labelOf.size(),
                 lib.method.c_str(), lib.hops);
    }
  }
  log.printf("  counts carry no derivatives; use them for PRINT, COMMITTOR and analysis\n");
  log.printf("  linked engine readers: chemfiles=%s readcon=%s (unused: frames come from "
             "this MD engine, not a structure file)\n",
             dseams_plumed_has_chemfiles() ? "yes" : "no",
             dseams_plumed_has_readcon() ? "yes" : "no");
}

namespace {

int findRoot(std::vector<int> &parent, int a) {
  while (parent[static_cast<std::size_t>(a)] != a) {
    parent[static_cast<std::size_t>(a)] =
        parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(a)])];
    a = parent[static_cast<std::size_t>(a)];
  }
  return a;
}

// Largest connected component and component count of the flagged atoms
// over the index graph (rows lead with the atom itself)
void clusterFlags(const std::vector<char> &flag,
                  const std::vector<std::vector<int>> &idx, int &nMax,
                  int &nClus) {
  const int n = static_cast<int>(flag.size());
  std::vector<int> parent(static_cast<std::size_t>(n));
  std::vector<int> sz(static_cast<std::size_t>(n), 1);
  for (int i = 0; i < n; i++) {
    parent[static_cast<std::size_t>(i)] = i;
  }
  for (int i = 0; i < n; i++) {
    if (!flag[static_cast<std::size_t>(i)] || static_cast<int>(idx.size()) <= i) {
      continue;
    }
    for (std::size_t m = 1; m < idx[static_cast<std::size_t>(i)].size(); m++) {
      const int j = idx[static_cast<std::size_t>(i)][m];
      if (j > i && j < n && flag[static_cast<std::size_t>(j)]) {
        int a = findRoot(parent, i);
        int b = findRoot(parent, j);
        if (a != b) {
          if (sz[static_cast<std::size_t>(a)] < sz[static_cast<std::size_t>(b)]) {
            std::swap(a, b);
          }
          parent[static_cast<std::size_t>(b)] = a;
          sz[static_cast<std::size_t>(a)] += sz[static_cast<std::size_t>(b)];
        }
      }
    }
  }
  nMax = 0;
  nClus = 0;
  for (int i = 0; i < n; i++) {
    if (flag[static_cast<std::size_t>(i)] && findRoot(parent, i) == i) {
      ++nClus;
      nMax = std::max(nMax, sz[static_cast<std::size_t>(i)]);
    }
  }
}

} // namespace

void DseamsCages::calculate() {
  const int nop = nOxygen_;
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  cloud.nop = nop;
  cloud.currentFrame = getStep();
  cloud.pts.resize(static_cast<std::size_t>(nop));
  cloud.idIndexMap.reserve(static_cast<std::size_t>(nop));
  for (int i = 0; i < nop; i++) {
    const Vector p = getPosition(i);
    auto &pt = cloud.pts[static_cast<std::size_t>(i)];
    pt.type = 1;
    pt.atomID = i + 1;
    pt.molID = i + 1;
    pt.x = p[0] * lengthScale_;
    pt.y = p[1] * lengthScale_;
    pt.z = p[2] * lengthScale_;
    cloud.idIndexMap[i + 1] = i;
  }
  // PLUMED keeps a along x and b in the xy plane, the LAMMPS convention:
  // edges lx, ly, lz and tilts xy, xz, yz. The engine stores a tilted cell
  // as the bound spans of a LAMMPS dump, which are wider than the edges by
  // the tilts, so its own conversion fills the box.
  const Tensor box = getBox();
  const double lx = box(0, 0) * lengthScale_;
  const double ly = box(1, 1) * lengthScale_;
  const double lz = box(2, 2) * lengthScale_;
  const double xy = box(1, 0) * lengthScale_;
  const double xz = box(2, 0) * lengthScale_;
  const double yz = box(2, 1) * lengthScale_;
  if (box(0, 1) != 0.0 || box(0, 2) != 0.0 || box(1, 2) != 0.0) {
    error("DSEAMS_CAGES needs a reduced cell (a along x, b in the xy plane)");
  }
  if (!nneigh::setBoxFromLammpsEdges(cloud.box, cloud.boxLow, 0.0, 0.0, 0.0, lx,
                                     ly, lz, xy, xz, yz)) {
    error("the periodic box has a non-positive edge");
  }

  // CHILL+ on the cutoff graph
  auto cutRows = nneigh::neighListO(cutoff_, cloud, 1);
  auto idxC = nneigh::neighbourListByIndex(cloud, cutRows);
  chill::getCorrelPlus(cloud, cutRows, false);
  chill::getIceTypePlusNoPrint(cloud, cutRows, false);
  std::vector<char> chillIce(static_cast<std::size_t>(nop), 0);
  int chillN = 0;
  int chillInterfacial = 0;
  for (int i = 0; i < nop; i++) {
    switch (cloud.pts[static_cast<std::size_t>(i)].iceType) {
    case molSys::atom_state_type::cubic:
    case molSys::atom_state_type::reCubic:
    case molSys::atom_state_type::hexagonal:
    case molSys::atom_state_type::reHex:
      chillIce[static_cast<std::size_t>(i)] = 1;
      ++chillN;
      break;
    case molSys::atom_state_type::interfacial:
      ++chillInterfacial;
      break;
    default:
      break;
    }
  }
  int chillMax = 0;
  int chillClus = 0;
  clusterFlags(chillIce, idxC, chillMax, chillClus);

  // Seeded cage assignment on the four-nearest graphs
  auto graphs = nneigh::kNearestNeighbourPair(cloud, k_, candidate_, 1);
  auto idxS = nneigh::neighbourListByIndex(cloud, graphs.first);
  auto idxU = nneigh::neighbourListByIndex(cloud, graphs.second);
  std::vector<std::vector<int>> sixS;
  std::vector<std::vector<int>> sixU;
  for (auto &r : primitive::ringNetwork(idxS, 6)) {
    if (r.size() == 6) {
      sixS.push_back(std::move(r));
    }
  }
  for (auto &r : primitive::ringNetwork(idxU, 6)) {
    if (r.size() == 6) {
      sixU.push_back(std::move(r));
    }
  }
  const auto seeded =
      ring::seededCageAffiliation(sixS, idxS, sixU, idxU, complete_);
  int ih = 0;
  int ic = 0;
  int mixed = 0;
  std::vector<char> ice(static_cast<std::size_t>(nop), 0);
  for (int i = 0; i < nop; i++) {
    const bool h = seeded.hc[static_cast<std::size_t>(i)];
    const bool d = seeded.ddc[static_cast<std::size_t>(i)];
    if (h && d) {
      ++mixed;
    } else if (h) {
      ++ih;
    } else if (d) {
      ++ic;
    }
    ice[static_cast<std::size_t>(i)] = (h || d) ? 1 : 0;
  }
  int nMax = 0;
  int nClus = 0;
  clusterFlags(ice, idxU, nMax, nClus);

  // Ions against the assignment: the water within ionCutoff_ is the first
  // shell; all labelled is in ice, none labelled is liquid, else front
  int ionIce = 0;
  int ionFront = 0;
  int ionLiq = 0;
  const double shellRadius = ionCutoff_ / lengthScale_;
  for (int a = 0; a < nIon_; a++) {
    const Vector ionPos = getPosition(nop + a);
    int inShell = 0;
    int labelled = 0;
    for (int i = 0; i < nop; i++) {
      const Vector d = pbcDistance(getPosition(i), ionPos);
      if (distance3(d) <= shellRadius) {
        ++inShell;
        labelled += ice[static_cast<std::size_t>(i)] ? 1 : 0;
      }
    }
    if (inShell > 0 && labelled == inShell) {
      ++ionIce;
    } else if (labelled > 0) {
      ++ionFront;
    } else {
      ++ionLiq;
    }
  }

  getPntrToComponent("nice")->set(ih + ic + mixed);
  getPntrToComponent("nmax")->set(nMax);
  getPntrToComponent("nclus")->set(nClus);
  getPntrToComponent("nic")->set(ic);
  getPntrToComponent("nih")->set(ih);
  getPntrToComponent("nmixed")->set(mixed);
  getPntrToComponent("chillice")->set(chillN);
  getPntrToComponent("chillmax")->set(chillMax);
  getPntrToComponent("chillinterfacial")->set(chillInterfacial);
  getPntrToComponent("sixrings")->set(static_cast<double>(sixU.size()));
  getPntrToComponent("nionice")->set(ionIce);
  getPntrToComponent("nionfront")->set(ionFront);
  getPntrToComponent("nionliq")->set(ionLiq);

  // Local topology keys on the mutual graph, and the library that names them.
  // The ring census is not needed here, so it stops at three-rings.
  const auto fp = topo::fingerprint(idxS, hops_, 3);
  getPntrToComponent("nclasses")->set(static_cast<double>(fp.classes.size()));
  int named = 0;
  if (haveLibrary_ && fp.method == library_.method) {
    named = libraries_.size() == 1 ? topo::matchLibrary(fp, library_).matched
                                   : topo::matchLibraries(idxS, libraries_, 3).matched;
  }
  getPntrToComponent("nnamed")->set(named);

  double nSig = 0.0;
  double nOccupied = 0.0;
  double nMultiple = 0.0;
  double nFreeGuest = 0.0;
  if (!signatureSpec_.empty()) {
    const auto sig = cage::Signature::parse(signatureSpec_);
    const int depth = std::max(sig.maxRingSize(), 3);
    const auto rings = primitive::ringNetwork(idxU, depth);
    const auto found = cage::findBySignature(rings, idxU, sig);
    nSig = static_cast<double>(found.size());
    if (nGuest_ > 0) {
      // the centre of a cage is the periodic centroid of its vertices,
      // every vertex unwrapped to its minimum image about the first
      std::vector<Vector> centres;
      centres.reserve(found.size());
      for (const auto &c : found) {
        if (c.vertices.empty()) {
          error("SIGNATURE cage has no vertices");
        }
        const Vector first = getPosition(c.vertices.front());
        ReproCoordSum ax;
        ReproCoordSum ay;
        ReproCoordSum az;
        for (const int v : c.vertices) {
          const Vector d = pbcDistance(first, getPosition(v));
          ax.add(d[0]);
          ay.add(d[1]);
          az.add(d[2]);
        }
        const double invN = 1.0 / static_cast<double>(c.vertices.size());
        centres.push_back(
            first + Vector(ax.value() * invN, ay.value() * invN, az.value() * invN));
      }
      const double guestCutoff = guestRadius_ / lengthScale_;
      std::vector<int> perCage(found.size(), 0);
      for (int g = 0; g < nGuest_; g++) {
        const Vector guest = getPosition(nop + nIon_ + g);
        int best = -1;
        double bestDist = guestCutoff;
        for (std::size_t c = 0; c < centres.size(); c++) {
          const double dist = distance3(pbcDistance(centres[c], guest));
          if (dist <= bestDist) {
            bestDist = dist;
            best = static_cast<int>(c);
          }
        }
        if (best < 0) {
          nFreeGuest += 1.0;
        } else {
          perCage[static_cast<std::size_t>(best)] += 1;
        }
      }
      for (const int n : perCage) {
        nOccupied += n > 0 ? 1.0 : 0.0;
        nMultiple += n > 1 ? 1.0 : 0.0;
      }
    }
  }
  getPntrToComponent("ncages")->set(nSig);
  getPntrToComponent("noccupied")->set(nOccupied);
  getPntrToComponent("nmultiple")->set(nMultiple);
  getPntrToComponent("nfreeguest")->set(nFreeGuest);
}

} // namespace colvar
} // namespace PLMD
