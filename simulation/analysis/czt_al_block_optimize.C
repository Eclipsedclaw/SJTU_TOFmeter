// Cut optimisation for the 11 x 11 pixel CZT under the 5 x 5 x 4 cm Al block (2026-12-04; the user: "a thorough
// analysis to see if I can see the muonic X-ray from the aluminum target, use whatever cut necessary"), on the jobs of
// condor/czt_al_block_submit.sh in one folder: cosmic, block, plate, and cosmiclow when it has run.
// Signal (the user's choice): the Al K (346.8 keV) and L (66.15 keV) photo-peak events of the mu- that stop in the block
//   and in Al2. Each cosmic mu- stop there carries its own TOF; it is weighted by the CZT's photo-peak events per stop of
//   its bin (5 mm of the block's depth, 2 x 2 cm of Al2) from the block and plate bands (events whose true energy is
//   within 1 keV (K) or 0.6 keV (L) of the line).
// Background in each line's window:
//   own        the Al stops' other CZT events (the bands' events off the photo-peak), weighted as the signal
//   continuum  the other muons' CZT events without a muonic X-ray of another volume, from side bands that skip the known
//              lines (K 280-336 and 357-420 keV; L 40-61 and 92-110 keV, so lead's K X-rays at 72-88 keV and carbon's
//              75 keV line stay out), times the window's share of that continuum among all triggered muons (its shape)
//   lines      the other muons' CZT events with a muonic X-ray of another volume, counted in the window itself, by where
//              the muon stopped: Al3 and the other frame plates (Al X-rays, shown apart as the user chose), the TOF bars
//              (carbon), lead, elsewhere
//   chance     the CZT alone (room and muons: <dir>/analysis/czt_al_block.root of analysis/czt_al_block.C) x the
//              selection's rate x 2 x window
// The TOF as measured (the model of analysis/muonic_xray_stack_skim.C at sigmaTofNs: each bar's energy with tofFwhmE, a
// bar hit above 0.2 MeV of it, each station's time that of its earliest hit bar with sigmaTofNs / sqrt(2), across the
// bars the centre of its largest bar, along it that bar's point with vEff x the station's sigma; the trigger: both
// stations within 20 ns) in replicas: repBkg per background muon, repSig per signal stop, repTag per muon of the
// selection-rate sample, so that each muon passes a selection with a probability (the background's tails come from many
// draws, not from one). The CZT's resolution (sigma1MeV x sqrt(E / MeV)) enters through each event's probability to fall
// in a window. The CZT event: the hits from threshold up within +-window of the middle TOF (true time; the stop for the
// bands), summed over pixels.
// Cuts: tkin (lo, hi), the TOF's delay on light speed over the measured path (lo), midE (lo, hi), topE (lo, hi), the
//   track at the block's centre plane z = 35.5 cm (max(|x|, |y|), hi), the zenith angle (hi); the CZT event's pixels
//   (npix, hi) and whether it may touch the crystal's outer ring; each line's window (+-w sigma). All measurable with
//   the real setup (top and middle TOF, the CZT's pixels); no bottom station, no truth.
// Objective: the combined counting significance of the two lines after `days`, Z = sqrt(Z_K^2 + Z_L^2), Z_l = sqrt(2((S + B)
//   ln(1 + S / B) - S)). Coordinate descent (each cut in turn on its grid, the others fixed, until nothing changes) from
//   three starts: the trigger alone, czt.cuts (its TOF cuts at the block) and the slow tag of czt_al_block.C. Each step
//   keeps every line's muon background on at least minEff simulated events (effective: (sum a)^2 / sum a^2), so that the
//   search does not run into corners where the simulation has no background left. Cross-validation as
//   analysis/cut_profile_optimize.C: the same search on the even and on the odd cosmic jobs from the best optimum, each
//   scored on the other half; the consensus takes for each cut the looser of the two halves' choices.
// The cosmiclow band (lowDir, default <dir>/cosmiclow if there): its muons of 0.4-1.3 GeV join the cosmic band's muons
//   of the same energies, weight 1 / (its live time + the cosmic band's); the cosmic band's others keep 1 / its own.
// Outputs in outDir (default <dir>/optimize): czt_al_block_optimize.txt (the report, also printed in part), czt_block.cuts
//   (the consensus as a cut profile; its delay cut, windows and outer ring in the notes, as analysis/CutProfile.h has no
//   such variables), czt_al_block_optimize.root, and one plot per file (.png, .pdf): czt_opt_spectrum (the expected
//   spectrum with the consensus), czt_opt_nminus1_<variable> (each TOF cut's variable with the other cuts applied),
//   czt_opt_significance (Z against the days of data).
// Run in the work folder after analysis/czt_al_block.C (a few minutes, one thread, ~1 GB):
//   root -l -b -q 'analysis/czt_al_block_optimize.C+("output/czt/czt_al_block_gap1cm")'
#include <TCanvas.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPaveText.h>
#include <TRandom3.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include "CutProfile.h"

namespace czt_opt {
const double kC = 29.9792458, kMuonMass = 105.6584;
const double kStationZ[2] = {70.1, 40.1}, kBarHalfLength = 20.;   // the top and middle TOF planes (cm), bars of 40 cm
const double kBlockTop = 37.5, kBlockPlane = 35.5, kDepthBin = 0.5;
const int kDepthBins = 8, kCellsX = 31, kCellsY = 40, kCells = kCellsX * kCellsY;
const double kLowMin = 400., kLowMax = 1300.;   // MeV: the cosmiclow band's kinetic energies at the plane
const double kLineKeV[2] = {346.8, 66.15};          // keV: Al K (2p-1s) and L (3d-2p), the measured energies
const double kPeakTol[2] = {1.0, 0.6};           // keV: a photo-peak event's true energy from the line
const double kSide[2][4] = {{280., 336., 357., 420.}, {40., 61., 92., 110.}};   // keV: the continuum's side bands
const char* kLineName[2] = {"Al K 346.8 keV", "Al L 66.15 keV"};
const double kNoCut = 1e9;
double BarCentre(int bar) { return -16. + 4. * bar; }
int DepthBin(double z) { return std::max(0, std::min(kDepthBins - 1, int(std::floor((kBlockTop - z) / kDepthBin)))); }
int CellBin(double x, double y)
{
  const int ix = std::max(0, std::min(kCellsX - 1, int(std::floor((x + 31.) / 2.))));
  const int iy = std::max(0, std::min(kCellsY - 1, int(std::floor((y + 40.) / 2.))));
  return ix * kCellsY + iy;
}
bool OuterRing(int pix) { const int ix = pix / 11, iy = pix % 11; return ix == 0 || ix == 10 || iy == 0 || iy == 10; }
bool InSide(double e, int l) { return (e >= kSide[l][0] && e <= kSide[l][1]) || (e >= kSide[l][2] && e <= kSide[l][3]); }

// the cuts; a selection is one value per cut
enum Var { kTkinLo, kTkinHi, kDelayLo, kMidLo, kMidHi, kTopLo, kTopHi, kTrack, kZenith, kNpix, kRing, kWinK, kWinL, kNVar };
const char* kVarName[kNVar] = {"tkin lo (MeV)", "tkin hi (MeV)", "delay lo (ns)", "midE lo (MeV)", "midE hi (MeV)",
                               "topE lo (MeV)", "topE hi (MeV)", "track (cm)", "zenith (deg)", "CZT pixels (at most)",
                               "outer ring out (1 yes)", "K window (+- sigma)", "L window (+- sigma)"};
using Sel = std::array<double, kNVar>;
std::vector<double> Grid(int v)
{
  switch (v) {
    case kTkinLo: return {0., 5., 10., 15., 20., 25.};
    case kTkinHi: return {25., 30., 40., 50., 60., 80., 120., 200., kNoCut};
    case kDelayLo: return {-kNoCut, 0., 0.2, 0.35, 0.5, 0.7, 0.9, 1.05, 1.4};
    case kMidLo: return {0., 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.6, 3.0};
    case kMidHi: return {2.5, 3., 4., 5., 6., 8., kNoCut};
    case kTopLo: return {0., 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4};
    case kTopHi: return {2.5, 3., 3.5, 4., 5., 6., kNoCut};
    case kTrack: return {2., 3., 4., 5., 6., 8., 10., 12., 16., kNoCut};
    case kZenith: return {15., 20., 25., 30., 35., 40., kNoCut};
    case kNpix: return {1., 2., 3., 4., kNoCut};
    case kRing: return {0., 1.};
    default: return {1.0, 1.25, 1.5, 1.75, 2.0, 2.5};
  }
}
bool IsLo(int v) { return v == kTkinLo || v == kDelayLo || v == kMidLo || v == kTopLo || v == kRing; }
double Looser(int v, double a, double b) { return IsLo(v) ? std::min(a, b) : std::max(a, b); }
Sel Loose()
{
  Sel s;
  for (int v = 0; v < kNVar; ++v) s[v] = IsLo(v) ? (v == kDelayLo ? -kNoCut : 0.) : kNoCut;
  s[kWinK] = s[kWinL] = 1.5;
  return s;
}
std::string Value(int v, double x)
{
  if (x >= kNoCut) return "none";
  if (x <= -kNoCut) return "none";
  if (v == kRing) return x > 0.5 ? "out" : "in";
  return Form("%g", x);
}

struct Rep { float tkin, delay, topE, midE, track, zenith; };   // one replica of the measured TOF; tkin < 0: no trigger
bool PassTof(const Rep& r, const Sel& s)
{
  return r.tkin >= 0.f && r.tkin >= s[kTkinLo] && r.tkin <= s[kTkinHi] && r.delay >= s[kDelayLo] && r.midE >= s[kMidLo] &&
         r.midE <= s[kMidHi] && r.topE >= s[kTopLo] && r.topE <= s[kTopHi] && r.track <= s[kTrack] && r.zenith <= s[kZenith];
}
bool PassCzt(int npix, bool ring, const Sel& s) { return npix <= s[kNpix] && !(s[kRing] > 0.5 && ring); }

// the background's kinds
enum Kind { kCont, kAlPlates, kBars, kLead, kOtherLine, kKinds };
const char* kKindName[kKinds] = {"continuum (side bands)", "Al3 and the other frame plates (Al X-rays)",
                                 "the TOF bars (carbon)", "lead", "other volumes"};
int Classify(int bits, const char* vol)
{
  if (!(bits & 2)) return kCont;   // no muonic X-ray of another volume among its hits
  const std::string v = vol;
  if (v.rfind("FrameworkAlPhys", 0) == 0) return kAlPlates;
  if (v.rfind("ScintillatorPhys", 0) == 0) return kBars;
  if (v.find("Lead") != std::string::npos || v.rfind("Absorber", 0) == 0) return kLead;
  return kOtherLine;
}
struct Muon {          // a cosmic muon with its replicas: a signal stop, a background event or one of the rate sample
  int job = 0;
  bool lowSample = false;
  double w = 0.;       // per second of real time
  int src = -1, bin = -1;           // the signal: 0 the block, 1 Al2, its bin
  float e = 0.f;                    // the background: its CZT event (keV, true)
  int npix = 0, kind = kCont;
  bool ring = false;
  size_t rep0 = 0;
  int nrep = 0;
  double pTrig = 0.;
};
struct StopEvt { int bin; float e; int npix; bool ring; };   // an event of the block or plate band: its CZT event
struct Result {
  double s[2] = {}, sBlock[2] = {}, sVar[2] = {}, own[2] = {}, cont[2] = {}, line[2][kKinds] = {}, muVar[2] = {}, chance[2] = {};
  double b[2] = {}, mu[2] = {}, nEff[2] = {}, z[2] = {}, zc = 0., rate = 0.;
  bool ok = false;
};
double Significance(double s, double b)   // Poisson counting with b known; b of 0 is taken as 1e-3 events
{
  if (s <= 0.) return 0.;
  b = std::max(b, 1e-3);
  return std::sqrt(2. * ((s + b) * std::log(1. + s / b) - s));
}
double Combined(const double s[2], const double b[2], double t)   // per second, t in seconds
{
  const double zk = Significance(s[0] * t, b[0] * t), zl = Significance(s[1] * t, b[1] * t);
  return std::sqrt(zk * zk + zl * zl);
}
double DaysTo(double z, const double s[2], const double b[2])   // the days until the combined Z reaches z
{
  double lo = 1e-3, hi = 1e7;
  if (Combined(s, b, hi * 86400.) < z) return -1.;
  for (int i = 0; i < 200; ++i) { const double m = std::sqrt(lo * hi); (Combined(s, b, m * 86400.) < z ? lo : hi) = m; }
  return hi;
}
double DaysTo1(double z, double s, double b)   // one line
{
  const double ss[2] = {s, 0.}, bb[2] = {b, 1.};
  return DaysTo(z, ss, bb);
}
std::vector<int> FinishedJobs(const std::string& bandDir, const char* prefix)
{
  std::vector<int> ks;
  if (void* d = gSystem->OpenDirectory(bandDir.c_str())) {
    while (const char* entry = gSystem->GetDirEntry(d)) {
      int k = 0;
      char tail[8] = "";
      if (sscanf(entry, (std::string(prefix) + "_%d.%5s").c_str(), &k, tail) == 2 && std::string(tail) == "root" &&
          !gSystem->AccessPathName(Form("%s/log/job%d.done", bandDir.c_str(), k)))
        ks.push_back(k);
    }
    gSystem->FreeDirectory(d);
  }
  std::sort(ks.begin(), ks.end());
  return ks;
}
double RunSum(TTree* run, const char* what)
{
  double s = 0.;
  run->Draw(what, "", "goff");
  for (Long64_t i = 0; i < run->GetSelectedRows(); ++i) s += run->GetV1()[i];
  return s;
}
}  // namespace czt_opt

void czt_al_block_optimize(const char* dir = "output/czt/czt_al_block_gap1cm", const char* outDir = "", double days = 30.,
                           const char* lowDir = "", double minEff = 3., int repBkg = 200, int repSig = 50, int repTag = 10,
                           double sigma1MeV = 5.874, double threshold = 20., double windowNs = 100., double sigmaTofNs = 0.35,
                           double tofFwhmE = 0.10, double vEff = 15.)
{
  using namespace czt_opt;
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(6);
  const std::string base = dir;
  const std::string out = std::string(outDir).empty() ? base + "/optimize" : std::string(outDir);
  gSystem->mkdir(out.c_str(), true);
  std::string low = lowDir;
  if (low.empty() && !gSystem->AccessPathName((base + "/cosmiclow").c_str())) low = base + "/cosmiclow";
  TRandom3 rnd(20261204);
  const double sigSt = sigmaTofNs / std::sqrt(2.), sigAl = vEff * sigSt, sigBarE = tofFwhmE / 2.35482;
  const double tDays = days * 86400.;
  std::ofstream txt(out + "/czt_al_block_optimize.txt");
  auto Say = [&](const std::string& line) { txt << line << "\n"; printf("%s\n", line.c_str()); fflush(stdout); };

  // ------------------------------------------------------------------ the cosmic samples and their live times
  struct Sample { std::string dir, prefix; bool low; std::vector<int> jobs; double live = 0., muons = 0.; };
  std::vector<Sample> samples = {{base + "/cosmic", "cosmic", false, {}, 0., 0.}};
  if (!low.empty()) samples.push_back({low, "cosmiclow", true, {}, 0., 0.});
  for (Sample& s : samples) {
    s.jobs = FinishedJobs(s.dir, s.prefix.c_str());
    for (int k : s.jobs) {
      TFile f(Form("%s/%s_%d.root", s.dir.c_str(), s.prefix.c_str(), k));
      if (auto run = dynamic_cast<TTree*>(f.Get("run"))) { s.live += RunSum(run, "live_time"); s.muons += RunSum(run, "n_events"); }
    }
  }
  if (samples[0].live <= 0.) { printf("no finished cosmic jobs in %s\n", samples[0].dir.c_str()); return; }
  if (samples.size() > 1 && samples[1].live <= 0.) samples.pop_back();
  const double liveFull = samples[0].live, liveLow = samples.size() > 1 ? samples[1].live : 0.;
  auto Weight = [&](bool lowSample, double ekin) {
    if (lowSample || (liveLow > 0. && ekin >= kLowMin && ekin <= kLowMax)) return 1. / (liveFull + liveLow);
    return 1. / liveFull;
  };

  // ------------------------------------------------------------------ the replicas of the measured TOF
  struct Bar { double e, t, x, y; int st, id; };
  std::vector<Bar> bars;
  std::vector<Rep> reps;
  auto MakeReps = [&](int n) {   // n replicas of the current event's measured TOF; returns the share that triggered
    int trig = 0;
    for (int r = 0; r < n; ++r) {
      bool hit[2] = {false, false};
      double ts[2] = {1e9, 1e9}, es[2] = {0., 0.}, al[2] = {0., 0.};
      int bar[2] = {-1, -1};
      for (const Bar& b : bars) {
        const double m = b.e * (1. + sigBarE * rnd.Gaus());
        if (m <= 0.2) continue;
        hit[b.st] = true;
        ts[b.st] = std::min(ts[b.st], b.t);
        if (m > es[b.st]) { es[b.st] = m; bar[b.st] = b.id; al[b.st] = b.st == 1 ? b.y : b.x; }
      }
      Rep rp = {-1.f, 0.f, 0.f, 0.f, 0.f, 0.f};
      if (hit[0] && hit[1]) {
        double px[2], py[2];
        for (int s = 0; s < 2; ++s) {
          ts[s] += sigSt * rnd.Gaus();
          const double a = std::max(-kBarHalfLength, std::min(kBarHalfLength, al[s] + sigAl * rnd.Gaus()));
          px[s] = s == 1 ? BarCentre(bar[s]) : a;
          py[s] = s == 1 ? a : BarCentre(bar[s]);
        }
        if (std::fabs(ts[1] - ts[0]) < 20.) {
          const double dz = kStationZ[1] - kStationZ[0], sx = (px[1] - px[0]) / dz, sy = (py[1] - py[0]) / dz;
          const double path = std::sqrt(std::pow(px[1] - px[0], 2) + std::pow(py[1] - py[0], 2) + dz * dz), t = ts[1] - ts[0];
          const double beta = t > 0. ? path / (kC * t) : 1000.;
          const double tkin = beta < 1. ? kMuonMass * (1. / std::sqrt(1. - beta * beta) - 1.) : 1e5;
          const double track = std::max(std::fabs(px[1] + sx * (kBlockPlane - kStationZ[1])), std::fabs(py[1] + sy * (kBlockPlane - kStationZ[1])));
          rp = {float(tkin), float(t - path / kC), float(es[0]), float(es[1]), float(track),
                float(std::atan(std::hypot(sx, sy)) * TMath::RadToDeg())};
          ++trig;
        }
      }
      reps.push_back(rp);
    }
    return double(trig) / n;
  };

  // ------------------------------------------------------------------ the cosmic muons: signal stops, background, rate sample
  std::vector<Muon> sig, bkg, tags;
  long candidates = 0;
  std::vector<int> pixList;
  for (const Sample& smp : samples) {
    int nRead = 0;
    for (int k : smp.jobs) {
      TFile f(Form("%s/%s_%d.root", smp.dir.c_str(), smp.prefix.c_str(), k));
      auto ev = dynamic_cast<TTree*>(f.Get("events"));
      if (!ev) continue;
      int pdg = 0;
      double ekin = 0., endX = 0., endY = 0., endZ = 0., endKe = 0.;
      char endVol[128] = "";
      std::vector<int>*barSt = nullptr, *barId = nullptr, *cztPix = nullptr, *cztSrc = nullptr;
      std::vector<double>*barE = nullptr, *barT = nullptr, *barX = nullptr, *barY = nullptr, *cztE = nullptr, *cztT = nullptr;
      ev->SetBranchStatus("*", 0);
      for (const char* b : {"pdg", "ekin", "end_x", "end_y", "end_z", "end_ke", "end_vol", "bar_st", "bar_id", "bar_e", "bar_t",
                            "bar_x", "bar_y", "czt_e", "czt_t", "czt_pix", "czt_src"})
        ev->SetBranchStatus(b, 1);
      ev->SetBranchAddress("pdg", &pdg);
      ev->SetBranchAddress("ekin", &ekin);
      ev->SetBranchAddress("end_x", &endX);
      ev->SetBranchAddress("end_y", &endY);
      ev->SetBranchAddress("end_z", &endZ);
      ev->SetBranchAddress("end_ke", &endKe);
      ev->SetBranchAddress("end_vol", endVol);
      ev->SetBranchAddress("bar_st", &barSt);
      ev->SetBranchAddress("bar_id", &barId);
      ev->SetBranchAddress("bar_e", &barE);
      ev->SetBranchAddress("bar_t", &barT);
      ev->SetBranchAddress("bar_x", &barX);
      ev->SetBranchAddress("bar_y", &barY);
      ev->SetBranchAddress("czt_e", &cztE);
      ev->SetBranchAddress("czt_t", &cztT);
      ev->SetBranchAddress("czt_pix", &cztPix);
      ev->SetBranchAddress("czt_src", &cztSrc);
      for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
        ev->GetEntry(i);
        bars.clear();
        double maxE[2] = {0., 0.}, first[2] = {1e9, 1e9}, bigX[2] = {0., 0.}, bigY[2] = {0., 0.};
        for (size_t b = 0; b < barSt->size(); ++b) {
          const int st = (*barSt)[b];
          if (st < 0 || st > 1 || (*barE)[b] <= 0.) continue;
          bars.push_back({(*barE)[b], (*barT)[b], (*barX)[b], (*barY)[b], st, (*barId)[b]});
          first[st] = std::min(first[st], (*barT)[b]);
          if ((*barE)[b] > maxE[st]) { maxE[st] = (*barE)[b]; bigX[st] = st == 1 ? BarCentre((*barId)[b]) : (*barX)[b]; bigY[st] = st == 1 ? (*barY)[b] : BarCentre((*barId)[b]); }
        }
        if (maxE[0] < 0.15 || maxE[1] < 0.15) continue;   // never above the 0.2 MeV threshold (10% FWHM): no trigger
        ++candidates;
        const double w = Weight(smp.low, ekin);
        // the rate sample: the truly late at their weight, every 50th of the others at 50 times it
        const double path = std::sqrt(std::pow(bigX[1] - bigX[0], 2) + std::pow(bigY[1] - bigY[0], 2) + 900.);
        const bool late = first[1] - first[0] - path / kC > 0.2;
        if (late || candidates % 50 == 0) {
          Muon t;
          t.job = k; t.lowSample = smp.low; t.w = late ? w : 50. * w; t.rep0 = reps.size(); t.nrep = repTag;
          t.pTrig = MakeReps(repTag);
          tags.push_back(t);
        }
        const bool stopped = pdg == 13 && endKe <= 0.;
        const bool inBlock = stopped && std::strcmp(endVol, "Target") == 0;
        const bool inPlate = stopped && std::strcmp(endVol, "FrameworkAlPhys2") == 0;
        if (inBlock || inPlate) {
          Muon m;
          m.job = k; m.lowSample = smp.low; m.w = w; m.src = inBlock ? 0 : 1;
          m.bin = inBlock ? DepthBin(endZ) : CellBin(endX, endY);
          m.rep0 = reps.size(); m.nrep = repSig; m.pTrig = MakeReps(repSig);
          sig.push_back(m);
          continue;
        }
        if (cztE->empty()) continue;
        double e = 0.;
        int bits = 0;
        bool ring = false;
        pixList.clear();
        for (size_t q = 0; q < cztE->size(); ++q) {
          const double kev = 1000. * (*cztE)[q];
          if (std::fabs((*cztT)[q] - first[1]) > windowNs || kev < threshold) continue;
          e += kev;
          bits |= (*cztSrc)[q];
          ring = ring || OuterRing((*cztPix)[q]);
          if (std::find(pixList.begin(), pixList.end(), (*cztPix)[q]) == pixList.end()) pixList.push_back((*cztPix)[q]);
        }
        if (e < 20. || e > 600.) continue;
        Muon m;
        m.job = k; m.lowSample = smp.low; m.w = w; m.e = e; m.npix = pixList.size(); m.ring = ring;
        m.kind = Classify(bits, endVol);
        m.rep0 = reps.size(); m.nrep = repBkg; m.pTrig = MakeReps(repBkg);
        bkg.push_back(m);
      }
      if (++nRead % 50 == 0) { printf("%s: %d of %zu jobs read\n", smp.prefix.c_str(), nRead, smp.jobs.size()); fflush(stdout); }
    }
  }

  // ------------------------------------------------------------------ the block and plate bands: the CZT per stop
  std::vector<StopEvt> stopEv[2];
  double stops[2] = {0., 0.};
  const int nBins[2] = {kDepthBins, kCells};
  const char* bandName[2] = {"block", "plate"};
  for (int s = 0; s < 2; ++s) {
    const std::string bandDir = base + "/" + bandName[s];
    for (int k : FinishedJobs(bandDir, bandName[s])) {
      TFile f(Form("%s/%s_%d.root", bandDir.c_str(), bandName[s], k));
      auto run = dynamic_cast<TTree*>(f.Get("run"));
      auto ev = dynamic_cast<TTree*>(f.Get("events"));
      if (!run || !ev) continue;
      stops[s] += RunSum(run, "n_events");
      double x0 = 0., y0 = 0., z0 = 0.;
      std::vector<double>*cztE = nullptr, *cztT = nullptr;
      std::vector<int>* cztPix = nullptr;
      ev->SetBranchStatus("*", 0);
      for (const char* b : {"x0", "y0", "z0", "czt_e", "czt_t", "czt_pix"}) ev->SetBranchStatus(b, 1);
      ev->SetBranchAddress("x0", &x0);
      ev->SetBranchAddress("y0", &y0);
      ev->SetBranchAddress("z0", &z0);
      ev->SetBranchAddress("czt_e", &cztE);
      ev->SetBranchAddress("czt_t", &cztT);
      ev->SetBranchAddress("czt_pix", &cztPix);
      for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
        ev->GetEntry(i);
        double e = 0.;
        bool ring = false;
        pixList.clear();
        for (size_t q = 0; q < cztE->size(); ++q) {
          const double kev = 1000. * (*cztE)[q];
          if (std::fabs((*cztT)[q]) > windowNs || kev < threshold) continue;   // the mu- is at rest at t = 0
          e += kev;
          ring = ring || OuterRing((*cztPix)[q]);
          if (std::find(pixList.begin(), pixList.end(), (*cztPix)[q]) == pixList.end()) pixList.push_back((*cztPix)[q]);
        }
        if (e < 20. || e > 600.) continue;
        stopEv[s].push_back({s == 0 ? DepthBin(z0) : CellBin(x0, y0), float(e), int(pixList.size()), ring});
      }
    }
    if (stops[s] <= 0.) { printf("no finished %s job in %s\n", bandName[s], bandDir.c_str()); return; }
  }

  // ------------------------------------------------------------------ the CZT alone (room and muons), for chance coincidences
  TH1D* alone = nullptr;
  {
    TFile f((base + "/analysis/czt_al_block.root").c_str());
    auto room = dynamic_cast<TH1D*>(f.Get("room"));
    auto mu = dynamic_cast<TH1D*>(f.Get("cosmic_alone"));
    if (room && mu) {
      alone = dynamic_cast<TH1D*>(room->Clone("alone_per_day"));
      alone->SetDirectory(nullptr);
      alone->Add(mu);
    }
  }
  if (!alone) printf("no %s/analysis/czt_al_block.root (run analysis/czt_al_block.C first): chance coincidences left out\n", base.c_str());

  // ------------------------------------------------------------------ the windows and the responses for a selection
  auto SigmaAt = [&](double e) { return sigma1MeV * std::sqrt(std::max(e, 1.) / 1000.); };
  auto Window = [&](int l, double w, double& lo, double& hi) { lo = kLineKeV[l] - w * SigmaAt(kLineKeV[l]); hi = kLineKeV[l] + w * SigmaAt(kLineKeV[l]); };
  auto PWin = [&](double e, int l, double w) {   // the chance that an event of true energy e is measured in the window
    double lo, hi;
    Window(l, w, lo, hi);
    const double se = SigmaAt(e);
    if (e < lo - 7. * se || e > hi + 7. * se) return 0.;
    return 0.5 * (std::erf((hi - e) / (std::sqrt(2.) * se)) - std::erf((lo - e) / (std::sqrt(2.) * se)));
  };
  auto AloneWin = [&](int l, double w) {   // the CZT alone in the window, per second
    if (!alone) return 0.;
    double lo, hi;
    Window(l, w, lo, hi);
    return alone->Integral(alone->FindFixBin(lo), alone->FindFixBin(hi)) / 86400.;
  };
  struct Resp { double key[4] = {-1., -1., -1., -1.}; std::vector<double> peak[2][2], own[2][2]; double transfer[2] = {0., 0.}; };
  Resp resp;
  auto GetResp = [&](const Sel& s) -> const Resp& {
    const double key[4] = {s[kNpix], s[kRing], s[kWinK], s[kWinL]};
    if (std::equal(key, key + 4, resp.key)) return resp;
    std::copy(key, key + 4, resp.key);
    for (int src = 0; src < 2; ++src) {
      const double perBin = stops[src] / nBins[src];
      for (int l = 0; l < 2; ++l) { resp.peak[src][l].assign(nBins[src], 0.); resp.own[src][l].assign(nBins[src], 0.); }
      for (const StopEvt& ev : stopEv[src]) {
        if (!PassCzt(ev.npix, ev.ring, s)) continue;
        for (int l = 0; l < 2; ++l) {
          const double p = PWin(ev.e, l, s[kWinK + l]);
          if (p <= 0.) continue;
          (std::fabs(ev.e - kLineKeV[l]) < kPeakTol[l] ? resp.peak : resp.own)[src][l][ev.bin] += p / perBin;
        }
      }
    }
    for (int l = 0; l < 2; ++l) {   // the continuum's window share among its side bands, from all triggered muons
      double num = 0., den = 0.;
      for (const Muon& m : bkg) {
        if (m.kind != kCont || !PassCzt(m.npix, m.ring, s)) continue;
        num += m.w * m.pTrig * PWin(m.e, l, s[kWinK + l]);
        if (InSide(m.e, l)) den += m.w * m.pTrig;
      }
      resp.transfer[l] = den > 0. ? num / den : 0.;
    }
    return resp;
  };
  auto PassFrac = [&](const Muon& m, const Sel& s) {
    int n = 0;
    for (int r = 0; r < m.nrep; ++r) n += PassTof(reps[m.rep0 + r], s);
    return double(n) / m.nrep;
  };

  // ------------------------------------------------------------------ a selection's counts (per second) and significance
  auto Evaluate = [&](const Sel& s, int half) {   // half: -1 all, 0 the even cosmic jobs, 1 the odd ones (weights x 2)
    Result r;
    const Resp& R = GetResp(s);
    const double fac = half < 0 ? 1. : 2.;
    for (const Muon& m : sig) {
      if (half >= 0 && m.job % 2 != half) continue;
      const double p = PassFrac(m, s);
      if (p <= 0.) continue;
      for (int l = 0; l < 2; ++l) {
        const double a = fac * m.w * p * R.peak[m.src][l][m.bin];
        r.s[l] += a;
        r.sVar[l] += a * a;
        if (m.src == 0) r.sBlock[l] += a;
        r.own[l] += fac * m.w * p * R.own[m.src][l][m.bin];
      }
    }
    double effSum[2] = {0., 0.}, effSq[2] = {0., 0.};
    for (const Muon& m : bkg) {
      if (half >= 0 && m.job % 2 != half) continue;
      if (!PassCzt(m.npix, m.ring, s)) continue;
      const double p = PassFrac(m, s);
      if (p <= 0.) continue;
      for (int l = 0; l < 2; ++l) {
        double a = 0.;
        if (m.kind == kCont) {
          if (!InSide(m.e, l)) continue;
          a = fac * m.w * p * R.transfer[l];
          r.cont[l] += a;
        } else {
          a = fac * m.w * p * PWin(m.e, l, s[kWinK + l]);
          if (a <= 0.) continue;
          r.line[l][m.kind] += a;
        }
        r.muVar[l] += a * a;
        effSum[l] += a;
        effSq[l] += a * a;
      }
    }
    for (const Muon& m : tags) {
      if (half >= 0 && m.job % 2 != half) continue;
      r.rate += fac * m.w * PassFrac(m, s);
    }
    r.ok = r.s[0] + r.s[1] > 0.;
    for (int l = 0; l < 2; ++l) {
      r.chance[l] = AloneWin(l, s[kWinK + l]) * r.rate * 2. * windowNs * 1e-9;
      r.mu[l] = r.cont[l];
      for (int k = 1; k < kKinds; ++k) r.mu[l] += r.line[l][k];
      r.b[l] = r.own[l] + r.mu[l] + r.chance[l];
      r.nEff[l] = effSq[l] > 0. ? effSum[l] * effSum[l] / effSq[l] : 0.;
      r.ok = r.ok && r.nEff[l] >= minEff;
      r.z[l] = Significance(r.s[l] * tDays, r.b[l] * tDays);
    }
    r.zc = std::sqrt(r.z[0] * r.z[0] + r.z[1] * r.z[1]);
    return r;
  };
  auto Score = [](const Result& r) { return r.ok ? r.zc : -1. + 1e-6 * r.zc; };
  int evaluations = 0;
  auto Search = [&](Sel cur, int half) {
    Result rc = Evaluate(cur, half);
    for (int pass = 0; pass < 10; ++pass) {
      bool changed = false;
      for (int v = 0; v < kNVar; ++v) {
        double bestVal = cur[v], best = Score(rc);
        for (double g : Grid(v)) {
          if (g == cur[v]) continue;
          Sel t = cur;
          t[v] = g;
          const Result r = Evaluate(t, half);
          ++evaluations;
          if (Score(r) > best + 1e-9) { best = Score(r); bestVal = g; }
        }
        if (bestVal != cur[v]) { cur[v] = bestVal; rc = Evaluate(cur, half); changed = true; }
      }
      if (!changed) break;
    }
    return cur;
  };
  auto Describe = [&](const Sel& s) {
    std::string d;
    for (int v = 0; v < kNVar; ++v) d += Form("%s%s %s", v ? ", " : "", kVarName[v], Value(v, s[v]).c_str());
    return d;
  };
  auto Line = [&](const char* name, const Result& r) {   // a selection in one line: per `days`
    return std::string(Form("  %-28s K: S %6.3f B %7.3g (muons %.3g, n_eff %4.1f) Z %5.2f | L: S %6.3f B %7.3g (muons %.3g, n_eff %4.1f) "
                            "Z %5.2f | combined Z %5.2f%s", name, r.s[0] * tDays, r.b[0] * tDays, r.mu[0] * tDays, r.nEff[0], r.z[0],
                            r.s[1] * tDays, r.b[1] * tDays, r.mu[1] * tDays, r.nEff[1], r.z[1], r.zc, r.ok ? "" : "  (below minEff)"));
  };

  // ------------------------------------------------------------------ the report's head and the reference selections
  long nSig[2] = {0, 0}, nKind[kKinds] = {};
  for (const Muon& m : sig) ++nSig[m.src];
  for (const Muon& m : bkg) ++nKind[m.kind];
  Say("Cut optimisation for the 11 x 11 pixel CZT 1 cm under the 5 x 5 x 4 cm Al block hung under Al2: " + base);
  Say(Form("  cosmic samples: %s %zu jobs, %.4g muons, %.3f days%s", samples[0].prefix.c_str(), samples[0].jobs.size(), samples[0].muons,
           liveFull / 86400., liveLow > 0. ? Form("; %s (%s) %zu jobs, %.4g muons of %.1f-%.1f GeV, %.3f days of them", samples[1].prefix.c_str(),
           samples[1].dir.c_str(), samples[1].jobs.size(), samples[1].muons, kLowMin / 1000., kLowMax / 1000., liveLow / 86400.) : ""));
  Say(Form("  signal: %ld mu- stops in the block and %ld in Al2 (cosmic), %d TOF replicas each; the CZT per stop from %.4g and %.4g band "
           "stops (%zu and %zu events of 20-600 keV)", nSig[0], nSig[1], repSig, stops[0], stops[1], stopEv[0].size(), stopEv[1].size()));
  Say(Form("  background: %zu muons with a CZT event of 20-600 keV (continuum %ld, Al plates %ld, TOF bars %ld, lead %ld, other %ld), %d "
           "replicas each; rate sample %zu muons, %d replicas each", bkg.size(), nKind[kCont], nKind[kAlPlates], nKind[kBars],
           nKind[kLead], nKind[kOtherLine], repBkg, tags.size(), repTag));
  Say(Form("  CZT: sigma %.3f keV at 1 MeV, threshold %g keV, window +-%g ns; TOF: %g ns (stations %.3f ns, along the bars %.2f cm), bar "
           "energies %g%% FWHM; objective: the combined Z of K and L after %g days; minEff %g", sigma1MeV, threshold, windowNs, sigmaTofNs,
           sigSt, sigAl, 100. * tofFwhmE, days, minEff));
  Sel trig = Loose();
  Sel czt = Loose();
  czt[kTrack] = 8.; czt[kZenith] = 35.; czt[kTopLo] = 1.6; czt[kTopHi] = 3.5; czt[kMidLo] = 1.6; czt[kTkinLo] = 10.; czt[kTkinHi] = 80.;
  czt[kNpix] = 4.;
  Sel slow = Loose();
  slow[kDelayLo] = 3. * sigmaTofNs; slow[kMidLo] = 1.8 * 1.21;
  Say(Form("\nreference selections (counts per %g days; B = own continuum + muons + chance; n_eff: the simulated muon events behind the "
           "muons' part):", days));
  const Result rTrig = Evaluate(trig, -1), rCzt = Evaluate(czt, -1), rSlow = Evaluate(slow, -1);
  Say(Line("TOF trigger", rTrig));
  Say(Line("czt.cuts (track at block)", rCzt));
  Say(Line("slow (3 sigma late, 1.8 MIP)", rSlow));

  // ------------------------------------------------------------------ the searches
  Say("\nsearches (coordinate descent on the grids; all events):");
  std::vector<std::pair<std::string, Sel>> starts = {{"from the trigger", trig}, {"from czt.cuts", czt}, {"from the slow tag", slow}};
  Sel best = trig;
  double bestZ = -1e9;
  for (auto& [name, st] : starts) {
    const Sel o = Search(st, -1);
    const Result r = Evaluate(o, -1);
    Say(Line(name.c_str(), r));
    Say("      " + Describe(o));
    if (Score(r) > bestZ) { bestZ = Score(r); best = o; }
  }
  Sel half[2];
  Result train[2], test[2];
  for (int h = 0; h < 2; ++h) {
    half[h] = Search(best, h);
    train[h] = Evaluate(half[h], h);
    test[h] = Evaluate(half[h], 1 - h);
  }
  Say("\ncross-validation (each half's optimum, scored on its own half and on the other):");
  for (int h = 0; h < 2; ++h) {
    Say(Line(h ? "odd jobs, on themselves" : "even jobs, on themselves", train[h]));
    Say(Line(h ? "odd jobs' cuts, on the even" : "even jobs' cuts, on the odd", test[h]));
    Say("      " + Describe(half[h]));
  }
  Sel cons;
  for (int v = 0; v < kNVar; ++v) cons[v] = Looser(v, half[0][v], half[1][v]);
  const Result rCons = Evaluate(cons, -1), rBest = Evaluate(best, -1);
  Say("\nthe consensus (each cut the looser of the two halves'):");
  Say("      " + Describe(cons));
  Say(Line("consensus, all events", rCons));
  Say(Line("consensus, even jobs", Evaluate(cons, 0)));
  Say(Line("consensus, odd jobs", Evaluate(cons, 1)));
  Say(Line("all-events optimum", rBest));
  printf("(%d evaluations)\n", evaluations);

  // ------------------------------------------------------------------ the consensus in detail
  auto Detail = [&](const char* title, const Result& r) {
    Say(Form("\n%s, per %g days:", title, days));
    double sDay[2], bDay[2], bUp[2];
    for (int l = 0; l < 2; ++l) {
      const double up = r.nEff[l] > 0. ? TMath::ChisquareQuantile(0.9, 2. * (r.nEff[l] + 1.)) / 2. / r.nEff[l] : 0.;
      bUp[l] = r.own[l] + r.mu[l] * up + r.chance[l];
      sDay[l] = r.s[l];
      bDay[l] = r.b[l];
      Say(Form("  %s: signal %.3f +- %.3f (block %.0f%%, Al2 %.0f%%); background %.3f: the stops' own %.3f, the muons %.3f (+- %.3f, on %.1f "
               "simulated events; 90%% bound %.3f), chance %.2g", kLineName[l], r.s[l] * tDays, std::sqrt(r.sVar[l]) * tDays,
               r.s[l] > 0. ? 100. * r.sBlock[l] / r.s[l] : 0., r.s[l] > 0. ? 100. * (1. - r.sBlock[l] / r.s[l]) : 0., r.b[l] * tDays,
               r.own[l] * tDays, r.mu[l] * tDays, std::sqrt(r.muVar[l]) * tDays, r.nEff[l], r.mu[l] * up * tDays, r.chance[l] * tDays));
      std::string parts = "      the muons' part:";
      for (int k = 0; k < kKinds; ++k) parts += Form(" %s %.3g%s", kKindName[k], (k == kCont ? r.cont[l] : r.line[l][k]) * tDays, k + 1 < kKinds ? "," : "");
      Say(parts);
      Say(Form("      Z after %g days %.2f; 3 sigma after %.0f days, 5 sigma after %.0f days (with the muons at their 90%% bound: %.0f and %.0f)",
               days, r.z[l], DaysTo1(3., r.s[l], r.b[l]), DaysTo1(5., r.s[l], r.b[l]), DaysTo1(3., r.s[l], bUp[l]), DaysTo1(5., r.s[l], bUp[l])));
    }
    Say(Form("  both lines: Z after %g days %.2f; 3 sigma after %.0f days, 5 sigma after %.0f days (with the muons at their 90%% bound: "
             "%.0f and %.0f)", days, r.zc, DaysTo(3., sDay, bDay), DaysTo(5., sDay, bDay), DaysTo(3., sDay, bUp), DaysTo(5., sDay, bUp)));
    Say(Form("  the selection's rate %.4g /s (the TOF trigger's %.4g /s)", r.rate, rTrig.rate));
  };
  Detail("the consensus", rCons);
  Detail("for comparison, the slow tag with this background model", rSlow);
  Detail("for comparison, czt.cuts with this background model", rCzt);

  // the cut flow: the consensus' cuts one after the other
  Say(Form("\ncut flow of the consensus (counts per %g days):", days));
  {
    Sel s = Loose();
    Say(Line("TOF trigger", Evaluate(s, -1)));
    const std::vector<std::vector<int>> steps = {{kTkinLo, kTkinHi}, {kDelayLo}, {kMidLo, kMidHi}, {kTopLo, kTopHi}, {kTrack},
                                                 {kZenith}, {kNpix, kRing}, {kWinK, kWinL}};
    const char* stepName[8] = {"+ tkin", "+ delay", "+ midE", "+ topE", "+ track", "+ zenith", "+ CZT pixels", "+ windows"};
    for (size_t i = 0; i < steps.size(); ++i) {
      for (int v : steps[i]) s[v] = cons[v];
      Say(Line(stepName[i], Evaluate(s, -1)));
    }
  }
  // each cut's scan around the consensus
  Say("\neach cut's grid around the consensus (combined Z after the days; * the consensus, - below minEff):");
  for (int v = 0; v < kNVar; ++v) {
    std::string row = Form("  %-24s", kVarName[v]);
    for (double g : Grid(v)) {
      Sel t = cons;
      t[v] = g;
      const Result r = Evaluate(t, -1);
      row += Form(" %s:%.2f%s", Value(v, g).c_str(), r.zc, g == cons[v] ? "*" : r.ok ? "" : "-");
    }
    Say(row);
  }

  // ------------------------------------------------------------------ the consensus as a cut profile
  {
    CutProfile cp;
    cp.name = "czt_block";
    cp.notes = {"Cut profile czt_block: the 11 x 11 pixel CZT (22 x 22 x 10 mm) 1 cm under the 5 x 5 x 4 cm Al block hung under Al2",
                Form("(2026-12-04, analysis/czt_al_block_optimize.C on %s: the consensus of the even and odd halves, objective", base.c_str()),
                Form("the combined counting significance of Al K and L after %g days; the TOF as measured at %g ns).", days, sigmaTofNs),
                "Not in analysis/CutProfile.h's variables, so only here: " +
                    std::string(cons[kDelayLo] > -kNoCut ? Form("TOF delay on light speed > %g ns; ", cons[kDelayLo]) : "no delay cut; ") +
                    Form("windows Al K +-%g sigma, Al L +-%g sigma; the CZT's outer ring %s.", cons[kWinK], cons[kWinL],
                         cons[kRing] > 0.5 ? "left out" : "kept"),
                "track: at the block's centre plane z = 35.5 cm. A cut keeps lo <= value <= hi; \"-\" is an open side.",
                "variable     lo       hi"};
    auto Range = [&](const char* name, int lo, int hi) {
      const double a = lo >= 0 && cons[lo] > 0. ? cons[lo] : -1e9, b = hi >= 0 && cons[hi] < kNoCut ? cons[hi] : 1e9;
      if (a > -1e8 || b < 1e8) cp.range[name] = {a, b};
    };
    Range("track", -1, kTrack);
    Range("zenith", -1, kZenith);
    Range("topE", kTopLo, kTopHi);
    Range("midE", kMidLo, kMidHi);
    Range("tkin", kTkinLo, kTkinHi);
    Range("npix", -1, kNpix);
    cp.Write(out + "/czt_block.cuts");
    Say("\nwritten: " + out + "/czt_block.cuts (copy it to analysis/cuts/ to use it by name): " + cp.Describe("CZT"));
  }

  // ------------------------------------------------------------------ the plots
  auto Title = [](const char* text) {
    TLatex t;
    t.SetNDC(); t.SetTextSize(0.036); t.SetTextAlign(22); t.SetTextFont(42);
    t.DrawLatex(0.53, 0.955, text);
  };
  auto Save = [&](TCanvas* c, const std::string& name) {
    c->Print((out + "/" + name + ".png").c_str());
    c->Print((out + "/" + name + ".pdf").c_str());
  };
  auto Canvas = [](const char* name, bool logy) {
    auto c = new TCanvas(name, "", 1300, 850);
    c->SetLogy(logy); c->SetLeftMargin(0.1); c->SetRightMargin(0.03); c->SetTopMargin(0.09); c->SetBottomMargin(0.11);
    return c;
  };
  auto Legend = [](double x1, double y1, double x2, double y2) {
    auto leg = new TLegend(x1, y1, x2, y2);
    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextSize(0.034); leg->SetTextFont(42);
    return leg;
  };
  auto Hist = [](const char* name, int n, double lo, double hi, const char* titles, int color, int style, int width) {
    auto h = new TH1D(name, titles, n, lo, hi);
    h->SetDirectory(nullptr);
    h->SetLineColor(color); h->SetLineStyle(style); h->SetLineWidth(width);
    return h;
  };
  TFile fo((out + "/czt_al_block_optimize.root").c_str(), "RECREATE");
  // the expected spectrum with the consensus, per `days`, 2 keV bins: smeared draws of the true energies
  {
    const Resp& R = GetResp(cons);
    (void)R;
    const char* axes = Form(";energy in the CZT (keV);events per %g days per 2 keV", days);
    TH1D* hSig = Hist("spec_signal", 240, 20., 500., axes, kRed + 1, 1, 2);
    TH1D* hOwn = Hist("spec_own", 240, 20., 500., axes, kOrange + 7, 1, 2);
    TH1D* hCont = Hist("spec_continuum", 240, 20., 500., axes, kGreen + 3, 1, 2);
    TH1D* hLines = Hist("spec_lines", 240, 20., 500., axes, kMagenta + 1, 1, 2);
    TH1D* hChance = Hist("spec_chance", 240, 20., 500., axes, kAzure + 2, 2, 1);
    // the stops' weight per bin: the cosmic stops passing, per day, over the band's stops of that bin
    std::vector<double> wBin[2] = {std::vector<double>(kDepthBins, 0.), std::vector<double>(kCells, 0.)};
    for (const Muon& m : sig) wBin[m.src][m.bin] += m.w * PassFrac(m, cons);
    const int draws = 4;
    for (int src = 0; src < 2; ++src) {
      const double perBin = stops[src] / nBins[src];
      for (const StopEvt& ev : stopEv[src]) {
        if (!PassCzt(ev.npix, ev.ring, cons)) continue;
        const double w = wBin[src][ev.bin] / perBin * tDays / draws;
        if (w <= 0.) continue;
        const bool peak = std::fabs(ev.e - kLineKeV[0]) < kPeakTol[0] || std::fabs(ev.e - kLineKeV[1]) < kPeakTol[1];
        for (int d = 0; d < draws; ++d) (peak ? hSig : hOwn)->Fill(ev.e + rnd.Gaus(0., SigmaAt(ev.e)), w);
      }
    }
    // the muons: the line kinds as they pass; the continuum's shape from all triggered muons, scaled to the selection's
    // side bands (below 200 keV the L side bands', above the K side bands')
    double sel[2] = {0., 0.}, all[2] = {0., 0.};
    TH1D* shape = Hist("spec_shape", 240, 20., 500., axes, kGreen + 3, 1, 2);
    for (const Muon& m : bkg) {
      if (!PassCzt(m.npix, m.ring, cons)) continue;
      const double p = PassFrac(m, cons);
      if (m.kind != kCont) {
        if (p > 0.) for (int d = 0; d < draws; ++d) hLines->Fill(m.e + rnd.Gaus(0., SigmaAt(m.e)), m.w * p * tDays / draws);
        continue;
      }
      for (int d = 0; d < draws; ++d) shape->Fill(m.e + rnd.Gaus(0., SigmaAt(m.e)), m.w * m.pTrig / draws);
      for (int l = 0; l < 2; ++l) if (InSide(m.e, l)) { sel[l] += m.w * p; all[l] += m.w * m.pTrig; }
    }
    for (int b = 1; b <= shape->GetNbinsX(); ++b) {
      const int l = shape->GetBinCenter(b) < 200. ? 1 : 0;
      hCont->SetBinContent(b, shape->GetBinContent(b) * (all[l] > 0. ? sel[l] / all[l] : 0.) * tDays);
    }
    if (alone)
      for (int b = 1; b <= hChance->GetNbinsX(); ++b) {
        const double lo = hChance->GetBinLowEdge(b), hi = lo + hChance->GetBinWidth(b);
        hChance->SetBinContent(b, alone->Integral(alone->FindFixBin(lo + 1e-6), alone->FindFixBin(hi - 1e-6)) / 86400. * rCons.rate * 2. *
                                      windowNs * 1e-9 * tDays);
      }
    TH1D* total = Hist("spec_total", 240, 20., 500., axes, kBlack, 1, 2);
    for (TH1D* h : {hSig, hOwn, hCont, hLines, hChance}) total->Add(h);
    auto c = Canvas("c_spec", false);
    double top = 0.;
    for (int b = 1; b <= total->GetNbinsX(); ++b) top = std::max(top, total->GetBinContent(b));
    total->SetMinimum(0.);
    total->SetMaximum(1.45 * std::max(top, 1e-3));
    total->Draw("hist");
    for (TH1D* h : {hOwn, hCont, hLines, hChance, hSig}) h->Draw("hist same");
    TLine mark;
    mark.SetLineStyle(3); mark.SetLineColor(kGray + 2);
    for (int l = 0; l < 2; ++l) mark.DrawLine(kLineKeV[l], 0., kLineKeV[l], total->GetMaximum());
    auto leg = Legend(0.44, 0.63, 0.96, 0.89);
    leg->AddEntry(total, "expected, all together", "l");
    leg->AddEntry(hSig, "Al X-rays (block and Al2)", "l");
    leg->AddEntry(hOwn, "the Al stops' other events", "l");
    leg->AddEntry(hCont, "muons' continuum (side bands)", "l");
    leg->AddEntry(hLines, "muonic X-rays of other parts", "l");
    leg->AddEntry(hChance, "chance coincidences", "l");
    leg->Draw();
    auto box = new TPaveText(0.44, 0.46, 0.96, 0.61, "NDC");
    box->SetBorderSize(0); box->SetFillStyle(1001); box->SetFillColor(kWhite); box->SetTextSize(0.034); box->SetTextFont(42); box->SetTextAlign(12);
    box->AddText(Form("in the line windows, in %g days:", days));
    for (int l = 0; l < 2; ++l) {
      double lo, hi;
      Window(l, cons[kWinK + l], lo, hi);
      box->AddText(Form("Al %s %.0f-%.0f keV: peak %.2g, background %.2g", l ? "L" : "K", lo, hi, rCons.s[l] * tDays, rCons.b[l] * tDays));
    }
    box->Draw();
    Title(Form("CZT with the optimised cuts (TOF and CZT), %g days", days));
    Save(c, "czt_opt_spectrum");
    for (TH1D* h : {hSig, hOwn, hCont, hLines, hChance, total}) h->Write();
  }
  // N-1: each TOF cut's variable with the other cuts applied; signal and background in the windows, per `days`
  {
    const Resp& R = GetResp(cons);
    struct NM1 { const char* name; const char* axis; std::vector<int> vars; double lo, hi; };
    const std::vector<NM1> plots = {{"tkin", "kinetic energy from the TOF (MeV)", {kTkinLo, kTkinHi}, 0., 150.},
                                    {"delay", "TOF delay on light speed (ns)", {kDelayLo}, -1.5, 3.},
                                    {"midE", "middle-TOF energy (MeV)", {kMidLo, kMidHi}, 0., 8.},
                                    {"topE", "top-TOF energy (MeV)", {kTopLo, kTopHi}, 0., 8.},
                                    {"track", "track at the block's centre plane, max(|x|, |y|) (cm)", {kTrack}, 0., 30.},
                                    {"zenith", "zenith angle of the track (deg)", {kZenith}, 0., 45.}};
    for (const NM1& p : plots) {
      Sel s = cons;
      const Sel loose = Loose();
      for (int v : p.vars) s[v] = loose[v];
      const char* axes = Form(";%s;Al-window counts per %g days per bin", p.axis, days);
      TH1D* hs = Hist(Form("nm1_signal_%s", p.name), 60, p.lo, p.hi, axes, kRed + 1, 1, 2);
      TH1D* hb = Hist(Form("nm1_background_%s", p.name), 60, p.lo, p.hi, axes, kBlack, 1, 2);
      auto Val = [&](const Rep& r) -> double {
        if (std::string(p.name) == "tkin") return r.tkin;
        if (std::string(p.name) == "delay") return r.delay;
        if (std::string(p.name) == "midE") return r.midE;
        if (std::string(p.name) == "topE") return r.topE;
        if (std::string(p.name) == "track") return r.track;
        return r.zenith;
      };
      for (const Muon& m : sig) {
        const double a = m.w * (R.peak[m.src][0][m.bin] + R.peak[m.src][1][m.bin]) * tDays / m.nrep;
        if (a <= 0.) continue;
        for (int r = 0; r < m.nrep; ++r) {
          const Rep& rp = reps[m.rep0 + r];
          if (PassTof(rp, s)) hs->Fill(std::min(Val(rp), p.hi - 1e-6), a);
        }
      }
      for (const Muon& m : bkg) {
        if (!PassCzt(m.npix, m.ring, s)) continue;
        double a = 0.;
        for (int l = 0; l < 2; ++l)
          a += m.kind == kCont ? (InSide(m.e, l) ? R.transfer[l] : 0.) : PWin(m.e, l, s[kWinK + l]);
        a *= m.w * tDays / m.nrep;
        if (a <= 0.) continue;
        for (int r = 0; r < m.nrep; ++r) {
          const Rep& rp = reps[m.rep0 + r];
          if (PassTof(rp, s)) hb->Fill(std::min(Val(rp), p.hi - 1e-6), a);
        }
      }
      auto c = Canvas(Form("c_nm1_%s", p.name), true);
      double top = 0., low = 1e30;
      for (TH1D* h : {hs, hb})
        for (int b = 1; b <= h->GetNbinsX(); ++b) { top = std::max(top, h->GetBinContent(b)); if (h->GetBinContent(b) > 0.) low = std::min(low, h->GetBinContent(b)); }
      hb->SetMinimum(std::max(low < 1e29 ? 0.3 * low : 1e-6, 1e-4 * top));   // no decades of empty axis below
      hb->SetMaximum(30. * std::max(top, 1e-6));
      hb->Draw("hist");
      hs->Draw("hist same");
      TLine cut;
      cut.SetLineColor(kAzure + 2); cut.SetLineWidth(2); cut.SetLineStyle(2);
      for (int v : p.vars) {
        const double x = cons[v];
        if (x > p.lo && x < p.hi) cut.DrawLine(x, hb->GetMinimum(), x, hb->GetMaximum());
      }
      auto leg = Legend(0.50, 0.76, 0.96, 0.89);
      leg->AddEntry(hs, "Al X-rays (block and Al2)", "l");
      leg->AddEntry(hb, "background from muons", "l");
      leg->Draw();
      Title(Form("%s with the other optimised cuts applied (N-1), %g days", p.name, days));
      Save(c, Form("czt_opt_nminus1_%s", p.name));
      hs->Write();
      hb->Write();
    }
  }
  // the significance against the days of data, the consensus
  {
    auto c = Canvas("c_signif", false);
    c->SetLogx();
    TGraph* g[4];
    const int color[4] = {kRed + 1, kAzure + 2, kBlack, kGray + 2}, style[4] = {1, 1, 1, 2};
    double bUp[2];
    for (int l = 0; l < 2; ++l) {
      const double up = rCons.nEff[l] > 0. ? TMath::ChisquareQuantile(0.9, 2. * (rCons.nEff[l] + 1.)) / 2. / rCons.nEff[l] : 0.;
      bUp[l] = rCons.own[l] + rCons.mu[l] * up + rCons.chance[l];
    }
    for (int j = 0; j < 4; ++j) {
      g[j] = new TGraph();
      g[j]->SetLineColor(color[j]); g[j]->SetLineStyle(style[j]); g[j]->SetLineWidth(j == 2 ? 3 : 2);
    }
    for (int i = 0; i <= 200; ++i) {
      const double d = std::pow(10., i / 200. * 3.), t = d * 86400.;
      g[0]->SetPoint(i, d, Significance(rCons.s[0] * t, rCons.b[0] * t));
      g[1]->SetPoint(i, d, Significance(rCons.s[1] * t, rCons.b[1] * t));
      g[2]->SetPoint(i, d, Combined(rCons.s, rCons.b, t));
      g[3]->SetPoint(i, d, Combined(rCons.s, bUp, t));
    }
    auto frame = c->DrawFrame(1., 0., 1000., std::max(6., 1.1 * g[2]->GetY()[200 * 2 / 3]));
    frame->SetTitle(";days of data;significance of the Al peak (sigma)");
    for (int j = 0; j < 4; ++j) g[j]->Draw("l same");
    TLine h;
    h.SetLineStyle(3); h.SetLineColor(kGray + 2);
    for (double z : {3., 5.}) h.DrawLine(1., z, 1000., z);
    auto leg = Legend(0.13, 0.535, 0.55, 0.755);   // between the 3 and 5 sigma lines, left of the curves
    leg->AddEntry(g[2], Form("both lines (3 sigma: %.0f days)", DaysTo(3., rCons.s, rCons.b)), "l");
    leg->AddEntry(g[0], "Al K 346.8 keV alone", "l");
    leg->AddEntry(g[1], "Al L 66.15 keV alone", "l");
    leg->AddEntry(g[3], "both, muons at 90% bound", "l");
    leg->Draw();
    Title("Significance of the Al X-rays with the optimised cuts, against the time of data");
    Save(c, "czt_opt_significance");
  }
  fo.Close();
  txt.close();
  printf("written into %s: czt_al_block_optimize.txt, .root, czt_block.cuts and the plots czt_opt_spectrum, czt_opt_nminus1_*, "
         "czt_opt_significance (.png, .pdf)\n", out.c_str());
}
