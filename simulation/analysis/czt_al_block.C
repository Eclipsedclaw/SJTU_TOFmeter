// What the 11 x 11 pixel CZT sees under a 5 x 5 x 4 cm Al block hung under Al2 (2026-12-04). The user's setup: top TOF
// + middle TOF, the block under the 3 mm Al panel (Al2) that holds the middle TOF, the 22 x 22 x 10 mm CZT 1 cm below the
// block (z 31.5-32.5 cm, centred under it). Can it see the aluminium's muonic X-rays? From the HTCondor jobs of
// condor/czt_al_block_submit.sh in one folder:
//   <dir>/cosmic  cosmic muons (EXPACS, under 60 cm of concrete, the 10 cm lead roof and walls; zenith < 45 deg), the
//                 events with CZT energy, a top and a middle TOF hit, or a muon that ended in an Al plate or the block
//   <dir>/block   mu- at rest, spread evenly over the block (5 x 5 x 4 cm, z 33.5-37.5 cm)
//   <dir>/plate   mu- at rest, spread evenly over all of Al2 (62 x 80 cm, z 37.5-37.8 cm)
//   <dir>/floor   the floor's natural decays (inner +-55 cm region; U-238, Th-232, K-40, U-235 chains)
//   <dir>/radon   Rn-222 and its short-lived daughters in the castle's air
// The CZT, the views alone, TOF and slow, the windows, S, B, Z and the room's normalisation are those of
// analysis/czt_al_xray.C (the first study: the CZT 1 cm under Al2, no block), so that the two compare directly. One more
// view:
//   profile      a cut profile's TOF cuts (analysis/cuts/czt.cuts by default: track, zenith, topE, midE, tkin) on the
//                TOF as measured (the model of analysis/muonic_xray_stack_skim.C: each bar's energy with tofFwhmE, a
//                bar hit above 0.2 MeV; each station's time that of its earliest hit bar with sigmaTofNs / sqrt(2), so
//                that the time of flight has sigmaTofNs; across the bars the centre of the station's largest bar, along
//                it that bar's point with vEff x the station's sigma; the trigger: both stations within 20 ns), the track
//                taken at the block's centre plane (z = 35.5 cm, max(|x|, |y|) from the block's axis); its CZT cuts on
//                the CZT event (entryE on the event's energy, npix on its pixels; otherE does not apply, as the
//                crystal's pixels are summed into one event). The same with the track within pointAltCm (5 cm) instead
//                of the profile's: in the text only.
// The Al signal, for each view: the cosmic band's mu- stops in the block (8 depth bins of 5 mm) and in Al2 (2 x 2 cm
// cells) that carry the view's tag, per day, times what the CZT sees per stop at that depth or in that cell (the block
// and plate bands, whose stops are even, so each bin holds its share of them). The cosmic band's own mu- stops in the
// block and in Al2 are left out of its background (they are the signal); their own CZT counts in the windows check the
// prediction for those same stops. The uncertainty of S: the Poisson spread of the cosmic stops in each bin, on the
// window's counts per stop of that bin (prompt for every tag), scaled to the peak.
// Outputs in outDir (default <dir>/analysis): czt_al_block.txt and .root, and one plot per file (.png, .pdf), the
// counts of the simulated cosmic time (30.1 days):
//   czt_block_response     the CZT's events per mu- stop, in the block and in Al2
//   czt_block_depth_yield  the Al K and L peaks per stop in the block, by the stop's depth
//   czt_block_stop_depth   where the cosmic mu- stop in the block, for each tag
//   czt_block_alone        the CZT alone
//   czt_block_tof          TOF coincidences
//   czt_block_slow         slow-muon coincidences (their own muons: the TOF view's shape, scaled)
//   czt_block_profile      the cut profile's coincidences
// Run in the work folder after the jobs (about 15 minutes, one thread, < 1 GB):
//   root -l -b -q 'analysis/czt_al_block.C+("output/czt/czt_al_block_gap1cm")'
#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TNamed.h>
#include <TPaveText.h>
#include <TRandom3.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include "CutProfile.h"

namespace czt_block {
const double kBinKeV = 0.5, kMaxKeV = 3000.;
const int kBins = int(kMaxKeV / kBinKeV);
const double kMip = 1.21;                     // MeV in 6 mm of plastic for a minimum-ionising muon
const double kFloorKg = 110. * 110. * 30. * 2.3 / 1000.;
const double kRadonBq = 50. * 0.7147;
const double kC = 29.9792458;                 // cm/ns
const double kMuonMass = 105.6584;            // MeV
// the block (the target volume "Target") and Al2 ("FrameworkAlPhys2") as condor/czt_al_block_submit.sh builds them (cm)
const double kBlockTop = 37.5, kBlockPlane = 35.5, kDepthBin = 0.5;
const int kDepthBins = 8;
const double kPlateHalfX = 31., kPlateHalfY = 40., kCell = 2.;
const int kCellsX = 31, kCellsY = 40, kCells = kCellsX * kCellsY;
// the TOF stations as DetectorConstruction.cc builds them (as muonic_xray_stack_skim.C): the top and middle planes,
// bars of 40 cm, 4 cm wide with their centres at -16 ... +16 cm across them, the middle ones along y, the top ones along x
const double kStationZ[2] = {70.1, 40.1};
const double kBarHalfLength = 20.;
double BarCentre(int bar) { return -16. + 4. * bar; }
enum { kAlone, kTof, kSlow, kProf, kProfAlt, kViews };

int DepthBin(double z) { return std::max(0, std::min(kDepthBins - 1, int(std::floor((kBlockTop - z) / kDepthBin)))); }
int CellBin(double x, double y)
{
  const int ix = std::max(0, std::min(kCellsX - 1, int(std::floor((x + kPlateHalfX) / kCell))));
  const int iy = std::max(0, std::min(kCellsY - 1, int(std::floor((y + kPlateHalfY) / kCell))));
  return ix * kCellsY + iy;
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
std::string MacroValue(const std::string& file, const std::string& key)
{
  std::ifstream in(file);
  std::string l;
  while (std::getline(in, l))
    if (l.rfind(key + " ", 0) == 0) return l.substr(key.size() + 1);
  return "";
}
double RunSum(TTree* run, const char* what)
{
  double s = 0.;
  run->Draw(what, "", "goff");
  for (Long64_t i = 0; i < run->GetSelectedRows(); ++i) s += run->GetV1()[i];
  return s;
}
TH1D* NewHist(const char* name)
{
  auto h = new TH1D(name, ";energy in the CZT (keV);events", kBins, 0., kMaxKeV);
  h->SetDirectory(nullptr);
  return h;
}
TH1D* Copy(const TH1D* h, const char* name)
{
  auto c = dynamic_cast<TH1D*>(h->Clone(name));
  c->SetDirectory(nullptr);
  return c;
}
double InWindow(const TH1D* h, double lo, double hi)
{
  return h->Integral(h->GetXaxis()->FindFixBin(lo + 1e-6), h->GetXaxis()->FindFixBin(hi - 1e-6));
}
double Significance(double s, double b)   // Poisson counting with b known; b of 0 is taken as 1e-3 events
{
  if (s <= 0.) return 0.;
  b = std::max(b, 1e-3);
  return std::sqrt(2. * ((s + b) * std::log(1. + s / b) - s));
}
// a smooth background in [lo, hi]: the band [bLo, bHi] without [xLo, xHi] (the line's +-3 sigma), per keV x the width
double SideBand(const TH1D* h, double lo, double hi, double bLo, double bHi, double xLo, double xHi)
{
  const double n = InWindow(h, bLo, bHi) - InWindow(h, xLo, xHi), width = (bHi - bLo) - (xHi - xLo);
  return width > 0. ? n / width * (hi - lo) : 0.;
}
double DaysTo(double z, double s, double b)   // the days until s over b (both per day) reach the significance z
{
  double lo = 1e-3, hi = 1e9;
  if (Significance(hi * s, hi * b) < z) return -1.;
  for (int i = 0; i < 200; ++i) { const double m = std::sqrt(lo * hi); (Significance(m * s, m * b) < z ? lo : hi) = m; }
  return hi;
}

struct Hit { double e, t; int pix; };   // one pixel's hit, smeared
}  // namespace czt_block

void czt_al_block(const char* dir = "output/czt/czt_al_block_gap1cm", const char* outDir = "", const char* profileName = "czt",
                  double pointAltCm = 5., double sigma1MeV = 5.874, double threshold = 20., double windowNs = 100.,
                  double sigmaTofNs = 0.35, double tofFwhmE = 0.10, double vEff = 15.)
{
  using namespace czt_block;
  gStyle->SetOptStat(0);
  TGaxis::SetMaxDigits(6);
  const std::string base = dir;
  const std::string out = std::string(outDir).empty() ? base + "/analysis" : std::string(outDir);
  CutProfile profile;
  if (!profile.Load(profileName)) return;
  CutProfile profileAlt = profile;
  profileAlt.range["track"] = {-1e9, pointAltCm};
  gSystem->mkdir(out.c_str(), true);
  TRandom3 random(20261204), measure(20261205);   // the CZT and the slow tag (as czt_al_xray.C); the measured TOF
  const double sigmaStation = sigmaTofNs / std::sqrt(2.), sigmaAlong = vEff * sigmaStation, sigmaBarE = tofFwhmE / 2.35482;
  const std::string viewName[kViews] = {"CZT alone", "TOF coincidence", "slow-muon tag", "profile " + profile.name,
                                        Form("profile, track %g cm", pointAltCm)};
  const char* viewKey[kViews] = {"alone", "tof", "slow", "profile", "profile_alt"};

  // the Al lines (Al K 2p -> 1s, 346.65 and 346.95 keV; L 3d -> 2p, 66.05 and 66.25 keV), their windows +-1.5 sigma and
  // side bands; a window counts whole 0.5 keV bins, as InWindow
  const double eK = (346.65 * 0.267 + 346.95 * 0.533) / 0.800, eL = (66.05 * 0.435 + 66.25 * 0.218) / 0.653;
  auto Sig = [&](double e) { return sigma1MeV * std::sqrt(e / 1000.); };
  struct Line { const char* name; double e, lo, hi, bLo, bHi; };
  const std::vector<Line> lines = {{"Al K (2p-1s)", eK, eK - 1.5 * Sig(eK), eK + 1.5 * Sig(eK), 280., 420.},
                                   {"Al L (3d-2p)", eL, eL - 1.5 * Sig(eL), eL + 1.5 * Sig(eL), 40., 110.}};
  const TAxis axis(kBins, 0., kMaxKeV);
  auto InLine = [&](double kev, const Line& l) {
    const int b = axis.FindFixBin(kev);
    return b >= axis.FindFixBin(l.lo + 1e-6) && b <= axis.FindFixBin(l.hi - 1e-6);
  };

  // the smeared CZT hits of the current event, from threshold up, in time order; the branches each band needs
  std::vector<double>*cztE = nullptr, *cztT = nullptr;
  std::vector<int>* cztPix = nullptr;
  std::vector<Hit> hits;
  std::vector<double> groups;
  std::vector<int> pixList;
  auto Hits = [&]() {
    hits.clear();
    for (size_t q = 0; q < cztE->size(); ++q) {
      const double eMeV = (*cztE)[q];
      if (eMeV <= 0.) continue;
      const double kev = 1000. * eMeV + random.Gaus(0., sigma1MeV * std::sqrt(eMeV));
      if (kev >= threshold) hits.push_back({kev, (*cztT)[q], (*cztPix)[q]});
    }
    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) { return a.t < b.t; });
  };
  auto SumNear = [&](double t0, int& pixels) {   // the hits within +-window of t0, and the pixels they are in
    double s = 0.;
    pixList.clear();
    for (const Hit& h : hits)
      if (std::fabs(h.t - t0) <= windowNs) {
        s += h.e;
        if (std::find(pixList.begin(), pixList.end(), h.pix) == pixList.end()) pixList.push_back(h.pix);
      }
    pixels = pixList.size();
    return s;
  };
  auto GroupSums = [&]() {   // the CZT alone: groups of hits in time (the hits within 2 x window of the group's first)
    groups.clear();
    size_t i = 0;
    while (i < hits.size()) {
      const double t0 = hits[i].t;
      double s = 0.;
      while (i < hits.size() && hits[i].t - t0 <= 2. * windowNs) s += hits[i++].e;
      groups.push_back(s);
    }
  };
  auto CztKeeps = [](const CutProfile& p, double kev, int pixels) {   // the profile's CZT cuts on a summed event
    return p.Keeps("entryE", kev) && p.Keeps("npix", pixels) && p.Keeps("otherE", 0.);
  };
  auto CztBranches = [&](TTree* ev) {
    ev->SetBranchAddress("czt_e", &cztE);
    ev->SetBranchAddress("czt_t", &cztT);
    ev->SetBranchAddress("czt_pix", &cztPix);
  };

  // the block and Al2: the cosmic band's mu- stops per view and bin, then what the CZT sees per stop (block, plate bands)
  struct Source {
    std::string band;                      // "block" or "plate"
    int bins = 0;
    std::vector<std::vector<double>> n;    // the cosmic band's mu- stops per view and bin, in its simulated time
    double stops = 0.;                     // the band's simulated stops
    long events = 0, capAl = 0;            // its events with CZT energy, of them captured by Al
    TH1D *prompt = nullptr, *all = nullptr;   // the CZT per stop: within +-window of the stop, all groups in time
    TH1D* sig[kViews] = {};                // each view's signal per day
    TH1D* sigTofOne = nullptr;             // the TOF view's, one pixel only
    std::vector<double> win[2][2];         // the window's counts per bin: [prompt, groups][K, L]
    std::vector<TH1D*> promptBin;          // the prompt events per bin (the block's depths only)
  };
  Source block, plate;
  block.band = "block";
  block.bins = kDepthBins;
  plate.band = "plate";
  plate.bins = kCells;
  for (Source* s : {&block, &plate}) {
    s->n.assign(kViews, std::vector<double>(s->bins, 0.));
    for (auto& kind : s->win)
      for (auto& w : kind) w.assign(s->bins, 0.);
  }

  // ------------------------------------------------------------------ the cosmic band
  const std::string cosmicDir = base + "/cosmic";
  const std::vector<int> cosmicJobs = FinishedJobs(cosmicDir, "cosmic");
  if (cosmicJobs.empty()) { printf("no finished cosmic jobs in %s\n", cosmicDir.c_str()); return; }
  double live = 0., muons = 0.;
  long tagCount[kViews] = {}, plusBlock = 0;
  TH1D* own[kViews];   // the muons' own CZT events (not the signal's stops), per view
  for (int v = 0; v < kViews; ++v) own[v] = NewHist(Form("cosmic_%s", viewKey[v]));
  TH1D* ownTofOne = NewHist("cosmic_tof_onepixel");
  TH1D* direct[2][2];  // the cross-check: the cosmic band's own stops' CZT events: [block, Al2][alone, TOF]
  for (int q = 0; q < 2; ++q)
    for (int m = 0; m < 2; ++m) direct[q][m] = NewHist(Form("direct_%s_%s", q ? "plate" : "block", m ? "tof" : "alone"));
  int nRead = 0;
  for (int k : cosmicJobs) {
    TFile f(Form("%s/cosmic_%d.root", cosmicDir.c_str(), k));
    auto run = dynamic_cast<TTree*>(f.Get("run"));
    auto ev = dynamic_cast<TTree*>(f.Get("events"));
    if (!run || !ev) { printf("cosmic_%d.root: no run or events tree; skipped\n", k); continue; }
    live += RunSum(run, "live_time");
    muons += RunSum(run, "n_events");
    int pdg = 0, primTop = -1, primMid = -1;
    double endX = 0., endY = 0., endZ = 0., endKe = 0.;
    char endVol[128] = "";
    std::vector<int>*barSt = nullptr, *barId = nullptr;
    std::vector<double>*barE = nullptr, *barT = nullptr, *barX = nullptr, *barY = nullptr, *barZ = nullptr;
    ev->SetBranchStatus("*", 0);
    for (const char* b : {"pdg", "end_x", "end_y", "end_z", "end_ke", "end_vol", "prim_top", "prim_mid", "bar_st", "bar_id",
                          "bar_e", "bar_t", "bar_x", "bar_y", "bar_z", "czt_e", "czt_t", "czt_pix"})
      ev->SetBranchStatus(b, 1);
    ev->SetBranchAddress("pdg", &pdg);
    ev->SetBranchAddress("end_x", &endX);
    ev->SetBranchAddress("end_y", &endY);
    ev->SetBranchAddress("end_z", &endZ);
    ev->SetBranchAddress("end_ke", &endKe);
    ev->SetBranchAddress("end_vol", endVol);
    ev->SetBranchAddress("prim_top", &primTop);
    ev->SetBranchAddress("prim_mid", &primMid);
    ev->SetBranchAddress("bar_st", &barSt);
    ev->SetBranchAddress("bar_id", &barId);
    ev->SetBranchAddress("bar_e", &barE);
    ev->SetBranchAddress("bar_t", &barT);
    ev->SetBranchAddress("bar_x", &barX);
    ev->SetBranchAddress("bar_y", &barY);
    ev->SetBranchAddress("bar_z", &barZ);
    CztBranches(ev);
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
      ev->GetEntry(i);
      // the TOF and slow tags of czt_al_xray.C: the muon's own top and middle bars (true energies and points)
      int iTop = -1, iMid = -1;
      for (size_t b = 0; b < barSt->size(); ++b) {
        if ((*barSt)[b] == 0 && (*barId)[b] == primTop) iTop = b;
        if ((*barSt)[b] == 1 && (*barId)[b] == primMid) iMid = b;
      }
      const bool tof = iTop >= 0 && iMid >= 0 && (*barE)[iTop] >= 0.5 * kMip && (*barE)[iMid] >= 0.5 * kMip;
      bool slow = false;
      if (tof) {
        const double d = std::sqrt(std::pow((*barX)[iMid] - (*barX)[iTop], 2) + std::pow((*barY)[iMid] - (*barY)[iTop], 2) +
                                   std::pow((*barZ)[iMid] - (*barZ)[iTop], 2));
        const double delay = (*barT)[iMid] - (*barT)[iTop] - d / kC + random.Gaus(0., sigmaTofNs);
        slow = delay > 3. * sigmaTofNs && (*barE)[iMid] >= 1.8 * kMip;
      }
      // the profile's tag: the TOF as measured (muonic_xray_stack_skim.C's model), the track at the block's centre plane
      bool sHit[2] = {false, false};
      double sT[2] = {1e9, 1e9}, sE[2] = {0., 0.}, sAlong[2] = {0., 0.};
      int sBar[2] = {-1, -1};
      for (size_t b = 0; b < barSt->size(); ++b) {
        const int st = (*barSt)[b];
        if (st < 0 || st > 1) continue;
        const double measured = (*barE)[b] * (1. + sigmaBarE * measure.Gaus());
        if (measured <= 0.2) continue;
        sHit[st] = true;
        sT[st] = std::min(sT[st], (*barT)[b]);
        if (measured > sE[st]) { sE[st] = measured; sBar[st] = (*barId)[b]; sAlong[st] = st == 1 ? (*barY)[b] : (*barX)[b]; }
      }
      bool prof = false, profAlt = false;
      if (sHit[0] && sHit[1]) {
        double px[2], py[2];
        for (int st = 0; st < 2; ++st) {
          sT[st] += sigmaStation * measure.Gaus();
          const double along = std::max(-kBarHalfLength, std::min(kBarHalfLength, sAlong[st] + sigmaAlong * measure.Gaus()));
          px[st] = st == 1 ? BarCentre(sBar[st]) : along;
          py[st] = st == 1 ? along : BarCentre(sBar[st]);
        }
        if (std::fabs(sT[1] - sT[0]) < 20.) {   // the trigger
          const double dz = kStationZ[1] - kStationZ[0];
          const double slopeX = (px[1] - px[0]) / dz, slopeY = (py[1] - py[0]) / dz;
          const double path = std::sqrt(std::pow(px[1] - px[0], 2) + std::pow(py[1] - py[0], 2) + dz * dz);
          const double t = sT[1] - sT[0], beta = t > 0. ? path / (kC * t) : 1000.;
          const double tkin = beta < 1. ? kMuonMass * (1. / std::sqrt(1. - beta * beta) - 1.) : 1e5;
          const double xB = px[1] + slopeX * (kBlockPlane - kStationZ[1]), yB = py[1] + slopeY * (kBlockPlane - kStationZ[1]);
          const double track = std::max(std::fabs(xB), std::fabs(yB));
          const double zenith = std::atan(std::hypot(slopeX, slopeY)) * TMath::RadToDeg();
          auto TofKeeps = [&](const CutProfile& p) {
            return p.Keeps("track", track) && p.Keeps("zenith", zenith) && p.Keeps("topE", sE[0]) && p.Keeps("midE", sE[1]) &&
                   p.Keeps("tkin", tkin);
          };
          prof = TofKeeps(profile);
          profAlt = TofKeeps(profileAlt);
        }
      }
      const bool tag[kViews] = {true, tof, slow, prof, profAlt};
      for (int v = 1; v < kViews; ++v) tagCount[v] += tag[v];
      // the mu- stops of the signal
      const bool stopped = pdg == 13 && endKe <= 0.;
      const bool inBlock = stopped && std::strcmp(endVol, "Target") == 0;
      const bool inPlate = stopped && std::strcmp(endVol, "FrameworkAlPhys2") == 0;
      if (pdg == -13 && endKe <= 0. && std::strcmp(endVol, "Target") == 0) ++plusBlock;
      if (inBlock || inPlate) {
        Source& src = inBlock ? block : plate;
        const int bin = inBlock ? DepthBin(endZ) : CellBin(endX, endY);
        for (int v = 0; v < kViews; ++v)
          if (tag[v]) src.n[v][bin] += 1.;
      }
      if (cztE->empty()) continue;
      Hits();
      if (hits.empty()) continue;
      if (inBlock || inPlate) {   // the signal's own stops: the cross-check, not the background
        TH1D** d = direct[inBlock ? 0 : 1];
        GroupSums();
        for (double s : groups) d[0]->Fill(s);
        int pixels = 0;
        const double s = tof ? SumNear((*barT)[iMid], pixels) : 0.;
        if (s > 0.) d[1]->Fill(s);
        continue;
      }
      GroupSums();
      for (double s : groups) own[kAlone]->Fill(s);
      if (tof) {
        int pixels = 0;
        const double s = SumNear((*barT)[iMid], pixels);
        if (s > 0.) {
          own[kTof]->Fill(s);
          if (pixels == 1) ownTofOne->Fill(s);
          if (slow) own[kSlow]->Fill(s);
        }
      }
      if (prof || profAlt) {
        int pixels = 0;
        const double s = SumNear(sT[1], pixels);
        if (s > 0. && prof && CztKeeps(profile, s, pixels)) own[kProf]->Fill(s);
        if (s > 0. && profAlt && CztKeeps(profileAlt, s, pixels)) own[kProfAlt]->Fill(s);
      }
    }
    if (++nRead % 25 == 0) { printf("cosmic: %d of %zu jobs read\n", nRead, cosmicJobs.size()); fflush(stdout); }
  }
  if (live <= 0.) { printf("no cosmic live time in %s\n", cosmicDir.c_str()); return; }
  const double perDay = 86400. / live, days = live / 86400.;
  printf("cosmic: %zu jobs, %.4g muons, %.4g s (%.3f days); TOF tags %.3f /s, slow %.4g /s, profile %.4g /s\n",
         cosmicJobs.size(), muons, live, days, tagCount[kTof] / live, tagCount[kSlow] / live, tagCount[kProf] / live);

  // ------------------------------------------------------------------ the block and plate bands: the CZT per mu- stop
  // every stop's events go into each view's signal, weighted by the cosmic stops with that view's tag in the stop's bin,
  // per day, over the band's stops in that bin
  auto ReadStops = [&](Source& src) {
    const std::string bandDir = base + "/" + src.band;
    const std::vector<int> jobs = FinishedJobs(bandDir, src.band.c_str());
    for (int k : jobs) {
      TFile f(Form("%s/%s_%d.root", bandDir.c_str(), src.band.c_str(), k));
      if (auto run = dynamic_cast<TTree*>(f.Get("run"))) src.stops += RunSum(run, "n_events");
    }
    if (src.stops <= 0.) { printf("no finished %s job in %s\n", src.band.c_str(), bandDir.c_str()); return false; }
    const double perBin = src.stops / src.bins;
    std::vector<double> w[kViews];
    for (int v = 0; v < kViews; ++v) {
      w[v].resize(src.bins);
      for (int b = 0; b < src.bins; ++b) w[v][b] = src.n[v][b] * perDay / perBin;
    }
    src.prompt = NewHist(Form("%s_prompt", src.band.c_str()));
    src.all = NewHist(Form("%s_all", src.band.c_str()));
    for (int v = 0; v < kViews; ++v) src.sig[v] = NewHist(Form("signal_%s_%s", src.band.c_str(), viewKey[v]));
    src.sigTofOne = NewHist(Form("signal_%s_tof_onepixel", src.band.c_str()));
    if (src.band == "block")
      for (int b = 0; b < src.bins; ++b) src.promptBin.push_back(NewHist(Form("block_prompt_depth%d", b)));
    for (int k : jobs) {
      TFile f(Form("%s/%s_%d.root", bandDir.c_str(), src.band.c_str(), k));
      auto ev = dynamic_cast<TTree*>(f.Get("events"));
      if (!ev) continue;
      int capZ = 0;
      double x0 = 0., y0 = 0., z0 = 0.;
      ev->SetBranchStatus("*", 0);
      for (const char* b : {"cap_z", "x0", "y0", "z0", "czt_e", "czt_t", "czt_pix"}) ev->SetBranchStatus(b, 1);
      ev->SetBranchAddress("cap_z", &capZ);
      ev->SetBranchAddress("x0", &x0);
      ev->SetBranchAddress("y0", &y0);
      ev->SetBranchAddress("z0", &z0);
      CztBranches(ev);
      for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
        ev->GetEntry(i);
        ++src.events;
        if (capZ == 13) ++src.capAl;
        const int b = src.band == "block" ? DepthBin(z0) : CellBin(x0, y0);
        Hits();
        if (hits.empty()) continue;
        GroupSums();
        for (double s : groups) {
          src.all->Fill(s);
          src.sig[kAlone]->Fill(s, w[kAlone][b]);
          for (int li = 0; li < 2; ++li) if (InLine(s, lines[li])) src.win[1][li][b] += 1.;
        }
        int pixels = 0;
        const double s = SumNear(0., pixels);   // the mu- is at rest at t = 0
        if (s <= 0.) continue;
        src.prompt->Fill(s);
        if (!src.promptBin.empty()) src.promptBin[b]->Fill(s);
        for (int li = 0; li < 2; ++li) if (InLine(s, lines[li])) src.win[0][li][b] += 1.;
        src.sig[kTof]->Fill(s, w[kTof][b]);
        src.sig[kSlow]->Fill(s, w[kSlow][b]);
        if (pixels == 1) src.sigTofOne->Fill(s, w[kTof][b]);
        if (CztKeeps(profile, s, pixels)) src.sig[kProf]->Fill(s, w[kProf][b]);
        if (CztKeeps(profileAlt, s, pixels)) src.sig[kProfAlt]->Fill(s, w[kProfAlt][b]);
      }
    }
    return true;
  };
  if (!ReadStops(block) || !ReadStops(plate)) return;

  // ------------------------------------------------------------------ the room: floor and radon, per day
  TH1D* floorH = NewHist("room_floor");
  TH1D* radonH = NewHist("room_radon");
  auto ReadRoom = [&](TTree* ev, TH1D* h) {
    ev->SetBranchStatus("*", 0);
    for (const char* b : {"czt_e", "czt_t", "czt_pix"}) ev->SetBranchStatus(b, 1);
    CztBranches(ev);
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
      ev->GetEntry(i);
      Hits();
      GroupSums();
      for (double s : groups) h->Fill(s);
    }
  };
  struct Nuclide { int z, a; const char* name; double bqKg; double events = 0.; TH1D* h = nullptr; };
  std::vector<Nuclide> nuclides = {{92, 238, "U-238", 40.}, {90, 232, "Th-232", 30.}, {19, 40, "K-40", 400.},
                                   {92, 235, "U-235", 40. * 568.5 / 12355.}};
  for (Nuclide& n : nuclides) n.h = NewHist(Form("floor_%s", n.name));
  const std::string floorDir = base + "/floor";
  for (int k : FinishedJobs(floorDir, "floor")) {
    const std::string ionLine = MacroValue(Form("%s/log/job%d.mac", floorDir.c_str(), k), "/gps/ion");
    int z = 0, a = 0;
    sscanf(ionLine.c_str(), "%d %d", &z, &a);
    Nuclide* nu = nullptr;
    for (Nuclide& n : nuclides) if (n.z == z && n.a == a) nu = &n;
    if (!nu) { printf("floor job %d: an unknown source %s; skipped\n", k, ionLine.c_str()); continue; }
    TFile f(Form("%s/floor_%d.root", floorDir.c_str(), k));
    auto run = dynamic_cast<TTree*>(f.Get("run"));
    auto ev = dynamic_cast<TTree*>(f.Get("events"));
    if (!run || !ev) continue;
    nu->events += RunSum(run, "n_events");
    ReadRoom(ev, nu->h);
  }
  for (Nuclide& n : nuclides)
    if (n.events > 0.) { n.h->Scale(n.bqKg * kFloorKg * 86400. / n.events); floorH->Add(n.h); }
    else printf("no floor decays of %s: the room background lacks it\n", n.name);
  double radonChains = 0.;
  const std::string radonDir = base + "/radon";
  for (int k : FinishedJobs(radonDir, "radon")) {
    TFile f(Form("%s/radon_%d.root", radonDir.c_str(), k));
    auto run = dynamic_cast<TTree*>(f.Get("run"));
    auto ev = dynamic_cast<TTree*>(f.Get("events"));
    if (!run || !ev) continue;
    radonChains += RunSum(run, "n_events");
    ReadRoom(ev, radonH);
  }
  if (radonChains > 0.) radonH->Scale(kRadonBq * 86400. / radonChains);

  // ------------------------------------------------------------------ the views per day
  for (TH1D* h : own) h->Scale(perDay);
  ownTofOne->Scale(perDay);
  TH1D* room = Copy(floorH, "room");
  room->Add(radonH);
  TH1D* aloneBkg = Copy(room, "alone_background");
  aloneBkg->Add(own[kAlone]);
  TH1D* chance[kViews] = {};   // the CZT-alone rate (room and muons, per s) x the tag's rate x the window's width
  for (int v = 1; v < kViews; ++v) {
    chance[v] = Copy(aloneBkg, Form("chance_%s", viewKey[v]));
    chance[v]->Scale(tagCount[v] / live * 2. * windowNs * 1e-9);
  }
  TH1D* signal[kViews];
  for (int v = 0; v < kViews; ++v) {
    signal[v] = Copy(block.sig[v], Form("signal_%s", viewKey[v]));
    signal[v]->Add(plate.sig[v]);
  }
  TH1D* signalTofOne = Copy(block.sigTofOne, "signal_tof_onepixel");
  signalTofOne->Add(plate.sigTofOne);
  // the slow view's own muons: its simulated events at any energy x the TOF view's share in each window (side bands)
  const double allTof = own[kTof]->Integral(0, kBins + 1), allSlow = own[kSlow]->Integral(0, kBins + 1), nSlow = allSlow / perDay;
  const double slowHi = TMath::ChisquareQuantile(0.9, 2. * (std::round(nSlow) + 1.)) / 2. * perDay;   // 90% upper bound
  TH1D* slowEst = Copy(own[kTof], "cosmic_slow_estimate");
  slowEst->Scale(allTof > 0. ? allSlow / allTof : 0.);
  TH1D* muonBkg[kViews] = {own[kAlone], own[kTof], slowEst, own[kProf], own[kProfAlt]};
  TH1D* other[kViews] = {room, chance[kTof], chance[kSlow], chance[kProf], chance[kProfAlt]};
  const char* otherName[kViews] = {"room", "chance", "chance", "chance", "chance"};

  // ------------------------------------------------------------------ the numbers
  std::ofstream txt(out + "/czt_al_block.txt");
  char buf[1024];
  txt << "The 11 x 11 pixel CZT (22 x 22 x 10 mm) 1 cm under a 5 x 5 x 4 cm Al block (G4_Al) hung under Al2: " << base << "\n";
  snprintf(buf, sizeof buf, "  resolution sigma %.3f keV at 1 MeV (FWHM %.2f%% at 662 keV), threshold %g keV, window +-%g ns, TOF "
           "resolution %g ns\n", sigma1MeV, 100. * 2.3548 * sigma1MeV * std::sqrt(0.662) / 662., threshold, windowNs, sigmaTofNs);
  txt << buf;
  snprintf(buf, sizeof buf, "  profile %s (%s): %s; the track at the block's centre plane (z = %.1f cm); the measured TOF with "
           "bar energies %g%% FWHM, station times %.3f ns, along the bars %.2f cm (vEff %g cm/ns); also with the track within %g cm\n",
           profile.name.c_str(), profile.path.c_str(), profile.Describe("CZT").c_str(), kBlockPlane, 100. * tofFwhmE,
           sigmaStation, sigmaAlong, vEff, pointAltCm);
  txt << buf;
  snprintf(buf, sizeof buf, "  simulated: cosmic %zu jobs, %.4g muons = %.3f days; mu- stops in the block %.4g (events with CZT energy "
           "%ld, caught by Al %.2f%%), in Al2 %.4g (%ld, %.2f%%); floor decays U-238 %.3g, Th-232 %.3g, K-40 %.3g, U-235 %.3g "
           "(%.4f day); radon %.3g chains (%.3f days)\n", cosmicJobs.size(), muons, days, block.stops, block.events,
           100. * block.capAl / std::max<long>(1, block.events), plate.stops, plate.events,
           100. * plate.capAl / std::max<long>(1, plate.events), nuclides[0].events, nuclides[1].events, nuclides[2].events,
           nuclides[3].events, nuclides[0].events / (nuclides[0].bqKg * kFloorKg * 86400.), radonChains,
           radonChains / (kRadonBq * 86400.));
  txt << buf;
  auto Total = [](const std::vector<double>& v) { double s = 0.; for (double x : v) s += x; return s; };
  txt << "\nmu- stopping per day (the cosmic band), all / TOF tag / slow tag / " << viewName[kProf] << " / " << viewName[kProfAlt] << ":\n";
  for (Source* src : {&block, &plate}) {
    std::string row = src == &block ? "  in the block:" : "  in Al2:      ";
    for (int v = 0; v < kViews; ++v) {
      const double n = Total(src->n[v]);
      row += Form(" %s%.4g +- %.2g", v ? "/ " : "", n * perDay, std::sqrt(n) * perDay);
    }
    txt << row << "\n";
  }
  snprintf(buf, sizeof buf, "  mu+ stopping in the block: %.4g per day (no X-rays; their decays are in the muons' background)\n",
           plusBlock * perDay);
  txt << buf;
  snprintf(buf, sizeof buf, "  tag rates: TOF %.3f /s, slow %.4g /s, %s %.4g /s, %s %.4g /s; the CZT alone: room %.3f /s (floor %.3f, "
           "radon %.4f), muons %.4f /s\n", tagCount[kTof] / live, tagCount[kSlow] / live, viewName[kProf].c_str(),
           tagCount[kProf] / live, viewName[kProfAlt].c_str(), tagCount[kProfAlt] / live, room->Integral() / 86400.,
           floorH->Integral() / 86400., radonH->Integral() / 86400., own[kAlone]->Integral() / 86400.);
  txt << buf;
  auto Peak = [&](const TH1D* h, const Line& l) {   // the window minus the continuum under the line (side bands)
    const double x = 3. * Sig(l.e);
    return InWindow(h, l.lo, l.hi) - SideBand(h, l.lo, l.hi, l.bLo, l.bHi, l.e - x, l.e + x);
  };
  for (Source* src : {&block, &plate}) {
    snprintf(buf, sizeof buf, "  the CZT per mu- stop %s: prompt events %.4g; in the K window %.3g (peak %.3g), in the L window %.3g "
             "(peak %.3g)\n", src == &block ? "in the block" : "in Al2", src->prompt->Integral() / src->stops,
             InWindow(src->prompt, lines[0].lo, lines[0].hi) / src->stops, Peak(src->prompt, lines[0]) / src->stops,
             InWindow(src->prompt, lines[1].lo, lines[1].hi) / src->stops, Peak(src->prompt, lines[1]) / src->stops);
    txt << buf;
  }
  txt << "\nthe block by depth (5 mm bins from its top face, which touches Al2; the CZT is 1 cm under its bottom face): the cosmic "
         "mu- stops in the simulated " << Form("%.2f", days) << " days (all / TOF / slow / profile / profile, track "
      << pointAltCm << " cm) | the CZT per stop: K peak, L peak\n";
  const double perDepth = block.stops / kDepthBins;
  for (int b = 0; b < kDepthBins; ++b) {
    snprintf(buf, sizeof buf, "  %.1f-%.1f cm: %5.0f / %5.0f / %3.0f / %5.0f / %5.0f | K %.4f  L %.4f\n", b * kDepthBin,
             (b + 1) * kDepthBin, block.n[kAlone][b], block.n[kTof][b], block.n[kSlow][b], block.n[kProf][b], block.n[kProfAlt][b],
             Peak(block.promptBin[b], lines[0]) / perDepth, Peak(block.promptBin[b], lines[1]) / perDepth);
    txt << buf;
  }
  txt << "\ncounts in the windows (+-1.5 sigma), per day, per 30 days and per year: S the Al peak (the stops bands' window minus "
         "their own continuum under the line), +- the cosmic stops' Poisson spread, with the block's share of it; B = that "
         "continuum + the muons' own background + the room or chance part, the continua per day from side bands (K 280-420, "
         "L 40-110 keV without the line's +-3 sigma); Z the significance of S over B; the days until Z = 3 and until 10 peak "
         "counts\n";
  snprintf(buf, sizeof buf, "  the slow view's own muons: %.0f simulated event(s) at any energy, %.3g per day (90%% upper bound %.3g), x "
           "the TOF view's share in the window\n", nSlow, allSlow, slowHi);
  txt << buf;
  double viewS[kViews][2] = {}, viewB[kViews][2] = {};   // per day, for the plots
  for (int v = 0; v < kViews; ++v)
    for (size_t li = 0; li < lines.size(); ++li) {
      const Line& l = lines[li];
      const double x = 3. * Sig(l.e);
      auto Under = [&](const TH1D* h) { return SideBand(h, l.lo, l.hi, l.bLo, l.bHi, l.e - x, l.e + x); };
      const double cont = Under(signal[v]), s = InWindow(signal[v], l.lo, l.hi) - cont;
      double err2 = 0., sBlock = 0.;
      for (Source* src : {&block, &plate}) {
        const double w = InWindow(src->sig[v], l.lo, l.hi), sSrc = w - Under(src->sig[v]);
        if (src == &block) sBlock = sSrc;
        const int kind = v == kAlone ? 1 : 0;
        const double perBin = src->stops / src->bins;
        double var = 0.;
        for (int b = 0; b < src->bins; ++b) var += src->n[v][b] * std::pow(perDay * src->win[kind][li][b] / perBin, 2);
        if (w > 0.) err2 += var * std::pow(sSrc / w, 2);
      }
      const double bm = Under(muonBkg[v]), bo = InWindow(other[v], l.lo, l.hi), b = cont + bm + bo;
      const double raw = InWindow(own[v], l.lo, l.hi) / perDay;
      viewS[v][li] = s;
      viewB[v][li] = b;
      snprintf(buf, sizeof buf, "  %-20s %-13s %6.1f-%6.1f keV | per day: S %.4g +- %.2g (block %.0f%%); B: continuum %.3g, muons %.3g "
               "(%.0f simulated in the window), %s %.3g | 30 days: S %.3g B %.3g Z %.2f | year: S %.3g B %.3g Z %.2f | Z = 3 after "
               "%.3g days, 10 peak counts after %.3g days\n", viewName[v].c_str(), l.name, l.lo, l.hi, s, std::sqrt(err2),
               s > 0. ? 100. * sBlock / s : 0., cont, bm, raw, otherName[v], bo, 30. * s, 30. * b, Significance(30. * s, 30. * b),
               365. * s, 365. * b, Significance(365. * s, 365. * b), DaysTo(3., s, b), s > 0. ? 10. / s : -1.);
      txt << buf;
      if (v == kSlow) {   // with the slow muons' own at their 90% upper bound
        const double up = cont + (allTof > 0. ? Under(own[kTof]) / allTof * slowHi : 0.) + bo;
        snprintf(buf, sizeof buf, "  %-34s with the slow muons' own at the 90%% bound: B %.3g per day | 30 days: B %.3g Z %.2f | "
                 "year: B %.3g Z %.2f | Z = 3 after %.3g days\n", l.name, up, 30. * up, Significance(30. * s, 30. * up), 365. * up,
                 Significance(365. * s, 365. * up), DaysTo(3., s, up));
        txt << buf;
      }
    }
  snprintf(buf, sizeof buf, "  (one simulated count of the muons' background is %.3g per day)\n", perDay);
  txt << buf;
  snprintf(buf, sizeof buf, "\ncross-check: the cosmic band's own mu- stops, their CZT counts in the windows in the simulated %.2f days, "
           "against the prediction for the same stops (the stops bands' counts per stop in each bin):\n", days);
  txt << buf;
  for (int q = 0; q < 2; ++q)
    for (int m = 0; m < 2; ++m)
      for (size_t li = 0; li < lines.size(); ++li) {
        const Source& src = q == 0 ? block : plate;
        const int v = m == 0 ? kAlone : kTof, kind = m == 0 ? 1 : 0;
        const double perBin = src.stops / src.bins;
        double pred = 0.;
        for (int b = 0; b < src.bins; ++b) pred += src.n[v][b] * src.win[kind][li][b] / perBin;
        const double got = InWindow(direct[q][m], lines[li].lo, lines[li].hi);
        snprintf(buf, sizeof buf, "  stops in %-9s %-15s %-13s: simulated %4.0f (+- %4.1f), predicted %6.1f\n",
                 q == 0 ? "the block" : "Al2", m == 0 ? "CZT alone" : "TOF coincidence", lines[li].name, got, std::sqrt(got), pred);
        txt << buf;
      }
  txt << "\none-pixel events only (the photon absorbed in one pixel), TOF view, per year, all counts in the windows:\n";
  for (const Line& l : lines) {
    snprintf(buf, sizeof buf, "  %-13s one pixel: Al %.3g, muons %.3g | all pixels: Al %.3g, muons %.3g\n", l.name,
             365. * InWindow(signalTofOne, l.lo, l.hi), 365. * InWindow(ownTofOne, l.lo, l.hi), 365. * InWindow(signal[kTof], l.lo, l.hi),
             365. * InWindow(own[kTof], l.lo, l.hi));
    txt << buf;
  }
  txt.close();
  {
    TFile fo((out + "/czt_al_block.root").c_str(), "RECREATE");
    for (Source* src : {&block, &plate}) {
      src->prompt->Write();
      src->all->Write();
      for (TH1D* h : src->sig) h->Write();
      for (TH1D* h : src->promptBin) h->Write();
    }
    for (int v = 0; v < kViews; ++v) { signal[v]->Write(); own[v]->Write(); if (chance[v]) chance[v]->Write(); }
    for (TH1D* h : {room, floorH, radonH, slowEst, direct[0][0], direct[0][1], direct[1][0], direct[1][1]}) h->Write();
    for (Nuclide& n : nuclides) n.h->Write();
    TNamed("settings", Form("sigma1MeV %g threshold %g windowNs %g sigmaTofNs %g profile %s pointAltCm %g; histograms per day "
                            "(signal_*, cosmic_*, chance_*, room*), per simulated stop (block_*, plate_*: counts of %.4g and %.4g "
                            "stops), counts of the simulated %.4f days (direct_*)", sigma1MeV, threshold, windowNs, sigmaTofNs,
                            profile.name.c_str(), pointAltCm, block.stops, plate.stops, days)).Write();
  }

  // ------------------------------------------------------------------ the plots, in the simulated cosmic time
  const double plotDays = days;
  auto Title = [](const char* text) {
    TLatex t;
    t.SetNDC(); t.SetTextSize(0.036); t.SetTextAlign(22); t.SetTextFont(42);
    t.DrawLatex(0.53, 0.955, text);
  };
  auto Save = [&](TCanvas* c, const char* name) {
    c->Print((out + "/" + name + ".png").c_str());
    c->Print((out + "/" + name + ".pdf").c_str());
  };
  auto Draw = [&](TH1D* h, double scale, int rebin, int color, int style, int width, const char* opt) {
    auto c = dynamic_cast<TH1D*>(h->Clone(Form("%s_draw_%d", h->GetName(), rebin)));
    c->SetDirectory(nullptr);
    c->Scale(scale);
    c->Rebin(rebin);
    c->SetLineColor(color); c->SetLineStyle(style); c->SetLineWidth(width);
    c->Draw(opt);
    return c;
  };
  auto Marks = [&](double yLo, double yHi) {   // the Al lines
    TLine l;
    l.SetLineStyle(3); l.SetLineColor(kGray + 2);
    for (const Line& li : lines) l.DrawLine(li.e, yLo, li.e, yHi);
  };
  auto Legend = [](double x1, double y1, double x2, double y2) {
    auto leg = new TLegend(x1, y1, x2, y2);
    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextSize(0.034); leg->SetTextFont(42);
    return leg;
  };
  auto Canvas = [](const char* name, bool logy) {
    auto c = new TCanvas(name, "", 1300, 850);
    c->SetLogy(logy); c->SetLeftMargin(0.1); c->SetRightMargin(0.03); c->SetTopMargin(0.09); c->SetBottomMargin(0.11);
    return c;
  };
  // the response per stop: the block and Al2
  {
    auto c = Canvas("c_resp", true);
    TH1D* hb = Draw(block.prompt, 1. / block.stops, 2, kRed + 1, 1, 2, "hist");
    hb->Scale(1. / hb->GetBinWidth(1));
    TH1D* hp = Draw(plate.prompt, 1. / plate.stops, 2, kAzure + 2, 1, 2, "hist same");
    hp->Scale(1. / hp->GetBinWidth(1));
    hb->GetXaxis()->SetRangeUser(20., 500.);
    hb->GetYaxis()->SetTitle("events per stopped negative muon per keV");
    double low = 1e30;
    for (int b = 1; b <= hp->GetNbinsX(); ++b)
      if (hp->GetBinContent(b) > 0. && hp->GetBinCenter(b) > 20. && hp->GetBinCenter(b) < 500.) low = std::min(low, hp->GetBinContent(b));
    hb->SetMinimum(0.5 * low);
    hb->SetMaximum(30. * hb->GetMaximum());
    TLatex t;
    t.SetTextSize(0.034); t.SetTextFont(42); t.SetTextAlign(21); t.SetTextColor(kGray + 3);
    auto Top = [&](double e) {   // the highest bin within 5 keV of a line, for its label
      double y = hb->GetMinimum();
      for (int b = hb->FindBin(e - 5.); b <= hb->FindBin(e + 5.); ++b) y = std::max(y, hb->GetBinContent(b));
      return 1.5 * y;
    };
    t.DrawLatex(eK, Top(eK), "Al K 346.9 keV");
    t.DrawLatex(eL, Top(eL), "Al L 66.1 keV");
    auto leg = Legend(0.44, 0.79, 0.96, 0.89);
    leg->AddEntry(hb, "stops in the block (5 x 5 x 4 cm)", "l");
    leg->AddEntry(hp, "stops anywhere in Al2 (62 x 80 cm)", "l");
    leg->Draw();
    Title(Form("What the CZT sees per stopped negative muon (prompt; %.3g and %.3g simulated)", block.stops, plate.stops));
    Save(c, "czt_block_response");
  }
  // the Al peaks per stop in the block, by the stop's depth
  {
    auto c = Canvas("c_depth_yield", false);
    TGraphErrors* g[2];
    double top = 0.;
    for (int li = 0; li < 2; ++li) {
      g[li] = new TGraphErrors();
      for (int b = 0; b < kDepthBins; ++b) {
        const double y = Peak(block.promptBin[b], lines[li]) / perDepth;
        const double ey = std::sqrt(InWindow(block.promptBin[b], lines[li].lo, lines[li].hi)) / perDepth;
        g[li]->SetPoint(b, (b + 0.5) * kDepthBin, y);
        g[li]->SetPointError(b, 0., ey);
        top = std::max(top, y + ey);
      }
      g[li]->SetMarkerStyle(li ? 21 : 20);
      g[li]->SetMarkerSize(1.4);
      g[li]->SetMarkerColor(li ? kAzure + 2 : kRed + 1);
      g[li]->SetLineColor(li ? kAzure + 2 : kRed + 1);
    }
    auto frame = new TH1D("frame_depth_yield", ";depth of the stop below the block's top face (cm);Al peak counts per stopped negative muon",
                          1, 0., 4.);
    frame->SetDirectory(nullptr);
    frame->SetMinimum(0.);
    frame->SetMaximum(1.35 * top);
    frame->Draw("axis");
    for (TGraphErrors* gr : g) gr->Draw("p");
    TLatex note;
    note.SetNDC(); note.SetTextSize(0.034); note.SetTextFont(42); note.SetTextColor(kGray + 3);
    note.DrawLatex(0.135, 0.72, "0: the top face, under Al2; 4 cm: the bottom face, 1 cm above the CZT");
    auto leg = Legend(0.13, 0.78, 0.60, 0.89);
    leg->AddEntry(g[0], "Al K 346.9 keV", "p");
    leg->AddEntry(g[1], "Al L 66.1 keV", "p");
    leg->Draw();
    Title("Al peaks per negative muon stopping in the block, by the stop's depth");
    Save(c, "czt_block_depth_yield");
  }
  // where the cosmic mu- stop in the block, per tag (the simulated counts)
  {
    auto c = Canvas("c_stop_depth", true);
    const int show[4] = {kAlone, kTof, kProf, kSlow};
    const int color[4] = {kBlack, kGreen + 3, kRed + 1, kAzure + 2}, marker[4] = {20, 21, 22, 23};
    const char* label[4] = {"all", "TOF tag", "profile", "slow-muon tag"};
    double top = 1.;
    for (int b = 0; b < kDepthBins; ++b) top = std::max(top, block.n[kAlone][b]);
    auto frame = new TH1D("frame_stop_depth", ";depth of the stop below the block's top face (cm);negative muons stopping per 5 mm",
                          1, 0., 4.);
    frame->SetDirectory(nullptr);
    frame->SetMinimum(0.5);
    frame->SetMaximum(30. * top);
    frame->Draw("axis");
    auto leg = Legend(0.13, 0.74, 0.70, 0.89);
    for (int j = 0; j < 4; ++j) {
      auto g = new TGraphErrors();
      for (int b = 0; b < kDepthBins; ++b) {
        const double n = block.n[show[j]][b];
        if (n <= 0.) continue;
        const int p = g->GetN();
        g->SetPoint(p, (b + 0.5) * kDepthBin, n);
        g->SetPointError(p, 0., std::sqrt(n));
      }
      g->SetMarkerStyle(marker[j]); g->SetMarkerSize(1.4); g->SetMarkerColor(color[j]); g->SetLineColor(color[j]);
      if (g->GetN() > 0) g->Draw("p");
      leg->AddEntry(g, j == 2 ? Form("profile %s (track within %g cm)", profile.name.c_str(), profile.Hi("track")) : label[j], "p");
    }
    leg->Draw();
    Title(Form("Where the cosmic negative muons stop in the block, %.1f simulated days", plotDays));
    Save(c, "czt_block_stop_depth");
  }
  // the CZT alone
  {
    auto c = Canvas("c_alone", true);
    TH1D* total = Copy(aloneBkg, "alone_total");
    total->Add(signal[kAlone]);
    TH1D* t = Draw(total, plotDays, 4, kBlack, 1, 2, "hist");
    t->GetXaxis()->SetRangeUser(20., 500.);
    t->GetYaxis()->SetTitle(Form("events per %.1f days per 2 keV", plotDays));
    auto Low = [](const TH1D* h) {   // the lowest filled bin in 20-500 keV
      double y = 1e30;
      for (int b = 1; b <= h->GetNbinsX(); ++b)
        if (h->GetBinContent(b) > 0. && h->GetBinCenter(b) > 20. && h->GetBinCenter(b) < 500.) y = std::min(y, h->GetBinContent(b));
      return y;
    };
    const double hi = 100. * t->GetMaximum();   // room above the data for the legend
    TH1D* s = Draw(signal[kAlone], plotDays, 4, kRed + 1, 1, 2, "hist same");
    t->SetMinimum(0.5 * std::min(Low(t), Low(s)));
    t->SetMaximum(hi);
    TH1D* r = Draw(room, plotDays, 4, kAzure + 2, 1, 1, "hist same");
    TH1D* m = Draw(own[kAlone], plotDays, 4, kGreen + 3, 1, 2, "hist same");
    Marks(t->GetMinimum(), hi);
    auto leg = Legend(0.12, 0.80, 0.96, 0.89);
    leg->SetNColumns(2);
    leg->AddEntry(t, "all together", "l");
    leg->AddEntry(r, "room: floor and radon", "l");
    leg->AddEntry(m, "cosmic muons", "l");
    leg->AddEntry(s, "Al X-rays (block and Al2)", "l");
    leg->Draw();
    Title(Form("The CZT alone (no TOF), %.1f simulated days", plotDays));
    Save(c, "czt_block_alone");
  }
  // the coincidences, with the window counts (S the peak, B all the rest) in a box
  auto Coinc = [&](const char* name, int v, const char* muonLabel, const char* title) {
    auto c = Canvas(Form("c_%s", name), false);
    const int rebin = 4;
    TH1D* total = Copy(signal[v], Form("%s_total", name));
    total->Add(muonBkg[v]);
    total->Add(other[v]);
    TH1D* t = Draw(total, plotDays, rebin, kBlack, 1, 2, "hist");
    t->GetXaxis()->SetRangeUser(20., 500.);
    t->GetYaxis()->SetTitle(Form("events per %.1f days per 2 keV", plotDays));
    double hi = 0.;
    for (int b = 1; b <= t->GetNbinsX(); ++b) if (t->GetBinCenter(b) > 20. && t->GetBinCenter(b) < 500.) hi = std::max(hi, t->GetBinContent(b));
    t->SetMinimum(0.);
    t->SetMaximum(1.4 * std::max(hi, 1e-3));
    TH1D* s = Draw(signal[v], plotDays, rebin, kRed + 1, 1, 2, "hist same");
    TH1D* m = Draw(muonBkg[v], plotDays, rebin, kGreen + 3, 1, 2, "hist same");
    TH1D* a = Draw(other[v], plotDays, rebin, kAzure + 2, 2, 1, "hist same");
    Marks(0., t->GetMaximum());
    auto leg = Legend(0.44, 0.66, 0.96, 0.89);
    leg->AddEntry(t, "expected, all together", "l");
    leg->AddEntry(s, "Al X-rays (block and Al2)", "l");
    leg->AddEntry(m, muonLabel, "l");
    leg->AddEntry(a, "chance coincidences", "l");
    leg->Draw();
    auto box = new TPaveText(0.44, 0.48, 0.96, 0.64, "NDC");
    box->SetBorderSize(0); box->SetFillStyle(1001); box->SetFillColor(kWhite); box->SetTextSize(0.034); box->SetTextFont(42);
    box->SetTextAlign(12);
    box->AddText(Form("in the line windows, in %.1f days:", plotDays));
    auto N = [](double x) { return std::string(Form(x >= 10. ? "%.0f" : "%.2g", x)); };
    for (size_t li = 0; li < lines.size(); ++li)
      box->AddText(Form("Al %s %.0f-%.0f keV: peak %s, background %s", li == 0 ? "K" : "L", lines[li].lo, lines[li].hi,
                        N(plotDays * viewS[v][li]).c_str(), N(plotDays * viewB[v][li]).c_str()));
    box->Draw();
    Title(title);
    Save(c, name);
  };
  Coinc("czt_block_tof", kTof, "the tagged muons' own CZT entries",
        Form("CZT in coincidence with the TOF (top and middle), %.1f simulated days", plotDays));
  Coinc("czt_block_slow", kSlow, "the slow muons' own (estimated)",
        Form("CZT with the slow-muon tag (late TOF, large middle signal), %.1f days", plotDays));
  Coinc("czt_block_profile", kProf, "the selected muons' own entries",
        Form("CZT with the cut profile %s (track at the block within %g cm), %.1f days", profile.name.c_str(),
             profile.Hi("track"), plotDays));
  printf("written into %s: czt_al_block.txt, .root and the plots czt_block_response, _depth_yield, _stop_depth, _alone, _tof, "
         "_slow, _profile (.png, .pdf)\n", out.c_str());
}
