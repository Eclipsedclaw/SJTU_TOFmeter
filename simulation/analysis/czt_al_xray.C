// What the 11 x 11 pixel CZT under the middle TOF would measure (2026-12-01, the user: top TOF + middle TOF + a
// 22 x 22 x 10 mm CZT, 1 cm under the 3 mm Al panel (Al2) that holds the middle TOF; can it see the aluminium's muonic
// X-rays?), from the jobs of scripts/czt_al_xray.sh in one folder:
//   <dir>/cosmic  cosmic muons (EXPACS, under 60 cm of concrete, the 10 cm lead roof and walls; zenith < 45 deg), the
//                 events with CZT energy, a top and a middle TOF hit, or a muon that ended in an Al plate
//   <dir>/stops   mu- at rest in Al2 within +-15 cm of the CZT (a 30 x 30 cm patch of the plate)
//   <dir>/floor   the floor's natural decays (inner +-55 cm region; U-238, Th-232, K-40, U-235 chains)
//   <dir>/radon   Rn-222 and its short-lived daughters in the castle's air
// The CZT's entries: each pixel hit smeared by sigma1MeV x sqrt(E / MeV) (5.874 keV: FWHM 1.7% at 662 keV, the user's
// detector) and kept from threshold (20 keV) up; an "event" is the sum of the pixels hit within +-window ns (100) of a
// time: the middle TOF's crossing (coincidences), the mu- stop (the stops band), or, for the CZT alone, the first hit
// of each group of hits (one group: the hits within 2 x window of its first).
// Three views, as one would take the data:
//   alone        every CZT event (the room's decays, the cosmic muons, the Al X-rays of every mu- stop in Al2)
//   TOF          CZT events in coincidence with a muon that crossed a top and a middle bar (each its own bar with at
//                least 0.5 MIP, 0.605 MeV in 6 mm of plastic), within +-window of the middle crossing
//   slow         TOF, and the muon slow: its time of flight, smeared by sigmaTofNs (0.35 ns, the paddles' measured
//                TOF resolution), late by more than 3 sigmaTofNs on light speed over the two bars' distance, and its
//                middle bar at least 1.8 MIP (2.18 MeV): the muons that stop just under the middle TOF are slow
// The Al signal: the stops band's CZT events per simulated stop, times the mu- that stop in that 30 x 30 cm patch per
// day, counted in the cosmic band (all of them for "alone"; those with the TOF tag, and the slow share of these, for the
// coincidences). The cosmic band's own mu- stops in the patch are left out of its background (they are the signal).
// S is the peak: the window's stops-band events minus their own continuum under the line (from their side bands), which
// joins the background B. The slow view has too few simulated muons of its own (1 in 2 days) for side bands: its own muon
// background is its events at any energy x the share of the TOF view's events in the window (and with the 90% bound).
// Chance coincidences: the CZT-alone rate (room + muons) x the tag rate x the window's width (2 x window).
// Normalisation: cosmic: per its live time; floor: 834.9 kg (110 x 110 x 30 cm of 2.3 g/cm3) x K-40 400, U-238 40,
// Th-232 30, U-235 1.84 Bq/kg per its decays (the floor's ring beyond +-55 cm, ~3% of the floor's entries in the steel
// study, is left out); radon: 50 Bq/m3 x 0.7147 m3 per its chains, as analysis/room_background_spectrum.C.
// The windows: Al K (2p -> 1s, 346.65 and 346.95 keV, 0.80 per mu-) and L (3d -> 2p, 66.05 and 66.25 keV, 0.65 per
// mu-) +-1.5 sigma; per month and per year: signal S, background B, and the significance
// Z = sqrt(2 ((S + B) ln(1 + S / B) - S)) (Poisson counting, B known), and the days until Z = 3 and 10 peak counts.
// Outputs in outDir (default <dir>/analysis): czt_al_xray.txt and .root, and one plot per file (.png, .pdf):
//   czt_al_response   the CZT's events per mu- stop in Al2 (the stops band): the Al lines as this CZT sees them
//   czt_al_alone      the CZT alone, per day: room, muons, the Al signal
//   czt_al_tof        TOF coincidences per year: muon background, chance coincidences, the Al signal
//   czt_al_slow       slow-muon coincidences per year (their own muons: the TOF view's shape, scaled)
// Run in the work folder after the jobs (a few minutes):
//   root -l -b -q 'analysis/czt_al_xray.C+("output/czt_al_xray")'
#include <TCanvas.h>
#include <TFile.h>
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
#include <utility>
#include <vector>

namespace czt_al {
const double kBinKeV = 0.5, kMaxKeV = 3000.;
const int kBins = int(kMaxKeV / kBinKeV);
const double kMip = 1.21;                     // MeV in 6 mm of plastic for a minimum-ionising muon
const double kFloorKg = 110. * 110. * 30. * 2.3 / 1000.;
const double kRadonBq = 50. * 0.7147;
const double kPatchCm2 = 30. * 30.;           // the stops band's patch of Al2
const double kC = 29.9792458;                 // cm/ns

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

// the CZT hits of one event, smeared, above threshold
struct Hit { double e, t; int pix; };
}  // namespace czt_al

void czt_al_xray(const char* dir = "output/czt_al_xray", const char* outDir = "", double sigma1MeV = 5.874,
                 double threshold = 20., double windowNs = 100., double sigmaTofNs = 0.35, double plotDays = 365.)
{
  using namespace czt_al;
  gStyle->SetOptStat(0);
  const std::string base = dir;
  const std::string out = std::string(outDir).empty() ? base + "/analysis" : std::string(outDir);
  gSystem->mkdir(out.c_str(), true);
  TRandom3 random(20261201);

  // reads one band's events: for each event f(tree entry, its smeared hits); the branches each band needs
  std::vector<double>*cztE = nullptr, *cztT = nullptr;
  std::vector<int>* cztPix = nullptr;
  auto Hits = [&](std::vector<Hit>& hits) {
    hits.clear();
    for (size_t q = 0; q < cztE->size(); ++q) {
      const double eMeV = (*cztE)[q];
      if (eMeV <= 0.) continue;
      const double kev = 1000. * eMeV + random.Gaus(0., sigma1MeV * std::sqrt(eMeV));
      if (kev >= threshold) hits.push_back({kev, (*cztT)[q], (*cztPix)[q]});
    }
    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) { return a.t < b.t; });
  };
  auto SumNear = [&](const std::vector<Hit>& hits, double t0, int& pixels) {   // the pixels within +-window of t0
    double s = 0.;
    pixels = 0;
    for (const Hit& h : hits)
      if (std::fabs(h.t - t0) <= windowNs) { s += h.e; ++pixels; }
    return s;
  };
  auto Groups = [&](const std::vector<Hit>& hits, TH1D* h, double w) {   // the CZT alone: groups of hits in time
    size_t i = 0;
    while (i < hits.size()) {
      const double t0 = hits[i].t;
      double s = 0.;
      while (i < hits.size() && hits[i].t - t0 <= 2. * windowNs) s += hits[i++].e;
      h->Fill(s, w);
    }
  };

  // ------------------------------------------------------------------ the cosmic band
  const std::string cosmicDir = base + "/cosmic";
  const std::vector<int> cosmicJobs = FinishedJobs(cosmicDir, "cosmic");
  if (cosmicJobs.empty()) { printf("no finished cosmic jobs in %s\n", cosmicDir.c_str()); return; }
  double live = 0., muons = 0.;
  long tagged = 0, slow = 0;
  long stopsAll = 0, stopsTag = 0, stopsSlow = 0, stopsAl2Tag = 0, stopsAl2SlowTag = 0, plusStopsPatch = 0;
  TH1D* cosAlone = NewHist("cosmic_alone");
  TH1D* cosTof = NewHist("cosmic_tof");
  TH1D* cosSlow = NewHist("cosmic_slow");
  TH1D* cosTofOne = NewHist("cosmic_tof_onepixel");
  std::vector<Hit> hits;
  for (int k : cosmicJobs) {
    TFile f(Form("%s/cosmic_%d.root", cosmicDir.c_str(), k));
    auto run = dynamic_cast<TTree*>(f.Get("run"));
    auto ev = dynamic_cast<TTree*>(f.Get("events"));
    if (!run || !ev) { printf("cosmic_%d.root: no run or events tree; skipped\n", k); continue; }
    live += RunSum(run, "live_time");
    muons += RunSum(run, "n_events");
    int pdg = 0, primTop = -1, primMid = -1;
    double endX = 0., endY = 0., endKe = 0.;
    char endVol[128] = "";
    std::vector<int>*barSt = nullptr, *barId = nullptr;
    std::vector<double>*barE = nullptr, *barT = nullptr, *barX = nullptr, *barY = nullptr, *barZ = nullptr;
    ev->SetBranchStatus("*", 0);
    for (const char* b : {"pdg", "end_x", "end_y", "end_ke", "end_vol", "prim_top", "prim_mid", "bar_st", "bar_id", "bar_e",
                          "bar_t", "bar_x", "bar_y", "bar_z", "czt_e", "czt_t", "czt_pix"})
      ev->SetBranchStatus(b, 1);
    ev->SetBranchAddress("pdg", &pdg);
    ev->SetBranchAddress("end_x", &endX);
    ev->SetBranchAddress("end_y", &endY);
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
    ev->SetBranchAddress("czt_e", &cztE);
    ev->SetBranchAddress("czt_t", &cztT);
    ev->SetBranchAddress("czt_pix", &cztPix);
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
      ev->GetEntry(i);
      // the muon's own top and middle bars
      int iTop = -1, iMid = -1;
      for (size_t b = 0; b < barSt->size(); ++b) {
        if ((*barSt)[b] == 0 && (*barId)[b] == primTop) iTop = b;
        if ((*barSt)[b] == 1 && (*barId)[b] == primMid) iMid = b;
      }
      const bool tof = iTop >= 0 && iMid >= 0 && (*barE)[iTop] >= 0.5 * kMip && (*barE)[iMid] >= 0.5 * kMip;
      bool isSlow = false;
      if (tof) {
        const double d = std::sqrt(std::pow((*barX)[iMid] - (*barX)[iTop], 2) + std::pow((*barY)[iMid] - (*barY)[iTop], 2) +
                                   std::pow((*barZ)[iMid] - (*barZ)[iTop], 2));
        const double delay = (*barT)[iMid] - (*barT)[iTop] - d / kC + random.Gaus(0., sigmaTofNs);
        isSlow = delay > 3. * sigmaTofNs && (*barE)[iMid] >= 1.8 * kMip;
      }
      if (tof) ++tagged;
      if (isSlow) ++slow;
      const bool stopAl2 = endKe <= 0. && std::strcmp(endVol, "FrameworkAlPhys2") == 0;
      const bool inPatch = stopAl2 && std::fabs(endX) < 15. && std::fabs(endY) < 15.;
      if (inPatch && pdg == 13) {
        ++stopsAll;
        if (tof) ++stopsTag;
        if (isSlow) ++stopsSlow;
      }
      if (stopAl2 && pdg == 13 && tof) { ++stopsAl2Tag; if (isSlow) ++stopsAl2SlowTag; }
      if (inPatch && pdg == -13) ++plusStopsPatch;
      if (cztE->empty() || (inPatch && pdg == 13)) continue;   // no CZT energy, or the signal (the stops band's)
      Hits(hits);
      if (hits.empty()) continue;
      Groups(hits, cosAlone, 1.);
      if (tof) {
        int pixels = 0;
        const double s = SumNear(hits, (*barT)[iMid], pixels);
        if (s > 0.) {
          cosTof->Fill(s);
          if (pixels == 1) cosTofOne->Fill(s);
          if (isSlow) cosSlow->Fill(s);
        }
      }
    }
  }
  const double perDayCosmic = 86400. / live;
  const double tagRate = tagged / live, slowRate = slow / live;
  printf("cosmic: %zu jobs, %.4g muons, %.4g s (%.3f days) of exposure; TOF tags %.3f /s, slow %.4g /s\n", cosmicJobs.size(),
         muons, live, live / 86400., tagRate, slowRate);

  // ------------------------------------------------------------------ the stops band: the CZT per mu- stop in the patch
  const std::string stopsDir = base + "/stops";
  double nStops = 0.;
  TH1D* stopPrompt = NewHist("stop_prompt");
  TH1D* stopPromptOne = NewHist("stop_prompt_onepixel");
  TH1D* stopAll = NewHist("stop_all");
  long stopsAl = 0, stopsEvents = 0;
  for (int k : FinishedJobs(stopsDir, "stops")) {
    TFile f(Form("%s/stops_%d.root", stopsDir.c_str(), k));
    auto run = dynamic_cast<TTree*>(f.Get("run"));
    auto ev = dynamic_cast<TTree*>(f.Get("events"));
    if (!run || !ev) continue;
    nStops += RunSum(run, "n_events");
    int capZ = 0;
    ev->SetBranchStatus("*", 0);
    for (const char* b : {"cap_z", "czt_e", "czt_t", "czt_pix"}) ev->SetBranchStatus(b, 1);
    ev->SetBranchAddress("cap_z", &capZ);
    ev->SetBranchAddress("czt_e", &cztE);
    ev->SetBranchAddress("czt_t", &cztT);
    ev->SetBranchAddress("czt_pix", &cztPix);
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
      ev->GetEntry(i);
      ++stopsEvents;
      if (capZ == 13) ++stopsAl;
      Hits(hits);
      if (hits.empty()) continue;
      Groups(hits, stopAll, 1.);
      int pixels = 0;
      const double s = SumNear(hits, 0., pixels);   // the mu- is at rest at t = 0
      if (s > 0.) { stopPrompt->Fill(s); if (pixels == 1) stopPromptOne->Fill(s); }
    }
  }
  if (nStops <= 0.) { printf("no finished stops job in %s\n", stopsDir.c_str()); return; }
  // mu- stops in the patch per day, all and with the tags, and the signal of each view per day
  const double rateAll = stopsAll * perDayCosmic, rateTag = stopsTag * perDayCosmic, rateSlow = stopsSlow * perDayCosmic;
  TH1D* sigAlone = dynamic_cast<TH1D*>(stopAll->Clone("signal_alone"));
  TH1D* sigTof = dynamic_cast<TH1D*>(stopPrompt->Clone("signal_tof"));
  TH1D* sigSlow = dynamic_cast<TH1D*>(stopPrompt->Clone("signal_slow"));
  TH1D* sigTofOne = dynamic_cast<TH1D*>(stopPromptOne->Clone("signal_tof_onepixel"));
  for (TH1D* h : {sigAlone, sigTof, sigSlow, sigTofOne}) h->SetDirectory(nullptr);
  sigAlone->Scale(rateAll / nStops);
  sigTof->Scale(rateTag / nStops);
  sigTofOne->Scale(rateTag / nStops);
  sigSlow->Scale(rateSlow / nStops);

  // ------------------------------------------------------------------ the room: floor and radon, per day
  TH1D* floorH = NewHist("room_floor");
  TH1D* radonH = NewHist("room_radon");
  struct Nuclide { int z, a; const char* name; double bqKg; double events = 0.; TH1D* h = nullptr; };
  std::vector<Nuclide> nuclides = {{92, 238, "U-238", 40.}, {90, 232, "Th-232", 30.}, {19, 40, "K-40", 400.}, {92, 235, "U-235", 40. * 568.5 / 12355.}};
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
    ev->SetBranchStatus("*", 0);
    for (const char* b : {"czt_e", "czt_t", "czt_pix"}) ev->SetBranchStatus(b, 1);
    ev->SetBranchAddress("czt_e", &cztE);
    ev->SetBranchAddress("czt_t", &cztT);
    ev->SetBranchAddress("czt_pix", &cztPix);
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
      ev->GetEntry(i);
      Hits(hits);
      Groups(hits, nu->h, 1.);
    }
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
    ev->SetBranchStatus("*", 0);
    for (const char* b : {"czt_e", "czt_t", "czt_pix"}) ev->SetBranchStatus(b, 1);
    ev->SetBranchAddress("czt_e", &cztE);
    ev->SetBranchAddress("czt_t", &cztT);
    ev->SetBranchAddress("czt_pix", &cztPix);
    for (Long64_t i = 0; i < ev->GetEntries(); ++i) {
      ev->GetEntry(i);
      Hits(hits);
      Groups(hits, radonH, 1.);
    }
  }
  if (radonChains > 0.) radonH->Scale(kRadonBq * 86400. / radonChains);

  // ------------------------------------------------------------------ the views per day
  for (TH1D* h : {cosAlone, cosTof, cosSlow, cosTofOne}) h->Scale(perDayCosmic);
  TH1D* room = dynamic_cast<TH1D*>(floorH->Clone("room"));
  room->SetDirectory(nullptr);
  room->Add(radonH);
  TH1D* aloneBkg = dynamic_cast<TH1D*>(room->Clone("alone_background"));
  aloneBkg->SetDirectory(nullptr);
  aloneBkg->Add(cosAlone);
  // chance coincidences: the CZT-alone rate (per s) x the tag rate x the window, per day
  TH1D* accTof = dynamic_cast<TH1D*>(aloneBkg->Clone("chance_tof"));
  TH1D* accSlow = dynamic_cast<TH1D*>(aloneBkg->Clone("chance_slow"));
  accTof->SetDirectory(nullptr);
  accSlow->SetDirectory(nullptr);
  accTof->Scale(tagRate * 2. * windowNs * 1e-9);
  accSlow->Scale(slowRate * 2. * windowNs * 1e-9);

  // ------------------------------------------------------------------ the numbers
  const double eK = (346.65 * 0.267 + 346.95 * 0.533) / 0.800, eL = (66.05 * 0.435 + 66.25 * 0.218) / 0.653;
  auto Sig = [&](double e) { return sigma1MeV * std::sqrt(e / 1000.); };
  struct Line { const char* name; double e, lo, hi; };
  const std::vector<Line> lines = {{"Al K (2p-1s)", eK, eK - 1.5 * Sig(eK), eK + 1.5 * Sig(eK)},
                                   {"Al L (3d-2p)", eL, eL - 1.5 * Sig(eL), eL + 1.5 * Sig(eL)}};
  std::ofstream txt(out + "/czt_al_xray.txt");
  char buf[512];
  txt << "The 11 x 11 pixel CZT (22 x 22 x 10 mm) 1 cm under Al2 (the 3 mm Al plate under the middle TOF): " << base << "\n";
  snprintf(buf, sizeof buf, "  resolution sigma %.3f keV at 1 MeV (FWHM %.2f%% at 662 keV), threshold %g keV, window +-%g ns, TOF "
           "resolution %g ns\n", sigma1MeV, 100. * 2.3548 * sigma1MeV * std::sqrt(0.662) / 662., threshold, windowNs, sigmaTofNs);
  txt << buf;
  snprintf(buf, sizeof buf, "  simulated: cosmic %zu jobs, %.4g muons = %.3f days; mu- stops %.4g (of those with CZT energy, caught by "
           "Al %.2f%%); floor decays U-238 %.3g, Th-232 %.3g, K-40 %.3g, U-235 %.3g (%.4f day); radon %.3g chains (%.3f days)\n",
           cosmicJobs.size(), muons, live / 86400., nStops, 100. * stopsAl / std::max<long>(1, stopsEvents),
           nuclides[0].events, nuclides[1].events, nuclides[2].events, nuclides[3].events,
           nuclides[0].events / (nuclides[0].bqKg * kFloorKg * 86400.), radonChains, radonChains / (kRadonBq * 86400.));
  txt << buf;
  snprintf(buf, sizeof buf, "\nmu- stopping in the 30 x 30 cm of Al2 above the CZT, per day: all %.1f (+- %.1f), with the TOF tag %.1f "
           "(+- %.1f), slow-tagged %.1f (+- %.1f); per cm2: %.4f, %.4f, %.4f\n", rateAll, std::sqrt(double(stopsAll)) * perDayCosmic,
           rateTag, std::sqrt(double(stopsTag)) * perDayCosmic, rateSlow, std::sqrt(double(stopsSlow)) * perDayCosmic,
           rateAll / kPatchCm2, rateTag / kPatchCm2, rateSlow / kPatchCm2);
  txt << buf;
  snprintf(buf, sizeof buf, "  in all of Al2 with the TOF tag: %.1f mu- per day, of them slow-tagged %.1f%%; mu+ stopping in the patch %.1f "
           "per day (no X-rays)\n", stopsAl2Tag * perDayCosmic, 100. * stopsAl2SlowTag / std::max<long>(1, stopsAl2Tag),
           plusStopsPatch * perDayCosmic);
  txt << buf;
  snprintf(buf, sizeof buf, "  tag rates: TOF %.3f /s, slow %.4g /s; the CZT alone: room %.3f /s (floor %.3f, radon %.4f), muons %.4f /s\n",
           tagRate, slowRate, room->Integral() / 86400., floorH->Integral() / 86400., radonH->Integral() / 86400.,
           cosAlone->Integral() / 86400.);
  txt << buf;
  snprintf(buf, sizeof buf, "  the CZT per mu- stop in the patch: prompt events %.4g, of them in the K window %.3g, in the L window %.3g\n",
           stopPrompt->Integral() / nStops, InWindow(stopPrompt, lines[0].lo, lines[0].hi) / nStops, InWindow(stopPrompt, lines[1].lo, lines[1].hi) / nStops);
  txt << buf;
  // the slow view's own muons: its simulated events at any energy x the TOF view's share in each window (side bands)
  const double allTof = cosTof->Integral(0, kBins + 1), allSlow = cosSlow->Integral(0, kBins + 1), nSlow = allSlow / perDayCosmic;
  const double slowHi = TMath::ChisquareQuantile(0.9, 2. * (std::round(nSlow) + 1.)) / 2. * perDayCosmic;   // 90% upper bound
  TH1D* slowEst = dynamic_cast<TH1D*>(cosTof->Clone("cosmic_slow_estimate"));
  slowEst->SetDirectory(nullptr);
  slowEst->Scale(allTof > 0. ? allSlow / allTof : 0.);
  auto DaysTo = [](double z, double s, double b) {   // the days until s over b (both per day) reach the significance z
    double lo = 1e-3, hi = 1e9;
    if (Significance(hi * s, hi * b) < z) return -1.;
    for (int i = 0; i < 200; ++i) { const double m = std::sqrt(lo * hi); (Significance(m * s, m * b) < z ? lo : hi) = m; }
    return hi;
  };
  txt << "\ncounts in the windows (+-1.5 sigma), per day, month (30 days) and year (365 days): S the Al peak (the stops band's "
         "window minus its own continuum under the line); B = that continuum + the muons' own background + the room or chance "
         "part, the continua per day from side bands (K 280-420, L 40-110 keV without the line's +-3 sigma); Z the significance of "
         "S over B; the days until Z = 3 and until 10 peak counts\n";
  snprintf(buf, sizeof buf, "  the slow view's own muons: %.0f simulated event(s) at any energy, %.3g per day (90%% upper bound %.3g), x the "
           "TOF view's share in the window\n", nSlow, allSlow, slowHi);
  txt << buf;
  struct View { const char* name; TH1D *sig, *muonBkg, *muonRaw, *other; const char* otherName; };
  const std::vector<View> views = {{"CZT alone", sigAlone, cosAlone, cosAlone, room, "room"},
                                   {"TOF coincidence", sigTof, cosTof, cosTof, accTof, "chance"},
                                   {"slow-muon tag", sigSlow, slowEst, cosSlow, accSlow, "chance"}};
  double viewS[3][2] = {}, viewB[3][2] = {};   // per day, for the plots
  for (size_t vi = 0; vi < views.size(); ++vi)
    for (size_t li = 0; li < lines.size(); ++li) {
      const View& v = views[vi];
      const Line& l = lines[li];
      const double bLo = li == 0 ? 280. : 40., bHi = li == 0 ? 420. : 110., x = 3. * Sig(l.e);
      auto Under = [&](const TH1D* h) { return SideBand(h, l.lo, l.hi, bLo, bHi, l.e - x, l.e + x); };
      const double cont = Under(v.sig), s = InWindow(v.sig, l.lo, l.hi) - cont, bm = Under(v.muonBkg), bo = InWindow(v.other, l.lo, l.hi);
      const double b = cont + bm + bo, raw = InWindow(v.muonRaw, l.lo, l.hi) / perDayCosmic;
      viewS[vi][li] = s;
      viewB[vi][li] = b;
      snprintf(buf, sizeof buf, "  %-16s %-13s %6.1f-%6.1f keV | per day: S %.4g; B: continuum %.3g, muons %.3g (%.0f simulated in the "
               "window), %s %.3g | month: S %.3g B %.3g Z %.2f | year: S %.3g B %.3g Z %.2f | Z = 3 after %.3g days, 10 peak counts "
               "after %.3g days\n", v.name, l.name, l.lo, l.hi, s, cont, bm, raw, v.otherName, bo, 30. * s, 30. * b,
               Significance(30. * s, 30. * b), 365. * s, 365. * b, Significance(365. * s, 365. * b), DaysTo(3., s, b), 10. / s);
      txt << buf;
      if (v.muonBkg == slowEst) {   // with the slow muons' own at their 90% upper bound
        const double up = cont + Under(cosTof) / allTof * slowHi + bo;
        snprintf(buf, sizeof buf, "  %-30s with the slow muons' own at the 90%% bound: B %.3g per day | month: B %.3g Z %.2f | year: B %.3g "
                 "Z %.2f | Z = 3 after %.3g days\n", l.name, up, 30. * up, Significance(30. * s, 30. * up), 365. * up,
                 Significance(365. * s, 365. * up), DaysTo(3., s, up));
        txt << buf;
      }
    }
  snprintf(buf, sizeof buf, "  (one simulated count of the muons' background is %.3g per day)\n", perDayCosmic);
  txt << buf;
  txt << "\none-pixel events only (the photon absorbed in one pixel), TOF view, per year, all counts in the windows:\n";
  for (const Line& l : lines) {
    snprintf(buf, sizeof buf, "  %-13s one pixel: Al %.3g, muons %.3g | all pixels: Al %.3g, muons %.3g\n", l.name,
             365. * InWindow(sigTofOne, l.lo, l.hi), 365. * InWindow(cosTofOne, l.lo, l.hi), 365. * InWindow(sigTof, l.lo, l.hi),
             365. * InWindow(cosTof, l.lo, l.hi));
    txt << buf;
  }
  txt.close();
  {
    TFile fo((out + "/czt_al_xray.root").c_str(), "RECREATE");
    for (TH1D* h : {stopPrompt, stopAll, sigAlone, sigTof, sigSlow, room, floorH, radonH, cosAlone, cosTof, cosSlow, slowEst, accTof, accSlow}) h->Write();
    for (Nuclide& n : nuclides) n.h->Write();
    TNamed("settings", Form("sigma1MeV %g threshold %g windowNs %g sigmaTofNs %g per day", sigma1MeV, threshold, windowNs, sigmaTofNs)).Write();
  }

  // ------------------------------------------------------------------ the plots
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
  // the response per stop
  {
    auto c = new TCanvas("c_resp", "", 1300, 850);
    c->SetLogy(); c->SetLeftMargin(0.1); c->SetRightMargin(0.03); c->SetTopMargin(0.09); c->SetBottomMargin(0.11);
    TH1D* h = Draw(stopPrompt, 1. / nStops, 2, kRed + 1, 1, 2, "hist");
    h->GetXaxis()->SetRangeUser(20., 500.);
    h->GetYaxis()->SetTitle("events per stopped negative muon per keV");
    h->Scale(1. / h->GetBinWidth(1));
    h->SetMinimum(std::max(1e-9, 0.3 / nStops / h->GetBinWidth(1)));
    h->SetMaximum(3. * h->GetMaximum());
    TLatex t;
    t.SetTextSize(0.032); t.SetTextFont(42); t.SetTextAlign(21); t.SetTextColor(kGray + 3);
    auto Top = [&](double e) {   // the highest bin within 5 keV of a line, for its label
      double y = h->GetMinimum();
      for (int b = h->FindBin(e - 5.); b <= h->FindBin(e + 5.); ++b) y = std::max(y, h->GetBinContent(b));
      return 1.5 * y;
    };
    t.DrawLatex(eK, Top(eK), "Al K 346.9 keV");
    t.DrawLatex(eL, Top(eL), "Al L 66.1 keV");
    Title(Form("What the CZT sees of one negative muon stopping in the Al plate above it (prompt; %.3g simulated)", nStops));
    Save(c, "czt_al_response");
  }
  // the CZT alone, per day
  {
    auto c = new TCanvas("c_alone", "", 1300, 850);
    c->SetLogy(); c->SetLeftMargin(0.1); c->SetRightMargin(0.03); c->SetTopMargin(0.09); c->SetBottomMargin(0.11);
    TH1D* total = dynamic_cast<TH1D*>(aloneBkg->Clone("alone_total"));
    total->SetDirectory(nullptr);
    total->Add(sigAlone);
    TH1D* t = Draw(total, 1., 4, kBlack, 1, 2, "hist");
    t->GetXaxis()->SetRangeUser(20., 500.);
    t->GetYaxis()->SetTitle("events per day per 2 keV");
    auto Low = [](const TH1D* h) {   // the lowest filled bin in 20-500 keV
      double y = 1e30;
      for (int b = 1; b <= h->GetNbinsX(); ++b) if (h->GetBinContent(b) > 0. && h->GetBinCenter(b) > 20. && h->GetBinCenter(b) < 500.) y = std::min(y, h->GetBinContent(b));
      return y;
    };
    const double hi = 100. * t->GetMaximum();   // room above the data for the legend
    TH1D* s = Draw(sigAlone, 1., 4, kRed + 1, 1, 2, "hist same");
    t->SetMinimum(0.5 * std::min(Low(t), Low(s)));
    t->SetMaximum(hi);
    TH1D* r = Draw(room, 1., 4, kAzure + 2, 1, 1, "hist same");
    TH1D* m = Draw(cosAlone, 1., 4, kGreen + 3, 1, 2, "hist same");
    Marks(t->GetMinimum(), hi);
    auto leg = new TLegend(0.12, 0.80, 0.96, 0.89);
    leg->SetNColumns(2);
    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextSize(0.03); leg->SetTextFont(42);
    leg->AddEntry(t, "all together", "l");
    leg->AddEntry(r, "room: floor and radon", "l");
    leg->AddEntry(m, "cosmic muons", "l");
    leg->AddEntry(s, "Al X-rays (muons stopping in Al2)", "l");
    leg->Draw();
    Title("The CZT alone, per day (no TOF)");
    Save(c, "czt_al_alone");
  }
  // the coincidences, per plotDays, with the window counts (S the peak, B all the rest) in a box
  auto Coinc = [&](const char* name, int vi, TH1D* sig, TH1D* muonBkg, TH1D* chance, const char* muonLabel, const char* title) {
    auto c = new TCanvas(Form("c_%s", name), "", 1300, 850);
    c->SetLeftMargin(0.1); c->SetRightMargin(0.03); c->SetTopMargin(0.09); c->SetBottomMargin(0.11);
    const int rebin = 4;
    TH1D* total = dynamic_cast<TH1D*>(sig->Clone(Form("%s_total", name)));
    total->SetDirectory(nullptr);
    total->Add(muonBkg);
    total->Add(chance);
    TH1D* t = Draw(total, plotDays, rebin, kBlack, 1, 2, "hist");
    t->GetXaxis()->SetRangeUser(20., 500.);
    t->GetYaxis()->SetTitle(Form("events per %.0f days per 2 keV", plotDays));
    double hi = 0.;
    for (int b = 1; b <= t->GetNbinsX(); ++b) if (t->GetBinCenter(b) > 20. && t->GetBinCenter(b) < 500.) hi = std::max(hi, t->GetBinContent(b));
    t->SetMinimum(0.);
    t->SetMaximum(1.3 * std::max(hi, 1.));
    TH1D* s = Draw(sig, plotDays, rebin, kRed + 1, 1, 2, "hist same");
    TH1D* m = Draw(muonBkg, plotDays, rebin, kGreen + 3, 1, 2, "hist same");
    TH1D* a = Draw(chance, plotDays, rebin, kAzure + 2, 2, 1, "hist same");
    Marks(0., t->GetMaximum());
    auto leg = new TLegend(0.50, 0.64, 0.96, 0.89);
    leg->SetBorderSize(0); leg->SetFillStyle(1001); leg->SetFillColor(kWhite); leg->SetTextSize(0.03); leg->SetTextFont(42);
    leg->AddEntry(t, "expected, all together", "l");
    leg->AddEntry(s, "Al X-rays (muons stopping in Al2)", "l");
    leg->AddEntry(m, muonLabel, "l");
    leg->AddEntry(a, "chance coincidences (room, other muons)", "l");
    leg->Draw();
    auto box = new TPaveText(0.50, 0.47, 0.96, 0.62, "NDC");
    box->SetBorderSize(0); box->SetFillStyle(1001); box->SetFillColor(kWhite); box->SetTextSize(0.03); box->SetTextFont(42); box->SetTextAlign(12);
    box->AddText(Form("in the line windows, per %.0f days:", plotDays));
    auto N = [](double v) { return std::string(Form(v >= 10. ? "%.0f" : "%.2g", v)); };
    for (size_t li = 0; li < lines.size(); ++li)
      box->AddText(Form("Al %s %.0f-%.0f keV: peak %s, background %s", li == 0 ? "K" : "L", lines[li].lo, lines[li].hi,
                        N(plotDays * viewS[vi][li]).c_str(), N(plotDays * viewB[vi][li]).c_str()));
    box->Draw();
    Title(title);
    Save(c, name);
  };
  Coinc("czt_al_tof", 1, sigTof, cosTof, accTof, "the tagged muons' own CZT entries",
        Form("CZT in coincidence with the TOF (top and middle), %.0f days", plotDays));
  Coinc("czt_al_slow", 2, sigSlow, slowEst, accSlow, "the slow muons' own entries (estimated)",
        Form("CZT with the slow-muon tag (late TOF, large middle signal), %.0f days", plotDays));
  printf("written into %s: czt_al_xray.txt, .root and the plots czt_al_response, _alone, _tof, _slow (.png, .pdf)\n", out.c_str());
}
