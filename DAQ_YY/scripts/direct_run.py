#!/usr/bin/env python3
"""
direct_run.py  -  a run of the LYSO + TOF setup analysed straight from its .dat files and kept reduced, without the
full ROOT conversion (Web9694DAQ no longer converts by default since 1.0.34)

The DAQ's .dat -> .root conversion (raw2root_new), the per-run steps that read the raw data, and reduce_run.py, done
from the .dat files with the same results:
  1 convert  root/<name>.root of each .dat file with the TOF channels only (every board but the LYSO's): all their
             records, with raw2root_new's branches (computed here as there, record by record: ttt, tbusy, nsamps,
             x_numb, chdata, t2prev, xmin, xmax, rms, baseline, area) and its bw_vs_time graphs, for L0.
             direct_run.json keeps per file and channel the records and the first and last ttt and tbusy.
             1.2.0: each .dat file is read ONCE over the network. While it is still in the page cache, a second
             thread reads it again for pqrs_area.py's measurement of the LYSO corners (direct_work/<name>.measured.npz,
             for step 3) and for the LYSO board's records within the reduction's window of any TOF record of the file
             or its neighbours (direct_work/<name>.cand.root, a superset of what step 5 keeps). direct_work/ is
             deleted once the run is reduced.
             1.4.0: the next .dat file is read ahead into the page cache in two parallel streams (one NFS stream
             gets ~66 MB/s of the 1 Gbit/s link, two fill it) while the current one is converted and the one before
             measured, so a file takes ~20 s instead of ~45 s.
             1.6.0: the C++ is compiled before the read gate of combine --parallel (22 s, ~1 min under load, while
             the read-ahead threads stall: now during another run's reading), the gate is let go once every file is
             read (the last files' second reading is from the page cache), and pass B makes the candidates beside
             the measuring (with 3 or more threads per run: DAQYY_PQRS_THREADS).
  2 L0       L0/run_l0.py <run> --keep-work (it counts the LYSO records from direct_run.json, as from full files)
  3 LYSO     scripts/pqrs_area.py <run> (it takes step 1's measurements; a .dat file without one: read there)
             1.5.0: steps 2 and 3 run at the same time (other files, other outputs); their messages come each whole
             when it ends.
  4 Lu-176   L3/lyso_energy/lyso_energy.py <run> --partials-only (the run's histograms of the full data); 1.5.0:
             beside step 5, ending before the full lyso_events.root is replaced by the reduced one
  5 reduce   reduce_run.py's rules: per .dat file its reduced ROOT file (the TOF records of the L0 events with a
             two-end hit and the LYSO records within -10 .. +20 us of them; the same trees, branches and values as
             reduce_run.py takes from a full ROOT file), read back and compared with the records taken from the .dat
             file (ttt, tbusy, nsamps, a checksum of the samples), copied from root/ and the candidates of step 1 (from
             the .dat file only where those are missing), then the .dat file deleted if older than 3 days (else
             purge_dat.py deletes it later; the user's rule); at
             the end reduction_entries.npz, the shrunk lyso_events.root, reduction.json and root/ <- root_reduced/.
             1.7.0: each file's root/ file and candidates are read front to back just before the copy, and the
             reduced file once after it is written (read_ahead): on this NFS a written or renamed file is not in
             memory, and beside another run's reading every small read waited (20-40 s per file instead of 4-5 s).
Afterwards the run is a reduced run, as if reduce_run.py had reduced it: L1 and the later steps run as usual.
single_run_analysis.sh and combine_run_analysis.sh call this script for a run with .dat files and no ROOT files (once
its recording is over), and for a direct pass that stopped. Each step is done once: a stopped run goes on where it
stopped (a step whose results are there and fit is not done again).

A run to keep whole (a source run, ...): --full converts every channel as raw2root_new does (the .dat files stay, no
analysis); the run is then analysed like a run the DAQ converted. (Or switch the conversion on in the DAQ first.)

Usage (ROOT's environment, /usr/bin/python3):
    python3 direct_run.py 208                 # one run (numbers, ranges, comma lists or run folders)
    python3 direct_run.py 208-210 --check     # what is done and what is not; nothing written
    python3 direct_run.py 208 --full          # every channel converted as by raw2root_new; the .dat files stay
    python3 direct_run.py 208 --keep-dat      # a test: every step, but the reduced files, the entry map, the shrunk
                                              # lyso_events.root and reduction.json go to root_reduced/ and nothing
                                              # is deleted (root/ keeps the TOF-only files)
Several runs go one after the other (a run that fails is reported, the next one goes on; exit code 1 if any failed).
Memory: as the steps (L0 ~1.2 GiB and LYSO ~2.2 GiB at the same time); this script ~1.1 GiB, and the page cache
holds up to 3 .dat files (read ahead only while 3 fit into the memory available). Time for a 30-min run (22 files,
47 GB), 1.2.0: ~29 min: step 1 ~12 min (each file read once over the 1 Gbit/s NFS link, ~32 s per 2 GB file; 1.1.x
read them three times: 47 min in all), L0 ~8 min, LYSO ~5 min, histograms ~1 min, reduction ~3 min. Since 1.6.0
(L0's C++ reader, the ZSTD lyso_events.root; 24 files, 50 GB, network tests on runs 226-234): ~19 min alone, step 1
~8.5 min, steps 2 + 3 ~6 min, steps 4 + 5 ~3-4.5 min (longer beside another run's reading: later steps read files back).
Threads: step 1 two, three with 3+ threads per run (+ two reading ahead, waiting on the network); steps 2 + 3: L0 one
+ pqrs_area.py's own. Stopped (Ctrl-C, SIGTERM, SIGHUP), it stops the steps it started (1.6.0).
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import fcntl
import glob
import json
import shutil
import signal
import subprocess
import sys
import threading
import time
import traceback
from concurrent.futures import ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DAQ = os.path.normpath(os.path.join(HERE, os.pardir))
sys.path.insert(0, os.path.join(DAQ, "common"))
sys.path.insert(0, HERE)
import muon_common as mc  # noqa: E402
import reduce_run as rr  # noqa: E402   (its rules, checks and swap: one place for both ways of reducing)

ROOT = mc.ROOT
VERSION = "1.7.0"
COMPRESSION = 101               # zlib level 1: raw2root_new's (ROOT 6.32's default), so also reduce_run.py's
MEM_STOP = 85                   # % of the memory in use: no step is started
RECENT_S = 120                  # a .dat file changed less long ago: still being recorded
LOCKED_ENV = "DAQYY_RUN_LOCKED"  # set by single_run_analysis.sh / combine_run_analysis.sh, which hold the run's lock
KEPT_SUFFIX = ".kept.npz"       # root_reduced/.<name>.kept.npz: what a reduced file keeps (a stopped run goes on)

ROOT.gInterpreter.Declare(r"""
#pragma cling optimize(2)
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <TFile.h>
#include <TGraph.h>
#include <TString.h>
#include <TTree.h>
namespace direct_run {
// raw2root_new's helpers as they are there (ad9694daqtrigchain/src/raw2root_new.cpp)
float get_baseline(uint16_t data[], int num) {
    double sum{0};
    float baseline{0};
    for (int i = 0; i < num; i++) {
        sum += data[i];
    }
    baseline = (sum / num);
    return baseline;
}
int get_min_xnumb(uint16_t data[], int xmin, int xmax, uint32_t &kmax) {
    uint16_t ymin = 16383;
    int xmb = xmin;
    uint16_t ymax = 0;
    for (int x = xmin; x <= xmax; x++) {
        if (data[x] < ymin) {
            ymin = data[x];
            xmb = x;
        }
        if (data[x] > ymax) {
            ymax = data[x];
            kmax = x;
        }
    }
    return xmb;
}
// TMath::RMS(n, a) of ROOT 6.32 (the mean first, then the squares over n - 1); each product its own statement, so no
// fused multiply-add changes the last bits (raw2root_new is built without them)
double rms_of(const uint16_t* a, int n) {
    double sum = 0, sumw = 0;
    for (int i = 0; i < n; ++i) { sum += a[i]; sumw += 1; }
    const double mean = sum / sumw;
    double tot = 0, m = 0;
    for (int i = 0; i < n; ++i) {
        const double x = double(a[i]);
        const double dx = x - mean;
        const double sq = dx * dx;
        tot += sq;
        m += 1;
    }
    return (m > 1) ? std::sqrt(tot / (m - 1)) : 0.0;
}
// Which records of a channel go into the ROOT file: 0 none (no tree), 1 every one, 2 the listed entries (0-based per
// channel in this file), 3 those within [lo, hi] ns after some time of `times` (ttt x 2 ns - t; reduce_run.py's rule).
struct Rules {
  int fallback = 1;                                   // a channel without a rule of its own or of its board
  std::map<int, int> chan, board;
  std::map<int, std::vector<Long64_t>> entries;
  std::vector<Long64_t> times;
  Long64_t lo = 0, hi = 0;
  void set_chan(int c, int r) { chan[c] = r; }
  void set_board(int b, int r) { board[b] = r; }
  void set_entries(int c, const void* p, size_t n) {  // p: numpy int64, sorted
    auto q = static_cast<const Long64_t*>(p); entries[c].assign(q, q + n); }
  void set_times(const void* p, size_t n, Long64_t l, Long64_t h) {
    auto q = static_cast<const Long64_t*>(p); times.assign(q, q + n); lo = l; hi = h; }
  int rule_of(int id) const {
    auto c = chan.find(id);
    if (c != chan.end()) return c->second;
    auto b = board.find((id - 10000) / 10);
    return b != board.end() ? b->second : fallback;
  }
  bool near(ULong64_t ttt) const {
    const Long64_t t = (Long64_t)ttt * 2;
    auto it = std::lower_bound(times.begin(), times.end(), t - hi);
    return it != times.end() && *it <= t - lo;
  }
};
struct Out {
  std::string damaged;                                // why the reading stopped before the file's end ("": it did not)
  ULong64_t records = 0, kept = 0;
  std::vector<int> chans;                             // in the order they came first
  std::vector<int> rule;
  std::vector<ULong64_t> n, nkept, ttt_first, tbusy_first, ttt_last, tbusy_last, ttt_min, ttt_max;
  std::vector<ULong64_t> s_hash, s_ttt, s_tbusy;      // per channel over EVERY record (wrapping sums): two readings
  std::vector<int> k_chan;                            // the kept records in file order: channel, entry, ttt, tbusy,
  std::vector<Long64_t> k_entry;                      // nsamps and reduce_run::read's checksum of the samples
  std::vector<ULong64_t> k_ttt, k_tbusy, k_hash;
  std::vector<UInt_t> k_ns;
};
// raw2root_new record by record (the same reading, stops and values; every record counts for the graphs, t2prev and
// the buffer that short records leave stale), but only the records the rules keep are filled into the trees.
// raw_order: the graphs first and then the trees in the order they came (raw2root_new); else the trees by channel and
// then the graphs (reduce_run.py's reduced files).
// The paths come as std::string objects made per call (1.6.0): cppyy keeps a Python str argument in a buffer of the
// function, so a second thread's call (GIL released) overwrote the first one's path (two files written as one).
bool convert(const std::string& dat_path, const std::string& root_path, int comp, const Rules& rules, bool raw_order,
             Out& out)
{
  const char* dat = dat_path.c_str();
  const char* root = root_path.c_str();
  FILE* fp = std::fopen(dat, "rb");
  if (!fp) { out.damaged = "cannot open the .dat file"; return false; }
  std::vector<char> io(1 << 24);
  std::setvbuf(fp, io.data(), _IOFBF, io.size());
  std::fseek(fp, 0, SEEK_END);
  const long fend = std::ftell(fp);
  if (fend < 0) { std::fclose(fp); out.damaged = "cannot read the size of the .dat file"; return false; }
  const uint64_t fsize = fend;
  std::fseek(fp, 0, SEEK_SET);
  static std::vector<uint32_t> x_numb = [] {         // (made once, also when two threads convert: C++11 statics)
    std::vector<uint32_t> v(10000000);
    for (uint32_t i = 0; i < v.size(); ++i) v[i] = i;
    return v;
  }();
  std::vector<uint16_t> buffer(8388607, 0);          // raw2root_new's buffer, as fresh as in its own process
  std::unique_ptr<TFile> f(TFile::Open(root, "RECREATE", "", comp));
  if (!f || f->IsZombie()) { std::fclose(fp); out.damaged = "cannot write the ROOT file"; return false; }
  unsigned int size = 0, id = 0;
  ULong64_t ttt = 0, tbusy = 0;
  uint32_t nsamps = 0, xmin = 0, xmax = 0;
  float baseline = 0, rms = 0;
  double t2prev = 0, area = 0;
  std::map<int, uint64_t> ttt_raw;
  std::map<int, double> time_bw;
  std::map<int, double> ch_time_bw[8];
  std::map<int, TTree*> trees;
  std::vector<TTree*> made;
  std::map<int, size_t> slot;
  uint64_t tot2 = 0;
  bool ioerr = false;                                 // a read that failed (network, disk): not the file's end
  while (true) {
    uint32_t header = 0;
    if (std::fread(&header, 4, 1, fp) != 1) {         // a piece of a header at the end: the end; else an error
      ioerr = std::ferror(fp) || tot2 + 4 <= fsize;
      break;
    }
    const int protocol = header >> 24;
    const uint32_t evtsize = header & 0xFFFFFF;
    if (protocol != 0xb1 && protocol != 0xb2) { out.damaged = Form("bad protocol 0x%x at byte %llu", protocol,
                                                                     (unsigned long long)tot2); break; }
    if (evtsize < 24) { out.damaged = Form("record length %u at byte %llu", evtsize, (unsigned long long)tot2); break; }
    size = evtsize - 24;
    tot2 += 24 + (uint64_t)size;
    if (tot2 > fsize) break;                          // the last record is not complete
    if (std::fread(&id, 4, 1, fp) != 1 || std::fread(&ttt, 8, 1, fp) != 1 || std::fread(&tbusy, 8, 1, fp) != 1 ||
        std::fread(buffer.data(), 1, size, fp) != size) { ioerr = true; break; }
    const int board = (id - 10000) / 10;
    const int chn = (id - 10000) - (board * 10);
    if (!(chn >= 0 && chn <= 7)) { out.damaged = Form("unexpected channel id %u", id); break; }
    auto sl = slot.find(id);
    if (sl == slot.end()) {
      sl = slot.emplace(id, out.chans.size()).first;
      out.chans.push_back(id);
      out.rule.push_back(rules.rule_of(id));
      for (auto v : {&out.n, &out.nkept, &out.ttt_first, &out.tbusy_first, &out.ttt_last, &out.tbusy_last,
                     &out.ttt_min, &out.ttt_max, &out.s_hash, &out.s_ttt, &out.s_tbusy})
        v->push_back(0);
      if (out.rule.back() != 0) {
        f->cd();
        TTree* t = new TTree(Form("ch%d", id), "");
        t->Branch("ttt", &ttt, "ttt/l");
        t->Branch("tbusy", &tbusy, "tbusy/l");
        t->Branch("nsamps", &nsamps, "nsamps/i");
        t->Branch("x_numb", x_numb.data(), "x_numb[nsamps]/i");
        t->Branch("chdata", buffer.data(), "chdata[nsamps]/s");
        t->Branch("t2prev", &t2prev, "t2prev/D");
        t->Branch("xmin", &xmin, "xmin/i");
        t->Branch("xmax", &xmax, "xmax/i");
        t->Branch("rms", &rms, "rms/F");
        t->Branch("baseline", &baseline, "baseline/F");
        t->Branch("area", &area, "area/D");
        trees[id] = t;
        made.push_back(t);
      }
    }
    const size_t s = sl->second;
    const int nsec = int(ttt * 2E-9);
    time_bw[nsec] += evtsize * 1.0 / (1024 * 1024);
    ch_time_bw[chn][nsec] += evtsize * 1.0 / (1024 * 1024);
    nsamps = size / 2;
    t2prev = (ttt - ttt_raw[id]) * 2E-9;
    ttt_raw[id] = ttt;
    const Long64_t entry = out.n[s];
    bool keep = false;
    switch (out.rule[s]) {
      case 1: keep = true; break;
      case 2: { auto e = rules.entries.find(id);
                keep = e != rules.entries.end() && std::binary_search(e->second.begin(), e->second.end(), entry); }
              break;
      case 3: keep = rules.near(ttt); break;
    }
    ULong64_t h = 0;                                  // reduce_run::read's checksum of the samples
    for (UInt_t k = 0; k < nsamps; ++k)
      h += (ULong64_t(buffer[k]) + 1ULL) * ((ULong64_t(k) + 1ULL) * 0x9E3779B97F4A7C15ULL);
    out.s_hash[s] += h; out.s_ttt[s] += ttt; out.s_tbusy[s] += tbusy;
    if (out.n[s] == 0) { out.ttt_first[s] = ttt; out.tbusy_first[s] = tbusy; out.ttt_min[s] = out.ttt_max[s] = ttt; }
    out.ttt_min[s] = std::min(out.ttt_min[s], ttt); out.ttt_max[s] = std::max(out.ttt_max[s], ttt);
    out.ttt_last[s] = ttt; out.tbusy_last[s] = tbusy;
    ++out.n[s];
    ++out.records;
    if (keep) {                                       // (raw2root_new's values of the record: only when it is kept)
      rms = rms_of(buffer.data(), 20);
      baseline = get_baseline(buffer.data(), 20);
      area = 0;
      for (int x = 35; x <= 100; x++) {
        area += (baseline - buffer[x]);
      }
      xmin = get_min_xnumb(buffer.data(), 10, nsamps - 10, xmax);
      trees[id]->Fill();
      ++out.nkept[s];
      ++out.kept;
      out.k_chan.push_back(id); out.k_entry.push_back(entry); out.k_ttt.push_back(ttt);
      out.k_tbusy.push_back(tbusy); out.k_hash.push_back(h); out.k_ns.push_back(nsamps);
    }
    if (tot2 >= fsize) break;
  }
  std::fclose(fp);
  if (ioerr) {                                        // (the .dat is fine: try again later)
    out.damaged = Form("read error near byte %llu of the .dat file (network or disk)", (unsigned long long)tot2);
    return false;
  }
  f->cd();
  auto graph = [](const std::map<int, double>& m, const char* name) {
    std::vector<double> x, y;
    for (auto& kv : m) { x.push_back(kv.first); y.push_back(kv.second); }
    TGraph g(x.size(), x.empty() ? nullptr : x.data(), y.empty() ? nullptr : y.data());
    g.Write(name);
  };
  auto graphs = [&]() {
    graph(time_bw, "bw_vs_time");
    for (int j = 0; j < 8; ++j) graph(ch_time_bw[j], Form("bw_vs_time_ch%d", j));
  };
  if (raw_order) {
    graphs();
    for (TTree* t : made) t->Write();
  } else {
    for (auto& kv : trees) kv.second->Write();
    graphs();
  }
  bool werr = f->TestBit(TFile::kWriteError);
  f->Close();                                         // (writes the keys and the header: may fail too)
  werr = werr || f->TestBit(TFile::kWriteError);
  if (werr) { out.damaged = "error writing the ROOT file (disk full?)"; return false; }
  return true;
}
// Step 5 from step 1's files (1.2.0): each channel's listed rows of its tree in root/ (src 0) or in the LYSO
// candidates (src 1) into dest, the trees by channel, then root/'s graphs (as reduce_run.py's reduced files).
std::string copy_reduced(const char* tofroot, const char* candroot, const char* dest, int comp, size_t nchan,
                         const void* chans_p, const void* src_p, const void* starts_p, const void* rows_p)
{
  auto chans = static_cast<const Long64_t*>(chans_p), src = static_cast<const Long64_t*>(src_p);
  auto starts = static_cast<const Long64_t*>(starts_p), rows = static_cast<const Long64_t*>(rows_p);
  std::unique_ptr<TFile> a(TFile::Open(tofroot, "READ")), b(TFile::Open(candroot, "READ"));
  if (!a || a->IsZombie() || !b || b->IsZombie()) return "cannot open the files of step 1";
  std::unique_ptr<TFile> f(TFile::Open(dest, "RECREATE", "", comp));
  if (!f || f->IsZombie()) return "cannot write the reduced file";
  for (size_t j = 0; j < nchan; ++j) {
    TFile* in = src[j] ? b.get() : a.get();
    TTree* t = nullptr;
    in->GetObject(Form("ch%lld", (long long)chans[j]), t);
    if (!t) return Form("no tree ch%lld in %s", (long long)chans[j], in->GetName());
    f->cd();
    TTree* o = t->CloneTree(0);
    for (Long64_t k = starts[j]; k < starts[j + 1]; ++k) {
      if (t->GetEntry(rows[k]) <= 0) return Form("ch%lld: entry %lld cannot be read", (long long)chans[j],
                                                 (long long)rows[k]);
      o->Fill();
    }
    o->Write();
    delete o;
  }
  std::vector<std::string> names{"bw_vs_time"};
  for (int j = 0; j < 8; ++j) names.push_back(Form("bw_vs_time_ch%d", j));
  for (auto& nm : names) {
    std::unique_ptr<TObject> g(a->Get(nm.c_str()));
    if (!g) return "no graph " + nm + " in root/";
    f->cd();
    g->Write(nm.c_str());
  }
  bool werr = f->TestBit(TFile::kWriteError);
  f->Close();
  werr = werr || f->TestBit(TFile::kWriteError);
  return werr ? "error writing the reduced file (disk full?)" : "";
}
}
""")


class Stop(Exception):
    """A step that cannot be done now (its reason): the run stops, the files stay as they are."""


# ---- small things ----

def file_id(path):
    st = os.stat(path)
    return [os.path.basename(path), int(st.st_size), int(st.st_mtime_ns)]


def memory():
    v = {}
    with open("/proc/meminfo") as f:
        for line in f:
            k, rest = line.split(":", 1)
            v[k] = int(rest.split()[0])
    used = 100.0 * (v["MemTotal"] - v["MemAvailable"]) / v["MemTotal"]
    return used, (f"mem_used={used:.0f}% avail={v['MemAvailable'] / 2 ** 20:.1f}GiB "
                  f"swap_used={(v['SwapTotal'] - v['SwapFree']) / 1024:.0f}MiB")


def memory_ok(what):
    used, text = memory()
    if used >= MEM_STOP:
        print(f"STOP before {what}: {text} ({MEM_STOP} % or more in use). The 5 biggest memory users:", flush=True)
        subprocess.run("ps -eo user,pid,rss,etime,comm --sort=-rss | head -n 6", shell=True)
        return False
    return True


def dat_files(R):
    """The run's .dat files in file order: {name: path}."""
    found = {os.path.basename(p)[:-4]: p for p in glob.glob(os.path.join(R.dat, "*.dat"))
             if mc.run_key(p) and os.path.getsize(p)}         # an empty .dat: no ROOT file, as from the DAQ
    return dict(sorted(found.items(), key=lambda kv: mc.run_key(kv[0])[1]))


def root_files(R):
    return sorted(glob.glob(os.path.join(R.root, "*.root")))


def read_record(R):
    path = os.path.join(R.run, mc.DIRECT_FILE)
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def write_record(R, rec):
    rr.write_json(os.path.join(R.run, mc.DIRECT_FILE), rec)


def lock_run(R):
    """The run's lock (its single_run_analysis.log, as the analysis scripts take it), unless they called this script
    (they hold it themselves)."""
    if os.environ.get(LOCKED_ENV):
        return None
    fh = open(os.path.join(R.run, "single_run_analysis.log"), "a")
    if os.fstat(fh.fileno()).st_uid == os.getuid():
        os.fchmod(fh.fileno(), 0o664)              # (the group's other account can take the lock too)
    try:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        fh.close()
        raise Stop("another analysis works on the run now (single_run_analysis.sh or combine_run_analysis.sh): "
                   "try again when it is done")
    return fh


def report(phase, k=0, n=0):
    """The pass's progress for the bars of single_run_analysis.sh / combine_run_analysis.sh: one line "phase k n" in
    $DAQYY_PROGRESS_FILE (they set it; nothing without it)."""
    path = os.environ.get("DAQYY_PROGRESS_FILE")
    if not path:
        return
    try:
        with open(path + ".tmp", "w") as fh:
            fh.write(f"{phase} {k} {n}\n")
        os.replace(path + ".tmp", path)
    except OSError:
        pass


def read_gate():
    """combine_run_analysis.sh --parallel: one direct pass at a time reads its .dat files over the network (two at
    once share the 1 Gbit/s link and push each other's files out of the page cache, so the second reading of each
    file goes over the network again). The lock file is $DAQYY_READ_GATE; None without it."""
    path = os.environ.get("DAQYY_READ_GATE")
    if not path:
        return None
    fh = open(path, "a")
    try:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        report("wait")
        print("  waiting: another run's direct pass reads its .dat files now (one at a time: --parallel)", flush=True)
        t0 = time.time()
        fcntl.flock(fh, fcntl.LOCK_EX)
        print(f"  ... its turn after {mc.clock(time.time() - t0)} of waiting", flush=True)
    return fh


def warm_up():
    """Compile the C++ of passes A and B now (1.6.0): the first call of direct_run::convert compiles it, 22 s on a
    quiet machine and ~1 min under load, holding the GIL all along, so the read-ahead threads stood still with the
    read gate taken (combine --parallel: the link idle). A call without a file returns at once, compiled."""
    t0 = time.time()
    ROOT.direct_run.convert(ROOT.std.string(""), ROOT.std.string(""), COMPRESSION, ROOT.direct_run.Rules(), False,
                            ROOT.direct_run.Out())
    if time.time() - t0 > 2:
        print(f"  (its C++ compiled in {mc.clock(time.time() - t0)})", flush=True)


def lyso_of(first):
    """The setup of the run, the board of its LYSO corners (None without a LYSO) and their channels."""
    setup = mc.choose_setup(None, first)
    det = getattr(setup, "detectors", {}).get("LYSO", {})
    chans = [int(det[k]) for k in "PQRS" if k in det]
    boards = {mc.channel_board(c) for c in chans}
    if len(chans) != 4 or len(boards) != 1:
        return setup, None, chans
    return setup, boards.pop(), chans


def written_whole(path, what):
    """Stop unless the ROOT file just written is on the disk whole: no write error held back by the network disk
    (fsync reports it), and ROOT opens it without a recovery, its recorded end at the file's end."""
    try:
        fd = os.open(path, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
    except OSError as e:
        raise Stop(f"{what}: writing the ROOT file failed ({e})")
    f = ROOT.TFile.Open(path)
    ok = bool(f) and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered) and f.GetEND() == os.path.getsize(path)
    if f:
        f.Close()
    if not ok:
        raise Stop(f"{what}: the ROOT file written is not whole (disk full or a network error?)")


def run_convert(dat, dest, rules, raw_order):
    """One .dat file -> dest (written under another name first). Returns the C++ result as numpy arrays."""
    tmp = os.path.join(os.path.dirname(dest), f".{os.path.basename(dest)}.{os.getpid()}.part")
    out = ROOT.direct_run.Out()
    try:
        if not ROOT.direct_run.convert(ROOT.std.string(dat), ROOT.std.string(tmp), COMPRESSION, rules, raw_order,
                                       out):       # (std::string per call: two threads convert at once)
            raise Stop(f"{os.path.basename(dat)}: {out.damaged}")
        written_whole(tmp, os.path.basename(dat))
        os.replace(tmp, dest)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)

    def arr(v, dt):
        return np.array(np.asarray(v), dtype=dt, copy=True) if v.size() else np.zeros(0, dt)
    res = argparse.Namespace(damaged=str(out.damaged), records=int(out.records), kept=int(out.kept))
    for k, dt in (("chans", np.int64), ("rule", np.int64), ("n", np.int64), ("nkept", np.int64),
                  ("ttt_first", np.uint64), ("tbusy_first", np.uint64), ("ttt_last", np.uint64),
                  ("tbusy_last", np.uint64), ("s_hash", np.uint64), ("s_ttt", np.uint64), ("s_tbusy", np.uint64),
                  ("k_chan", np.int64), ("k_entry", np.int64), ("k_ttt", np.uint64),
                  ("k_tbusy", np.uint64), ("k_hash", np.uint64), ("k_ns", np.int64), ("ttt_min", np.uint64),
                  ("ttt_max", np.uint64)):
        setattr(res, k, arr(getattr(out, k), dt))
    return res


def clean_parts(folder):
    """Remove the .part / .tmp.npz files of conversions and writes that were killed (their process is gone)."""
    for p in glob.glob(os.path.join(folder, ".*.part")) + glob.glob(os.path.join(folder, "*.tmp.npz")):
        pid = p.rsplit(".", 2)[-2] if p.endswith(".part") else p.rsplit(".", 3)[-3]
        if pid.isdigit() and not os.path.exists(f"/proc/{pid}"):
            os.remove(p)
            print(f"  removed {os.path.basename(p)}, left by a conversion that was killed")


def drop_kept(R):
    """The kept-entry files of root_reduced/ (only once reduction.json is written: the swap must not take them)."""
    for p in glob.glob(os.path.join(R.reduced, f".*{KEPT_SUFFIX}")):
        os.remove(p)
    clean_parts(R.reduced)


# ---- step 1: the TOF channels into root/ (or every channel with --full) ----

def converted(R, f, dat):
    if not f or f.get("dat") != file_id(dat):
        return False
    root = os.path.join(R.root, os.path.basename(dat)[:-4] + ".root")
    return os.path.isfile(root) and f.get("root") == file_id(root) and \
        npz_json(work_file(R, os.path.basename(dat)[:-4], "tof")).get("root") == f["root"]


def convert_tof(R, rec, setup, lyso_board):
    dats = dat_files(R)
    files = rec.setdefault("files", {})
    for stem in list(files):
        if stem not in dats:
            raise Stop(f"{stem}.dat is gone, but its TOF channels were converted: the run is not complete")
    os.makedirs(R.root, exist_ok=True)
    clean_parts(R.root)
    todo = [s for s, d in dats.items() if not converted(R, files.get(s), d)]
    stems = list(dats)
    M = lyso_measuring(R, dats)
    if not todo and all(work_done(R, s, files[s], M) for s in stems):
        return 0
    warm_up()                                   # (before the gate: compiled while another run reads)
    gate = read_gate()                          # (--parallel: one reading pass at a time)
    rec["state"] = "converting"
    write_record(R, rec)
    os.makedirs(os.path.join(R.run, mc.DIRECT_WORK), exist_ok=True)
    clean_parts(os.path.join(R.run, mc.DIRECT_WORK))
    pool, pending = ThreadPoolExecutor(1), [None]

    def queue(j):              # the work of file j (its neighbours' TOF lists are there), one at a time
        stem = stems[j]
        if work_done(R, stem, rec["files"][stem], M):
            return
        if pending[0] is not None:
            pending[0].result()
        M.pa.declare()                           # (its C++; and ROOT's thread safety, before the first thread)
        ROOT.direct_run.convert.__release_gil__ = True     # (pass A and pass B convert at the same time)
        times = np.sort(np.concatenate([npz_array(work_file(R, stems[k], "tof"), "k_ttt").astype(np.int64)
                                        for k in range(max(j - 1, 0), min(j + 2, len(stems)))])) * rr.TICK_NS
        pending[0] = pool.submit(file_work, R, stem, dats[stem], rec["files"][stem], times, M, lyso_board)
    def needs(j):              # file j is still to be read: its pass A or pass B to do
        return stems[j] in todo or not work_done(R, stems[j], rec["files"].get(stems[j]), M)
    ROOT.direct_run.convert.__release_gil__ = True         # (the read-ahead threads go on during pass A, file 0 too)
    ahead = None
    try:
        for i, stem in enumerate(stems):
            report("convert", i, len(stems))
            if ahead is not None:
                ahead.wait()                   # file i is in memory: read ahead while file i - 1 was converted
                ahead = None
            if i + 1 < len(stems) and needs(i + 1) and cache_room(dats[stems[i + 1]]):
                ahead = ReadAhead(dats[stems[i + 1]])
            if stem in todo:
                convert_one(R, rec, setup, lyso_board, dats, stem, todo.index(stem), len(todo))
            if i:
                queue(i - 1)
        if gate:                       # every file is read: the next run's reading starts (1.6.0; the second
            gate.close()               # reading of the last files is from the page cache)
            gate = None
        queue(len(stems) - 1)
        if pending[0] is not None:
            pending[0].result()
        report("convert", len(stems), len(stems))
    finally:
        if ahead is not None:
            ahead.stop()
        pool.shutdown(wait=True)
        if gate:
            gate.close()
    return len(todo)


def convert_one(R, rec, setup, lyso_board, dats, stem, i, n_todo):
    """Pass A of one .dat file (its one reading over the network): the TOF channels into root/, every TOF record's
    entry, time and checksum into direct_work/<stem>.tof.npz."""
    files = rec["files"]
    if not memory_ok(f"converting {stem}"):
        raise Stop("memory")
    if shutil.disk_usage(R.run).free < rr.FREE_MIN:
        raise Stop(f"less than {rr.FREE_MIN / 1e9:.0f} GB free on the run's disk")
    t0 = time.time()
    before = file_id(dats[stem])
    rules = ROOT.direct_run.Rules()
    rules.fallback = 1
    rules.set_board(int(lyso_board), 0)
    for c in setup.channels:                 # a paddle end on the LYSO board (none so far) stays
        if mc.channel_board(c) == lyso_board:
            rules.set_chan(int(c), 1)
    dest = os.path.join(R.root, stem + ".root")
    out = run_convert(dats[stem], dest, rules, raw_order=False)
    if file_id(dats[stem]) != before:
        os.remove(dest)
        raise Stop(f"{stem}.dat changed while it was converted (still being written?)")
    fin = ROOT.TFile.Open(dest)                   # read back: every converted channel with all its records
    bad = [int(c) for c, r, n in zip(out.chans, out.rule, out.n) if r and
           (not fin or not fin.Get(f"ch{int(c)}") or fin.Get(f"ch{int(c)}").GetEntries() != n)]
    if fin:
        fin.Close()
    if bad:
        os.remove(dest)
        raise Stop(f"{stem}: root/ file read back without all records of ch{bad[0]} (disk full?)")
    files[stem] = {"dat": before, "root": file_id(dest), "records": out.records,
                   "damaged": out.damaged, "converted": sorted(int(c) for c, r in zip(out.chans, out.rule) if r),
                   "channels": {str(int(c)): [int(out.n[j]), int(out.ttt_first[j]), int(out.tbusy_first[j]),
                                              int(out.ttt_last[j]), int(out.tbusy_last[j])]
                                for j, c in enumerate(out.chans)},
                   "sums": {str(int(c)): [int(out.s_hash[j]), int(out.s_ttt[j]), int(out.s_tbusy[j])]
                            for j, c in enumerate(out.chans)}}
    save_npz(work_file(R, stem, "tof"), {"dat": before, "root": files[stem]["root"]},
             **{k: getattr(out, k) for k in ("k_chan", "k_entry", "k_ttt", "k_tbusy", "k_hash", "k_ns")})
    rec["files"] = dict(sorted(files.items(), key=lambda kv: mc.run_key(kv[0])[1]))
    write_record(R, rec)
    n_tof = int(sum(out.n[j] for j, r in enumerate(out.rule) if r))
    print(f"  [{i + 1}/{n_todo}] {stem}: {out.records:,} records, {n_tof:,} of them TOF -> root/"
          f"{'  WARNING: ' + out.damaged if out.damaged else ''}  ({time.time() - t0:.0f} s)", flush=True)


def work_file(R, stem, kind):
    """direct_work/<stem>.<kind>.npz (tof, cand: pass A and B) or .cand.root (the LYSO candidates)."""
    return os.path.join(R.run, mc.DIRECT_WORK, f"{stem}.{kind}" + ("" if kind.endswith(".root") else ".npz"))


def save_npz(path, key, **arrays):
    tmp = f"{path[:-4]}.{os.getpid()}.tmp.npz"
    np.savez(tmp, key=np.array(json.dumps(key)), **arrays)
    os.replace(tmp, path)


def npz_json(path, name="key"):
    try:
        with np.load(path, allow_pickle=False) as z:
            return json.loads(str(z[name]))
    except (OSError, ValueError, KeyError, EOFError):
        return {}


def npz_array(path, name):
    with np.load(path, allow_pickle=False) as z:
        return z[name]


def npz_all(path):
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def work_done(R, stem, f, M=None):
    """Pass B of a file done for the .dat file step 1 converted: its LYSO candidates (step 5) and, with M, its
    measurement with the key pqrs_area.py gives it now (step 3)."""
    k = npz_json(work_file(R, stem, "cand"))
    cand = work_file(R, stem, "cand.root")
    if not f or k.get("dat") != f.get("dat") or not os.path.isfile(cand) or k.get("cand_root") != file_id(cand):
        return False
    dat = os.path.join(R.dat, stem + ".dat")
    return M is None or (os.path.isfile(dat) and npz_json(M.pa.measured_path(dat)) == M.key(dat))


def lyso_measuring(R, dats):
    """pqrs_area.py's measuring of the LYSO corners for this run (its own defaults and functions)."""
    import pqrs_area as pa
    args = pa.arg_parser().parse_args([R.run])
    try:
        _, ref, nb, chans, _, signs = pa.measure_setup(next(iter(dats.values())), args)
    except SystemExit as err:
        raise Stop(f"the LYSO measuring of pqrs_area.py: {err}")
    return argparse.Namespace(pa=pa, args=args, ref=ref, nb=nb, chans=chans, signs=signs,
                              key=lambda dat: pa.measured_key(dat, chans, signs, ref, nb, args))


def file_work(R, stem, dat, f, times, M, lyso_board):
    """Pass B of one .dat file, read again while it is in the page cache (no second reading over the network):
    its LYSO corners measured as pqrs_area.py measures them, and the LYSO board's records within the reduction's
    window of a TOF record of this file or its neighbours (a superset of what step 5 keeps) into the candidates."""
    pa = M.pa
    t_start = time.time()
    path, key = pa.measured_path(dat), M.key(dat)
    rules = ROOT.direct_run.Rules()
    rules.fallback = 0
    rules.set_board(int(lyso_board), 3)
    rules.set_times(times if len(times) else np.zeros(1, np.int64), len(times), int(rr.WINDOW_NS[0]),
                    int(rr.WINDOW_NS[1]))
    cand = work_file(R, stem, "cand.root")
    side = ThreadPoolExecutor(1) if pa._threads() >= 3 else None   # 1.6.0: the candidates beside the measuring
    try:                                       # (both read the page cache; a thread more: only with 3 or more per run)
        conv = side.submit(run_convert, dat, cand, rules, False) if side else None
        err = None
        try:
            if npz_json(path) != key:
                pa.save_measured(path, key, pa.measure_file(dat, M.chans, M.signs, M.ref, M.nb, M.args))
        except SystemExit as e:
            err = Stop(f"{stem}: measuring the LYSO corners: {e}")
        if err and not conv:
            raise err
        out = conv.result() if conv else run_convert(dat, cand, rules, raw_order=False)
        if err:
            raise err
    finally:
        if side:
            side.shutdown(wait=True)
        drop_cache(dat)
    n = {str(int(c)): int(v) for c, v in zip(out.chans, out.n)}
    sums = {str(int(c)): [int(out.s_hash[j]), int(out.s_ttt[j]), int(out.s_tbusy[j])] for j, c in enumerate(out.chans)}
    if file_id(dat) != f["dat"] or n != {c: v[0] for c, v in f["channels"].items()} or sums != f["sums"] or \
            out.damaged != f["damaged"]:
        os.remove(cand)
        raise Stop(f"{stem}: its second reading (page cache) differs from the first: the .dat file changed?")
    reach = {str(int(c)): [int(out.ttt_min[j]), int(out.ttt_max[j])] for j, c in enumerate(out.chans) if out.rule[j] == 3}
    save_npz(work_file(R, stem, "cand"), {"dat": f["dat"], "cand_root": file_id(cand), "n": n, "sums": sums,
                                          "records": out.records, "damaged": out.damaged, "ttt_range": reach},
             times=times, **{k: getattr(out, k) for k in ("k_chan", "k_entry", "k_ttt", "k_tbusy", "k_hash", "k_ns")})
    n_lyso = sum(v for c, v in n.items() if mc.channel_board(int(c)) == lyso_board)
    print(f"      {stem}: LYSO measured, {out.kept:,} of {n_lyso:,} LYSO-board records near a TOF record "
          f"(second reading, page cache: {time.time() - t_start:.0f} s)", flush=True)


READ_AHEAD_STREAMS = 2        # 1.4.0: the next .dat file is read into the page cache in this many parallel streams
READ_AHEAD_CHUNK = 8 << 20    # bytes per read
READ_AHEAD_ROOM = 3           # only while the memory available holds 3 such files (the cache holds up to 3 at once)


class ReadAhead:
    """A .dat file read into the page cache in the background, in READ_AHEAD_STREAMS parallel streams, each a part of
    the file: one NFS stream gets ~66 MB/s over the 1 Gbit/s link, two fill it (~124 MB/s). While pass A converts file
    i (from memory) and pass B measures file i - 1, file i + 1 comes in at the link's full speed. Only the page cache
    changes: the bytes read are thrown away."""

    def __init__(self, path):
        self.halt, self.threads = threading.Event(), []
        size = os.path.getsize(path)
        step = max(-(-size // READ_AHEAD_STREAMS), 1)
        for a in range(0, size, step):
            t = threading.Thread(target=self._read, args=(path, a, min(size, a + step)), daemon=True)
            t.start()
            self.threads.append(t)

    def _read(self, path, a, b):
        buf = memoryview(bytearray(READ_AHEAD_CHUNK))
        try:
            fd = os.open(path, os.O_RDONLY)
        except OSError:
            return
        try:
            pos = a
            while pos < b and not self.halt.is_set():
                n = os.preadv(fd, [buf[:min(READ_AHEAD_CHUNK, b - pos)]], pos)     # (the GIL is free meanwhile)
                if n <= 0:
                    break
                pos += n
        except OSError:
            pass
        finally:
            os.close(fd)

    def wait(self):
        for t in self.threads:
            t.join()

    def stop(self):
        self.halt.set()
        self.wait()


def cache_room(path):
    """Room in memory to read a file ahead: MemAvailable holds READ_AHEAD_ROOM files of its size."""
    try:
        size = os.path.getsize(path)
        with open("/proc/meminfo") as f:
            avail = next(int(line.split()[1]) * 1024 for line in f if line.startswith("MemAvailable:"))
        return avail >= READ_AHEAD_ROOM * size
    except (OSError, StopIteration, ValueError):
        return False


def read_ahead(*paths):
    """Files read front to back into the page cache right before ROOT reads them in many small pieces (2026-12-19):
    on this NFS a file is out of memory once written or renamed, and over a busy link (another run's .dat files coming
    in) each small read waited behind that traffic (step 5 of run 233, combine --parallel 3: 630 s instead of ~100 s,
    20-40 s per file instead of 4-5 s)."""
    buf = bytearray(8 << 20)
    for p in paths:
        try:
            with open(p, "rb", buffering=0) as fh:
                while fh.readinto(buf):
                    pass
        except OSError:
            pass


def drop_cache(path):
    """The page cache of a .dat file both readings are done with: read twice, its pages count as in use and would push
    out the next files (read once so far), which the second reading then takes over the network again."""
    try:
        fd = os.open(path, os.O_RDONLY)
        try:
            os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
        finally:
            os.close(fd)
    except OSError:
        pass


class Missing(Stop):
    """Step 1's LYSO candidates of a file may lack a record step 5 keeps: that file is reduced from its .dat."""


def reduce_from_work(R, s, f, dest, tev, want, lyso_board):
    """Step 5 of one file from step 1's files (1.2.0: no second reading of the .dat over the network): root/'s TOF
    records of L0's kept events and the LYSO candidates within the window of a kept event; returns what run_convert
    returns for the .dat way (the checks of step 5 are the same)."""
    T, C = npz_all(work_file(R, s, "tof")), npz_all(work_file(R, s, "cand"))
    key = json.loads(str(C["key"]))
    lo, hi = rr.WINDOW_NS
    chans, src, rows, parts = [], [], [], []
    for c in sorted(int(x) for x in key["n"]):
        if mc.channel_board(c) == lyso_board:            # the LYSO board: the candidates near a kept event
            t0, t1 = (int(v) * rr.TICK_NS for v in key["ttt_range"][str(c)])
            reach = tev[(tev >= t0 - hi) & (tev <= t1 - lo)]  # every kept event a record of this file can be near
            if not np.isin(reach, C["times"]).all():      # (then each record kept is a candidate: near such a time)
                raise Missing(f"ch{c} has records near a kept event out of the candidates' reach")
            km = C["k_chan"] == c
            t = C["k_ttt"][km].astype(np.int64) * rr.TICK_NS
            j = np.minimum(np.searchsorted(tev, t - hi), max(len(tev) - 1, 0))
            r = np.nonzero((tev[j] >= t - hi) & (tev[j] <= t - lo))[0] if len(tev) else np.zeros(0, np.int64)
            chans.append(c); src.append(1); rows.append(r); parts.append((C, km, r))
        else:                                            # TOF: L0's kept entries (every record is in root/)
            loc = want[c][0] if c in want else np.zeros(0, np.int64)
            km = T["k_chan"] == c
            chans.append(c); src.append(0); rows.append(loc); parts.append((T, km, loc))
    tmp = os.path.join(os.path.dirname(dest), f".{os.path.basename(dest)}.{os.getpid()}.part")
    read_ahead(os.path.join(R.root, s + ".root"), work_file(R, s, "cand.root"))
    try:
        err = ROOT.direct_run.copy_reduced(
            os.path.join(R.root, s + ".root"), work_file(R, s, "cand.root"), tmp, COMPRESSION, len(chans),
            np.array(chans, np.int64), np.array(src, np.int64),
            np.concatenate([[0], np.cumsum([len(x) for x in rows])]).astype(np.int64),
            np.concatenate(rows + [np.zeros(1, np.int64)]).astype(np.int64))
        if str(err):
            raise Stop(f"{s}: {err}")
        written_whole(tmp, s)
        os.replace(tmp, dest)
        read_ahead(dest)                # read back below, channel by channel (a renamed file is not in memory)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    out = argparse.Namespace(chans=np.array(chans, np.int64), n=np.array([key["n"][str(c)] for c in chans], np.int64),
                             records=int(key["records"]), damaged=str(key["damaged"]))
    for k in ("k_chan", "k_entry", "k_ttt", "k_tbusy", "k_hash", "k_ns"):
        setattr(out, k, np.concatenate([Z[k][km][r] for Z, km, r in parts]) if parts else np.zeros(0))
    for i, k in enumerate(("s_hash", "s_ttt", "s_tbusy")):
        setattr(out, k, np.array([key["sums"][str(c)][i] for c in chans], np.uint64))
    out.kept = int(len(out.k_chan))
    return out


def drop_work(R):
    """direct_work/ once the run is reduced (its files served steps 3 and 5 only)."""
    w = os.path.join(R.run, mc.DIRECT_WORK)
    if os.path.isdir(w):
        shutil.rmtree(w)


def convert_full(R):
    """--full: every channel of every .dat file without its ROOT file, as raw2root_new (the .dat files stay)."""
    dats = dat_files(R)
    os.makedirs(R.root, exist_ok=True)
    clean_parts(R.root)
    todo = [s for s in dats if not os.path.isfile(os.path.join(R.root, s + ".root"))]
    for i, stem in enumerate(todo):
        if not memory_ok(f"converting {stem}"):
            raise Stop("memory")
        t0 = time.time()
        out = run_convert(dats[stem], os.path.join(R.root, stem + ".root"), ROOT.direct_run.Rules(), raw_order=True)
        print(f"  [{i + 1}/{len(todo)}] {stem}: {out.records:,} records -> root/"
              f"{'  WARNING: ' + out.damaged if out.damaged else ''}  ({time.time() - t0:.0f} s)", flush=True)
    return len(todo)


# ---- steps 2-4: L0, LYSO, Lu-176 histograms (their own scripts) ----

def l0_done(R, stems):
    p, s = os.path.join(R.l0, mc.L0_FILE), os.path.join(R.l0, "l0_summary.txt")
    work = [os.path.join(R.l0, mc.WORK_DIR, f) for f in ("pulses.root", mc.EVENTS_FILE)]
    if not all(os.path.isfile(x) for x in [p, s] + work) or os.path.getmtime(s) < os.path.getmtime(p):
        return False
    if any(os.path.getmtime(r) > os.path.getmtime(work[0]) for r in root_files(R)):
        return False                             # a file converted again after L0
    info = mc.read_info(p)
    raw = [os.path.basename(x) for x in (info.get("raw_files") or [info.get("raw_file")])]
    return raw == [st + ".root" for st in stems]


def lyso_done(R, rec, stems):
    rec_p, ev_p = os.path.join(R.pqrs, "partial_records.npz"), os.path.join(R.pqrs, "partial_events.npz")
    if not all(os.path.isfile(x) for x in (R.lyso, rec_p, ev_p, os.path.join(R.pqrs, "summary.txt"))):
        return False
    if rr.npz_key(rec_p, "key") != lyso_key(R, rec, stems):    # (1.1.2: the settings too, not only the files)
        return False
    st = os.stat(R.lyso)
    return rr.npz_key(rec_p, "events_file") == [os.path.basename(R.lyso), st.st_size, st.st_mtime_ns]


def lyso_key(R, rec, stems):
    """The key pqrs_area.py gives these .dat files' LYSO results now (its own defaults and functions: version,
    gate, window, channels, the setup's crystal ID map); None without an ID map (no per-run results then)."""
    import pqrs_area as pa                       # (its C++ is declared only when it measures)
    files = root_files(R)                        # its first file, as it finds them (root/, step 1)
    if not files:
        return None
    first = files[0]
    args = pa.arg_parser().parse_args([R.run])
    path = pa.id_map_path(args, argparse.Namespace(files=[first]))
    if path is None:
        return None
    return pa.records_key(R.run, pa.lyso_channels(args, first)[0], args, pa.read_id_map(path),
                          file_ids=[rec["files"][s]["dat"] for s in stems])


def hist_done(R):
    """The run's Lu-176 histograms have the key lyso_energy.py --partials-only gives them now (its own function:
    lyso_events.root, the .conf threshold, the binning, its PARTIAL_VERSION)."""
    if not (os.path.isfile(R.hist) and os.path.isfile(R.lyso)):
        return False
    where = os.path.join(DAQ, "L3", "lyso_energy")
    if where not in sys.path:
        sys.path.insert(0, where)
    import lyso_energy as le
    return rr.npz_key(R.hist, "key") == le.partial_key(R.run, mc.read_info(R.lyso))


STEP_ENV = dict(ROOT_HIST="0", PYTHONUNBUFFERED="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")


_STEPS = []         # the step scripts running now (1.6.0): stopped with this script, see stop_steps


def stop_steps():
    """This script stops (Ctrl-C, a kill from combine_run_analysis.sh, an error): the step scripts still running and
    their own children (L0 forks per step) get SIGTERM, SIGKILL after 10 s. Before 1.6.0 they went on alone and wrote
    on into the run, also after the run's lock was free again."""
    kids = {}
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                with open(f"/proc/{d}/stat") as fh:
                    kids.setdefault(int(fh.read().rsplit(")", 1)[1].split()[1]), []).append(int(d))
            except (OSError, ValueError, IndexError):
                pass
    tree, mine = [], {p.pid: p for p in _STEPS}
    todo = [pid for pid, p in mine.items() if p.poll() is None]
    while todo:
        pid = todo.pop()
        tree.append(pid)
        todo.extend(kids.get(pid, []))

    def alive():                # (a step script is reaped by poll(); its children by init)
        return [pid for pid in tree if (mine[pid].poll() is None if pid in mine else os.path.exists(f"/proc/{pid}"))]
    for sig in (signal.SIGTERM, signal.SIGKILL):
        left = alive()
        if not left:
            break
        for pid in left:
            try:
                os.kill(pid, sig)
            except OSError:
                pass
        end = time.time() + 10
        while time.time() < end and alive():
            time.sleep(0.2)
    _STEPS.clear()


def run_step(label, cmd):
    if not memory_ok(label):
        raise Stop("memory")
    print(f"\n---- {label}: {' '.join(cmd)}  ({memory()[1]})", flush=True)
    t0 = time.time()
    proc = subprocess.Popen(cmd, cwd=DAQ, env=dict(os.environ, **STEP_ENV))
    _STEPS.append(proc)
    rc = proc.wait()
    _STEPS.remove(proc)
    if rc:
        raise Stop(f"{label} failed (exit code {rc}; its messages are above)")
    print(f"---- {label}: done in {mc.clock(time.time() - t0)}", flush=True)


class Step:
    """A step's script started now beside others (1.5.0: L0 with LYSO, the histograms with the reduction; they read
    other files, and one after the other they took half of a run's pass): its messages are kept (a thread reads them)
    and shown whole when it ends, so the log reads step by step as before."""

    def __init__(self, label, cmd):
        self.label, self.lines, self.t0 = label, [], time.time()
        self.t_end = None
        self.head = f"\n---- {label}: {' '.join(cmd)}  ({memory()[1]})"
        self.proc = subprocess.Popen(cmd, cwd=DAQ, env=dict(os.environ, **STEP_ENV), stdin=subprocess.DEVNULL,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        _STEPS.append(self.proc)
        self.reader = threading.Thread(target=self._read, daemon=True)
        self.reader.start()

    def _read(self):
        for line in iter(self.proc.stdout.readline, b""):
            self.lines.append(line.decode("utf-8", "replace"))
        self.proc.stdout.close()
        self.t_end = time.time()                 # (its own time, not when its messages are shown)

    def finish(self):
        """Wait for its end, show its messages and time; Stop if it failed."""
        rc = self.proc.wait()
        if self.proc in _STEPS:
            _STEPS.remove(self.proc)
        self.reader.join()
        print(self.head, flush=True)
        sys.stdout.write("".join(self.lines))
        self.lines = []
        if rc:
            raise Stop(f"{self.label} failed (exit code {rc}; its messages are above)")
        print(f"---- {self.label}: done in {mc.clock((self.t_end or time.time()) - self.t0)}", flush=True)


def run_together(steps):
    """The steps [(label, cmd)] at the same time (one alone: as run_step); each one's messages when it ends, the first
    to end first. Stop for a step that failed once all have ended (a step that worked keeps its results)."""
    if len(steps) == 1:
        return run_step(*steps[0])
    if not memory_ok(" and ".join(label for label, _ in steps)):
        raise Stop("memory")
    print(f"\n---- {' and '.join(label for label, _ in steps)}: at the same time (they read other files); the "
          "messages of each follow when it ends", flush=True)
    running, failed = [Step(label, cmd) for label, cmd in steps], None
    while running:
        done = next((s for s in running if s.proc.poll() is not None), None)
        if done is None:
            time.sleep(0.5)
            continue
        running.remove(done)
        try:
            done.finish()
        except Stop as err:
            failed = failed or err
    if failed:
        raise failed


# ---- step 5: reduce ----

def reduce_direct(R, rec, keep_dat, before_swap=None):
    """reduce_run.py's reduction, from the .dat files (see the top). before_swap(): called once the reduced
    lyso_events.root is written, before the run counts as reduced (1.5.0: the histograms made beside it end there)."""
    t0 = time.time()
    name = os.path.basename(R.run)
    stems = list(rec["files"])
    dats = dat_files(R)
    prog = rr.read_progress(R)
    done = prog.setdefault("files", {})
    bad = [f"{s}.dat is gone and was not reduced before" for s in stems
           if s not in dats and s not in done and not work_done(R, s, rec["files"][s])]
    bad += [f"{s}.dat changed since its conversion" for s in stems if s in dats and file_id(dats[s]) !=
            rec["files"][s]["dat"]]
    bad += [f"{s}.dat was not converted" for s in dats if s not in rec["files"]]
    if not keep_dat:
        bad += [f"{p} cannot be written by this account (its owner can allow it: chmod g+w)"
                for p in (R.run, R.dat, R.root) if not os.access(p, os.W_OK)]
    if not done and shutil.disk_usage(R.run).free < rr.FREE_MIN:   # (once .dat files are deleted: finish it)
        bad.append(f"less than {rr.FREE_MIN / 1e9:.0f} GB free on the run's disk")
    if bad:
        raise Stop("not reduced: " + "; ".join(bad))
    lyso_info = mc.read_info(R.lyso)
    boards = {mc.channel_board(int(c)) for c in (lyso_info.get("channels") or {}).values()}
    if len(boards) != 1:
        raise Stop(f"the LYSO corners of lyso_events.root are not on one board ({sorted(boards)})")
    lyso_board = boards.pop()
    if lyso_board != rec.get("lyso_board"):
        raise Stop(f"lyso_events.root's LYSO board {lyso_board} is not the one step 1 left out ({rec.get('lyso_board')})")
    l0key = file_id(os.path.join(R.l0, mc.WORK_DIR, mc.EVENTS_FILE))
    if done and prog.get("l0") not in (None, l0key):
        raise Stop("L0 was made again after the reduction started: the files reduced before used other events")
    prog["l0"] = l0key
    kept_tof, t_ev, l0info = rr.load_l0(R.run)
    print(f"{name}: L0 {l0info['events']:,} events, {l0info['events_kept']:,} with a two-end hit; "
          f"{l0info['tof_records_kept']:,} of {l0info['tof_pulses']:,} TOF records in them; LYSO board {lyso_board}",
          flush=True)
    os.makedirs(R.reduced, exist_ok=True)
    clean_parts(R.reduced)
    clean_parts(R.run)
    if not keep_dat:                  # left by a --keep-dat test: the swap would move them into root/
        for p in ("lyso_events.root", mc.REDUCTION_FILE, mc.REDUCTION_ENTRIES):
            if os.path.isfile(os.path.join(R.reduced, p)):
                os.remove(os.path.join(R.reduced, p))
    tev = np.ascontiguousarray(t_ev, dtype=np.int64)
    offset, kept_entries, checks = {}, {}, []
    for i, s in enumerate(stems):
        report("reduce", i, len(stems))
        ts = time.time()
        f = rec["files"][s]
        counts = {int(c): int(v[0]) for c, v in f["channels"].items()}
        dest = os.path.join(R.reduced, s + ".root")
        kept_path = os.path.join(R.reduced, f".{s}{KEPT_SUFFIX}")
        base = {c: offset.get(c, 0) for c in counts}
        if s in done and os.path.isfile(dest) and os.path.isfile(kept_path):
            with np.load(kept_path) as z:                 # reduced before this call
                local = {int(c): z[f"ch{int(c)}"] for c in z["channels"]}
            note = "reduced before"
            if s in dats and not keep_dat and rr.dat_old(dats[s]):     # (only a .dat older than 3 days)
                os.remove(dats[s])
                note += ", .dat deleted"
            checks.append({"file": s, "records": int(f["records"]), "kept": int(sum(len(v) for v in local.values())),
                           "ok": True, "problems": [], "dat_check": f"before ({done[s].get('checked', '?')})",
                           "dat_damaged": f.get("damaged", ""), "dat_id": f["dat"]})
        else:
            work = work_done(R, s, f)                    # 1.2.0: from step 1's files, else from the .dat
            if s not in dats and not work:
                raise Stop(f"{s}.dat is gone, but its reduced file is not complete")
            if not memory_ok(f"reducing {s}"):
                raise Stop("memory")
            rules = ROOT.direct_run.Rules()
            rules.fallback = 2
            rules.set_board(int(lyso_board), 3)
            rules.set_times(tev if len(tev) else np.zeros(1, np.int64), len(tev), int(rr.WINDOW_NS[0]),
                            int(rr.WINDOW_NS[1]))
            want = {}
            for c, (ent, ltt) in kept_tof.items():
                if mc.channel_board(c) == lyso_board or c not in counts:
                    continue
                sel = (ent >= base[c]) & (ent < base[c] + counts[c])
                loc = np.ascontiguousarray(ent[sel] - base[c], dtype=np.int64)
                want[c] = (loc, ltt[sel])
                rules.set_entries(int(c), loc if len(loc) else np.zeros(1, np.int64), len(loc))
            out = None
            if work:
                try:
                    out = reduce_from_work(R, s, f, dest, tev, want, lyso_board)
                except Missing as err:
                    if s not in dats:
                        raise Stop(f"{s}: {err}, and its .dat file is gone")
                    print(f"  {s}: {err}: reduced from its .dat file", flush=True)
                    work = False
            if out is None:
                out = run_convert(dats[s], dest, rules, raw_order=False)
            problems = []
            got = {int(c): int(n) for c, n in zip(out.chans, out.n)}
            if got != counts or out.damaged != f.get("damaged", ""):
                problems.append("the .dat file gives other records than at its conversion")
            local = {}
            for c in counts:
                m = out.k_chan == c
                local[c] = out.k_entry[m]
                if c in want and not (np.array_equal(out.k_entry[m], want[c][0])
                                      and np.array_equal(out.k_ttt[m], want[c][1])):
                    problems.append(f"ch{c}: L0's entries do not point at the same records")
                V = rr.read_tree(dest, c)             # the reduced file, read back
                if not (np.array_equal(V["ttt"], out.k_ttt[m]) and np.array_equal(V["tbusy"], out.k_tbusy[m])
                        and np.array_equal(V["nsamps"], out.k_ns[m]) and np.array_equal(V["h"], out.k_hash[m])):
                    problems.append(f"ch{c}: the reduced tree does not hold the kept records")
            fin = ROOT.TFile.Open(dest)
            trees = set(rr.trees_of(fin)[0])
            fin.Close()
            if trees != set(counts):
                problems.append(f"the reduced file's trees {sorted(trees ^ set(counts))} differ from the channels")
            sums = {int(c): [int(out.s_hash[j]), int(out.s_ttt[j]), int(out.s_tbusy[j])] for j, c in enumerate(out.chans)}
            if "sums" in f and sums != {int(c): v for c, v in f["sums"].items()}:
                problems.append("the samples, ttt or tbusy differ from the reading of step 1 (checksums per channel)")
            if out.damaged:
                problems.append(f"the .dat file is damaged ({out.damaged}): the records after the damage would be "
                                "lost; it is kept for you to decide")
            checks.append({"file": s, "records": int(out.records), "kept": int(out.kept), "ok": not problems,
                           "problems": problems, "dat_check": "direct (taken from the .dat file)",
                           "dat_damaged": out.damaged, "dat_id": f["dat"],
                           "from": "step 1's files (one reading)" if work else "the .dat file (second reading)"})
            if problems:
                os.remove(dest)
                rr.write_json(os.path.join(R.run, "reduction_failed.json"),
                              {"script": f"direct_run.py {VERSION}", "created": mc.now_text(), "check": checks,
                               "problems": [f"{s}: {p}" for p in problems]})
                raise Stop(f"{s}: " + "; ".join(problems[:3]) + " (reduction_failed.json; the .dat files stay)")
            tmp = os.path.join(R.reduced, f".{s}.{os.getpid()}.tmp.npz")
            np.savez(tmp, channels=np.array(sorted(local), np.int64), **{f"ch{c}": local[c] for c in local})
            os.replace(tmp, kept_path)
            note = f"{out.records:,} records, {out.kept:,} kept, OK"
            if not keep_dat:
                done[s] = {"checked": mc.now_text(), "dat_bytes": int(f["dat"][1]), "dat_id": f["dat"],
                           "records": int(out.records), "kept": int(out.kept)}
                rr.write_json(R.progress, prog)
                if s in dats and rr.dat_old(dats[s]):     # the user's rule: only a .dat older than 3 days
                    os.remove(dats[s])
                    note += ", .dat deleted"
                else:
                    note += f", .dat kept (< {rr.DAT_KEEP_DAYS} days old: purge_dat.py)"
        for c in counts:
            offset[c] = base[c] + counts[c]
            kept_entries.setdefault(c, []).append(local.get(c, np.zeros(0, np.int64)).astype(np.int64) + base[c])
        print(f"  [{i + 1}/{len(stems)}] {s}: {note}  ({time.time() - ts:.0f} s)", flush=True)
    stats = {}
    for s in stems:                                   # the full run's numbers, from the conversion's record
        for c, (n, tf, bf, tl, bl) in rec["files"][s]["channels"].items():
            st = stats.setdefault(int(c), {"records": 0, "kept": 0, "ttt_first": None})
            if n:
                st["records"] += int(n)
                if st["ttt_first"] is None:
                    st["ttt_first"], st["tbusy_first"] = int(tf), int(bf)
                st["ttt_last"], st["tbusy_last"] = int(tl), int(bl)
    for c, st in stats.items():
        st["kept"] = int(sum(len(e) for e in kept_entries.get(c, [])))
        span = (st["ttt_last"] - st["ttt_first"]) * rr.TICK_NS if st["ttt_first"] is not None else 0
        st["span_s"] = span / 1e9
        st["rate_hz"] = st["records"] / (span / 1e9) if span else None
        st["busy_share"] = (st["tbusy_last"] - st["tbusy_first"]) * rr.BUSY_NS / span if span else None
    w = rr.WINDOW_NS[1] - rr.WINDOW_NS[0]
    exposure_s = float((np.minimum(np.diff(t_ev), w).sum() + w) / 1e9) if len(t_ev) else 0.0
    chans = sorted(kept_entries)
    ent = [np.concatenate(kept_entries[c]) for c in chans]
    where = R.reduced if keep_dat else R.run
    tmp = os.path.join(where, f"{mc.REDUCTION_ENTRIES[:-4]}.{os.getpid()}.tmp.npz")
    np.savez_compressed(tmp, channels=np.array(chans, np.int64), full=np.array([offset[c] for c in chans], np.int64),
                        start=np.concatenate([[0], np.cumsum([len(e) for e in ent])]).astype(np.int64),
                        entries=np.concatenate(ent) if ent else np.zeros(0, np.int64))
    os.chmod(tmp, 0o664)
    lyso_dest = os.path.join(R.reduced, "lyso_events.root") if keep_dat else R.lyso_tmp
    n_lyso, n_lyso_kept = rr.shrink_lyso(R, t_ev, lyso_dest)
    if before_swap is not None:
        before_swap()
    size = lambda paths: int(sum(os.path.getsize(p) for p in paths if os.path.isfile(p)))     # noqa: E731
    record = {"script": f"direct_run.py {VERSION}", "created": mc.now_text(), "run": R.run, "state": "swapping",
              "rules": {"dat": "its reduced file read back and compared with the records taken from it (ttt, tbusy, "
                               "nsamps, sample checksum; two readings); deleted then only if older than "
                               f"{rr.DAT_KEEP_DAYS} days, else kept for purge_dat.py; no full ROOT file was made",
                        "tof": "records of the L0 events with at least one two-end hit (whole events)",
                        "lyso": f"board-{lyso_board} records within the window of a kept TOF event (its earliest "
                                "record)", "lyso_window_ns": list(rr.WINDOW_NS), "lu176_slice": "none",
                        "lyso_events": "LYSO/pqrs/lyso_events.root shrunk the same way; info 'reduction' keeps the "
                                       "full run's count"},
              "l0": l0info, "lyso_window_exposure_s": exposure_s,
              "lyso_events": {"events_full": n_lyso, "events_kept": n_lyso_kept},
              "entries_file": mc.REDUCTION_ENTRIES, "check": checks,
              "channels": {str(c): stats[c] for c in sorted(stats)},
              "sizes_bytes": {"dat": int(sum(f["dat"][1] for f in rec["files"].values())), "root_full": None,
                              "root_tof_only": int(sum(f["root"][1] for f in rec["files"].values())),
                              "root_reduced": size(glob.glob(os.path.join(R.reduced, "*.root"))) -
                              (size([lyso_dest]) if keep_dat else 0),
                              "lyso_events_full": os.path.getsize(R.lyso),
                              "lyso_events_reduced": os.path.getsize(lyso_dest)}}
    if keep_dat:
        os.replace(tmp, os.path.join(R.reduced, mc.REDUCTION_ENTRIES))
        record["state"] = "test (--keep-dat): nothing deleted, everything in root_reduced/"
        rr.write_json(os.path.join(R.reduced, mc.REDUCTION_FILE), record)
        drop_kept(R)
    else:
        os.replace(tmp, R.entries)
        rr.write_json(R.record, record)                  # from here on the run counts as reduced
        drop_kept(R)
        rr.finish(R, record)
        drop_work(R)
    sz = record["sizes_bytes"]
    print(f"{name}: .dat {sz['dat'] / 1e9:.2f} GB -> reduced .root {sz['root_reduced'] / 1e9:.3f} GB; "
          f"lyso_events.root {n_lyso:,} -> {n_lyso_kept:,} events; "
          f"{'nothing deleted (--keep-dat): ' + R.reduced if keep_dat else 'done'} in {time.time() - t0:.0f} s",
          flush=True)


# ---- one run ----

def state_lines(R, rec):
    """--check: what is done."""
    dats = dat_files(R)
    stems = list((rec or {}).get("files") or dats)
    conv = rec is not None and all(converted(R, rec["files"].get(s), d) for s, d in dats.items()) and \
        set(rec.get("files", {})) == set(dats)
    return [f"convert {'done' if conv else 'to do'} ({len(dats)} .dat file(s))",
            f"L0 {'done' if conv and l0_done(R, stems) else 'to do'}",
            f"LYSO {'done' if conv and lyso_done(R, rec, stems) else 'to do'}",
            f"Lu-176 histograms {'done' if hist_done(R) else 'to do'}",
            "reduce to do" + (f" ({len(rr.read_progress(R).get('files', {}))} file(s) reduced before)"
                              if os.path.isfile(R.progress) else "")]


def direct_one(run, args):
    R = rr.run_paths(run)
    lock = None if args.check else lock_run(R)     # first the lock, then the state (another pass may just finish)
    try:
        return direct_locked(run, R, args)
    finally:
        if lock:
            lock.close()


def direct_locked(run, R, args):
    name = os.path.basename(run)
    red = mc.reduction_of(run)
    rec = read_record(R)
    if red is not None:
        if red.get("state") == "swapping" and not args.check:
            print(f"{name}: reduced but stopped during the swap: finished now", flush=True)
            drop_kept(R)
            rr.finish(R, red)
        if rec is not None and rec.get("state") != "done" and not args.check:
            rec.update(state="done", finished=mc.now_text())
            write_record(R, rec)
        if not args.check:
            drop_work(R)
        print(f"{name}: reduced ({red.get('finished') or red.get('created', '?')}): nothing to do", flush=True)
        return True
    dats = dat_files(R)
    recent = [s for s, d in dats.items() if time.time() - os.path.getmtime(d) < RECENT_S]
    if args.full:
        if rec is not None:
            raise Stop(f"a direct pass has started ({mc.DIRECT_FILE}: root/ holds the TOF channels only): go on "
                       "with it (without --full)")
        if args.check:
            have = sum(os.path.isfile(os.path.join(R.root, s + ".root")) for s in dats)
            print(f"{name}: {have} of {len(dats)} .dat file(s) converted", flush=True)
            return True
        if recent or glob.glob(os.path.join(R.root, ".*.part")):
            raise Stop("still being recorded or converted by the DAQ")
        n = convert_full(R)
        print(f"{name}: {n} file(s) converted (every channel; the .dat files stay)", flush=True)
        return True
    if mc.run_number(run) in mc.keep_full_runs() and not args.check:
        raise Stop("a source or special run (setups/keep_full_runs.txt): it stays whole and is never reduced; "
                   "convert it with --full")
    if rec is None:
        if not dats:
            raise Stop("no .dat file")
        if root_files(R):
            raise Stop("it has ROOT files (converted by the DAQ): analyse it with the usual steps (single_run_"
                       "analysis.sh), then reduce it with reduce_run.py if wanted")
        if os.path.isfile(os.path.join(R.run, mc.FULL_ROOT_FILE)):
            raise Stop(f"its full ROOT files were deleted after a check ({mc.FULL_ROOT_FILE}): convert them again with "
                       f"--full, or delete {mc.FULL_ROOT_FILE} for the direct pass (it reduces the run)")
        if recent:
            raise Stop(f"still being recorded ({recent[-1]}.dat changed less than {RECENT_S} s ago)")
    if args.check:
        print(f"{name}: " + ("not started" if rec is None else f"{mc.DIRECT_FILE} state {rec.get('state')}") +
              "\n    " + "\n    ".join(state_lines(R, rec)), flush=True)
        return True
    if args.keep_dat and rec is not None and (rec.get("state") == "reducing" or rr.read_progress(R).get("files")):
        raise Stop("its real reduction has started (.dat files deleted): go on with it without --keep-dat")
    setup, lyso_board, lyso_chans = lyso_of(next(iter(dats.values()), None) or root_files(R)[0])
    if lyso_board is None:
        raise Stop(f"its setup {setup.name} has no LYSO with four corners on one board: the direct pass is for the "
                   "LYSO + TOF setup (convert it whole with --full)")
    t0 = time.time()
    if rec is None:
        rec = {"script": f"direct_run.py {VERSION}", "created": mc.now_text(), "run": run, "state": "starting",
               "setup": setup.name, "lyso_board": lyso_board, "lyso_channels": lyso_chans, "files": {}}
        write_record(R, rec)
        print(f"{name}: direct pass (setup {setup.name}, LYSO board {lyso_board}; {len(dats)} .dat file(s))",
              flush=True)
    print("\n---- 1 convert: the TOF channels of every .dat file into root/", flush=True)
    reducing = rec.get("state") == "reducing" and any(s not in dats for s in rec["files"])   # stopped in step 5
                                                 # after some .dat files were deleted: only step 5 goes on
    n = 0 if reducing else convert_tof(R, rec, setup, lyso_board)
    if not n:
        print("  done before", flush=True)
    stems = list(rec["files"])
    skipped = sorted({int(c) for f in rec["files"].values() for c in f["channels"]
                      if mc.channel_board(int(c)) == lyso_board and int(c) not in setup.channels})
    if not reducing and (rec.get("skipped_channels") != skipped or rec.get("state") == "converting"):
        rec.update(skipped_channels=skipped, state="converted")
        write_record(R, rec)
    if not any(f["converted"] for f in rec["files"].values()):
        raise Stop("no TOF channel in the .dat files (a LYSO-only run): nothing to reduce it by; "
                   "convert it whole with --full")
    if reducing and not (l0_done(R, stems) and lyso_done(R, rec, stems)):    # (the histograms: from the full
        raise Stop("the run's L0 or LYSO results changed while it was being reduced: they cannot be made "   # lyso_
                   "again from the .dat files already deleted")             # events.root, there until the swap)
    steps = []                                   # 1.5.0: L0 and LYSO at the same time (other files, other outputs)
    if not l0_done(R, stems):
        steps.append(("2 L0", [sys.executable, os.path.join(DAQ, "L0", "run_l0.py"), run, "--keep-work"]))
    else:
        print("\n---- 2 L0: done before", flush=True)
    lyso_todo = not lyso_done(R, rec, stems)
    if lyso_todo:
        steps.append(("3 LYSO", [sys.executable, os.path.join(DAQ, "scripts", "pqrs_area.py"), run]))
    else:
        print("\n---- 3 LYSO: done before", flush=True)
    if steps:
        report("+".join(label.split()[1] for label, _ in steps))      # L0, LYSO or L0+LYSO (the bars)
        run_together(steps)
        if lyso_todo and not lyso_done(R, rec, stems):
            raise Stop("pqrs_area.py did not make the LYSO results of these .dat files")
    hist = []                                    # 1.5.0: the histograms beside the reduction, done before the swap
    if not hist_done(R):
        if not memory_ok("4 Lu-176 histograms"):
            raise Stop("memory")
        print("\n---- 4 Lu-176 histograms: beside step 5 (they read lyso_events.root only); their messages follow "
              "when they end", flush=True)
        hist.append(Step("4 Lu-176 histograms", [sys.executable, os.path.join(DAQ, "L3", "lyso_energy",
                                                                              "lyso_energy.py"), run, "--partials-only"]))
    else:
        print("\n---- 4 Lu-176 histograms: done before", flush=True)

    def hist_end():                              # before the full lyso_events.root is replaced by the reduced one
        if hist:
            hist.pop().finish()
            if not hist_done(R):
                raise Stop("lyso_energy.py did not make the run's histograms of this lyso_events.root")
    try:
        rec["state"] = "reducing"
        write_record(R, rec)
        report("reduce", 0, len(stems))
        print("\n---- 5 reduce (the rules of reduce_run.py)", flush=True)
        reduce_direct(R, rec, args.keep_dat, before_swap=hist_end)
    finally:
        if hist:                                 # step 5 stopped: the histograms still end (they stay valid)
            try:
                hist_end()
            except Stop as err:
                print(f"  {err}", flush=True)
    if args.keep_dat:
        rec["state"] = "test (--keep-dat): reduced files in root_reduced/, nothing deleted"
    else:
        rec.update(state="done", finished=mc.now_text())
    write_record(R, rec)
    print(f"{name}: direct pass done in {mc.clock(time.time() - t0)}", flush=True)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", help="runs: numbers, ranges (208-210), comma lists or run folders")
    ap.add_argument("--check", action="store_true", help="only show what is done and what is not; write nothing")
    ap.add_argument("--full", action="store_true",
                    help="convert every channel of the .dat files without a ROOT file, as raw2root_new (the .dat files "
                         "stay; no analysis): for a run to keep whole")
    ap.add_argument("--keep-dat", action="store_true",
                    help="a test: every step, but the reduced files go to root_reduced/ (with the entry map, the "
                         "shrunk lyso_events.root and reduction.json) and nothing is deleted")
    args = ap.parse_args()
    if args.full and args.keep_dat:
        sys.exit("ERROR: --full keeps the .dat files anyway (and makes no reduced files)")
    try:
        runs = mc.parse_runs(args.runs)
    except ValueError as err:
        sys.exit(f"ERROR: {err}")

    def on_signal(signum, frame):              # a kill (combine_run_analysis.sh stopping) or a closed terminal: as an
        raise SystemExit(128 + signum)         # error, so the step scripts stop too (stop_steps); nohup's ignored stays
    for sig in (signal.SIGTERM, signal.SIGHUP):
        if signal.getsignal(sig) == signal.SIG_DFL:
            signal.signal(sig, on_signal)
    failed = []
    try:
        for run in runs:
            try:
                direct_one(run, args)
            except Stop as err:
                print(f"{os.path.basename(run)}: stopped: {err}", flush=True)
                failed.append(os.path.basename(run))
            except Exception as err:            # noqa: BLE001  (one run's failure never stops the others)
                traceback.print_exc()
                print(f"{os.path.basename(run)}: stopped: {err}", flush=True)
                failed.append(os.path.basename(run))
    finally:
        stop_steps()
    if len(runs) > 1:
        print(f"{len(runs) - len(failed)} of {len(runs)} run(s) done" + (f"; not: {', '.join(failed)}" if failed else ""))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
