// muon_tag.C
// Tag cosmic muons crossing the DOM and estimate each one's up/down direction.
//
// Logic:
//   * read L0 timeslice hits (same as the coincidence counter), calibrate times
//   * within each frame, cluster hits in a short time window
//   * a cluster with >= muon_multiplicity distinct PMTs = a muon candidate
//   * for each candidate compute  dt = <t>_up-facing PMTs - <t>_down-facing PMTs
//        dt < 0  -> top fired first -> DOWNWARD muon (expected for cosmics)
//        dt > 0  -> UPWARD-going
//   * also fill a clean 1-D "fraction of fired PMTs facing up" (replaces the busy 2-D plot)
//
// Outputs: muon_tag.root  +  muon_direction.pdf  +  up_fraction_clean.pdf, and a printed rate.
//
//   root -l -b -q 'muon_tag.C("DOM_2282_2026-05-20_19.46.root","DOM_2282.detx")'
#include <algorithm>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>

#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TTree.h"
#include "TError.h"

#include "km3net-dataformat/online/JDAQ.hh"
#include "km3net-dataformat/online/JDAQClock.hh"
#include "km3net-dataformat/online/JDAQSuperFrame.hh"
#if defined(__CLING__)
R__LOAD_LIBRARY(libRIO.so)
R__LOAD_LIBRARY(libHist.so)
R__LOAD_LIBRARY(libTree.so)
R__LOAD_LIBRARY(/localdata/Jpp-end_env/install/lib64/libKM3NeTROOT.so)
R__LOAD_LIBRARY(/localdata/Jpp-end_env/install/lib64/libtriggerROOT.so)
#endif

namespace {
  struct detx_module_t {
    double module_t0_ns;
    std::vector<double> pmt_t0_ns;
    std::vector<double> pmt_dz;            // >0 up-facing, <0 down-facing
  };
  std::vector<std::string> split_fields(const std::string &line) {
    std::vector<std::string> f; std::istringstream b(line); std::string s;
    while (b >> s) f.push_back(s); return f;
  }
  bool read_line(std::istream &in, std::string &line) {
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
      return true;
    }
    return false;
  }
  bool load_detx(const char *file, std::map<int, detx_module_t> &mods) {
    std::ifstream in(file); if (!in) return false;
    std::string line;
    for (int k = 0; k < 4; ++k) if (!read_line(in, line)) return false;   // header + 3 lines
    while (read_line(in, line)) {
      std::vector<std::string> mf = split_fields(line);
      int id = 0, n = 0; double t0 = 0.0;
      if (mf.size() == 4)       { id = atoi(mf[0].c_str()); n = atoi(mf[3].c_str()); }
      else if (mf.size() == 13) { id = atoi(mf[0].c_str()); t0 = atof(mf[10].c_str()); n = atoi(mf[12].c_str()); }
      else continue;
      detx_module_t m; m.module_t0_ns = t0;
      for (int p = 0; p < n; ++p) {
        if (!read_line(in, line)) return false;
        std::vector<std::string> pf = split_fields(line);
        if (pf.size() != 9) return false;
        m.pmt_t0_ns.push_back(atof(pf[7].c_str()));
        m.pmt_dz.push_back(atof(pf[6].c_str()));
      }
      mods[id] = m;
    }
    return !mods.empty();
  }
}

void muon_tag(const char *input_file,
              const char *detx_file,
              const char *output_file = "muon_tag.root",
              int module_id = 810309703,
              double cluster_window_ns = 20.0,
              int muon_multiplicity = 10,
              double tot_min_ns = 0.0,
              Long64_t max_slices = -1)
{
  using namespace KM3NETDAQ;
  gStyle->SetOptStat(0);
  gStyle->SetLabelSize(0.045, "XYZ");
  gStyle->SetTitleSize(0.05, "XYZ");

  std::map<int, detx_module_t> mods;
  if (!load_detx(detx_file, mods)) { ::Error("muon_tag", "bad DETX <%s>", detx_file); return; }
  std::map<int, detx_module_t>::const_iterator mit = mods.find(module_id);
  if (mit == mods.end()) { ::Error("muon_tag", "module %d not in DETX", module_id); return; }
  const detx_module_t &geo = mit->second;

  TFile *fin = TFile::Open(input_file, "READ");
  if (!fin || fin->IsZombie()) { ::Error("muon_tag", "cannot open <%s>", input_file); return; }
  TTree *tree = (TTree*)fin->Get("KM3NET_TIMESLICE_L0");
  if (!tree) { ::Error("muon_tag", "tree not found"); return; }
  tree->SetMakeClass(1);
  TH1::AddDirectory(kFALSE);

  Int_t frame_index = 0;
  std::vector<JDAQSuperFrame> frames;
  TBranch *bi = tree->GetBranch("frame_index");
  TBranch *bf = tree->GetBranch("vector<KM3NETDAQ::JDAQSuperFrame>");
  if (!bi || !bf) { ::Error("muon_tag", "branches missing"); return; }
  bi->SetAddress(&frame_index);
  bf->SetAddress(&frames);

  const double frame_time_ns = getFrameTime();

  TH1D *h_mult = new TH1D("muon_mult",
        "cluster multiplicity;distinct PMTs in cluster;clusters",
        NUMBER_OF_PMTS + 1, -0.5, NUMBER_OF_PMTS + 0.5);
  TH1D *h_upfrac = new TH1D("muon_upfraction",
        Form("Up-facing fraction for muon-like events (#geq %d PMTs);fraction of fired PMTs facing up;muon events", muon_multiplicity),
        25, 0.0, 1.0);
  TH1D *h_dt = new TH1D("muon_updown_dt",
        Form("Muon direction: up-PMT minus down-PMT mean time (#geq %d PMTs);#LTt#GT_{up} - #LTt#GT_{down} [ns];muon events", muon_multiplicity),
        61, -15.25, 15.25);
  h_mult->SetDirectory(0); h_upfrac->SetDirectory(0); h_dt->SetDirectory(0);

  const Long64_t entries = tree->GetEntries();
  const Long64_t limit = (max_slices < 0 ? entries : std::min(entries, max_slices));
  double livetime_ns = 0.0;
  long n_muons = 0, n_down = 0, n_up = 0;

  for (Long64_t e = 0; e < limit; ++e) {
    bi->GetEntry(e); bf->GetEntry(e);
    livetime_ns += frame_time_ns;
    for (std::vector<JDAQSuperFrame>::const_iterator fr = frames.begin(); fr != frames.end(); ++fr) {
      if (fr->getModuleID() != module_id) continue;

      std::vector<std::pair<double,int> > hits;          // (time, channel)
      for (JDAQSuperFrame::const_iterator h = fr->begin(); h != fr->end(); ++h) {
        int ch = (int)h->getPMT();
        if (ch < 0 || ch >= NUMBER_OF_PMTS) continue;
        if (ch >= (int)geo.pmt_t0_ns.size()) continue;
        if ((double)h->getToT() < tot_min_ns) continue;
        double t = (double)h->getT() + geo.module_t0_ns + geo.pmt_t0_ns[ch];
        hits.push_back(std::make_pair(t, ch));
      }
      if (hits.empty()) continue;
      std::sort(hits.begin(), hits.end());

      size_t i = 0;
      while (i < hits.size()) {
        double start = hits[i].first;
        size_t j = i;
        while (j < hits.size() && hits[j].first - start <= cluster_window_ns) ++j;

        std::vector<bool> seen(NUMBER_OF_PMTS, false), seen_up(NUMBER_OF_PMTS, false);
        int ndist = 0, ndist_up = 0, n_up_h = 0, n_dn_h = 0;
        double sum_up = 0.0, sum_dn = 0.0;
        for (size_t k = i; k < j; ++k) {
          int ch = hits[k].second; double t = hits[k].first;
          if (!seen[ch]) { seen[ch] = true; ++ndist; }
          if (geo.pmt_dz[ch] > 0) { sum_up += t; ++n_up_h; if (!seen_up[ch]) { seen_up[ch] = true; ++ndist_up; } }
          else                    { sum_dn += t; ++n_dn_h; }
        }
        h_mult->Fill(ndist);
        if (ndist >= muon_multiplicity) {
          ++n_muons;
          h_upfrac->Fill((double)ndist_up / (double)ndist);
          if (n_up_h > 0 && n_dn_h > 0) {
            double dt = sum_up / n_up_h - sum_dn / n_dn_h;
            h_dt->Fill(dt);
            if (dt < 0) ++n_down; else ++n_up;
          }
        }
        i = j;
      }
    }
  }
  fin->Close();

  double T = livetime_ns * 1.0e-9;
  printf("------------------------------------------------------------\n");
  printf("livetime               = %.1f s\n", T);
  printf("muon-like events       = %ld   (>= %d PMTs)\n", n_muons, muon_multiplicity);
  printf("muon-like rate         = %.2f Hz   (cosmic expectation ~15 Hz)\n", T > 0 ? n_muons / T : 0.0);
  printf("with up+down hits      = %ld\n", n_down + n_up);
  printf("  downward (dt<0)      = %ld\n", n_down);
  printf("  upward   (dt>0)      = %ld\n", n_up);
  printf("mean up-down dt        = %.3f ns   (negative = mostly downward muons)\n", h_dt->GetMean());
  printf("------------------------------------------------------------\n");

  TFile out(output_file, "recreate");
  h_mult->Write(); h_upfrac->Write(); h_dt->Write();
  out.Close();

  TCanvas c("c","c",900,650);
  h_dt->SetLineColor(kBlue+1); h_dt->SetLineWidth(2); h_dt->SetMinimum(0);
  h_dt->Draw("HIST"); c.Print("muon_direction.pdf");
  h_upfrac->SetLineColor(kAzure+2); h_upfrac->SetLineWidth(2);
  h_upfrac->SetFillColorAlpha(kAzure+1, 0.35); h_upfrac->SetMinimum(0);
  h_upfrac->Draw("HIST"); c.Print("up_fraction_clean.pdf");
  printf("wrote %s, muon_direction.pdf, up_fraction_clean.pdf\n", output_file);
}
