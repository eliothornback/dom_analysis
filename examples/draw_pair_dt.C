#include <array>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPaveText.h"
#include "TDirectory.h"

namespace {
  bool read_positions(const char *detx, std::vector<std::array<double,3> > &pos) {
    std::ifstream in(detx); if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream ss(line); std::vector<std::string> t; std::string s;
      while (ss >> s) t.push_back(s);
      if (t.size() != 9) continue;
      std::array<double,3> p = {{ std::stod(t[1]), std::stod(t[2]), std::stod(t[3]) }};
      pos.push_back(p);
    }
    return pos.size() >= 2;
  }
}

void draw_pair_dt(const char *root_file,
                  int module_id,
                  int pmt_a,
                  int pmt_b,
                  const char *detx_file = "",
                  const char *out_pdf  = "",
                  double stat_window_ns = 6.0)
{
  TFile *f = TFile::Open(root_file, "READ");
  if (!f || f->IsZombie()) { printf("cannot open %s\n", root_file); return; }

  TH1D *src = 0;
  TDirectory *d = (TDirectory*)f->Get(Form("pairs_%d", module_id));
  if (d) src = (TH1D*)d->Get(Form("dt_%d_%d_%d", module_id, pmt_a, pmt_b));
  if (!src) src = (TH1D*)f->Get(Form("dt_%d_%d_%d", module_id, pmt_a, pmt_b));
  if (!src) { printf("pair histogram dt_%d_%d_%d not found\n", module_id, pmt_a, pmt_b); return; }

  TH1D *h = (TH1D*)src->Clone("pair_clean"); h->SetDirectory(0);

  // truncated mean/std over |dt| < window (does not change the drawn histogram)
  h->GetXaxis()->SetRangeUser(-stat_window_ns, stat_window_ns);
  double mean_w = h->GetMean(), std_w = h->GetStdDev();
  h->GetXaxis()->UnZoom();

  TString sep = "";
  if (detx_file && detx_file[0]) {
    std::vector<std::array<double,3> > pos;
    if (read_positions(detx_file, pos) &&
        pmt_a < (int)pos.size() && pmt_b < (int)pos.size()) {
      double dx = pos[pmt_a][0]-pos[pmt_b][0];
      double dy = pos[pmt_a][1]-pos[pmt_b][1];
      double dz = pos[pmt_a][2]-pos[pmt_b][2];
      sep = Form(", separation %.0f mm", 1000.0*std::sqrt(dx*dx+dy*dy+dz*dz));
    }
  }

  h->SetTitle(Form("DOM %d PMT %d-%d  #Deltat%s;#Deltat [ns];pairs",
                   module_id, pmt_a, pmt_b, sep.Data()));
  h->SetLineColor(kBlue); h->SetLineWidth(1);

  TCanvas c("c","c",900,650); c.SetGrid();
  h->Draw("HIST");

  TPaveText *pt = new TPaveText(0.61,0.62,0.90,0.74,"NDC");
  pt->SetFillColor(0); pt->SetBorderSize(1); pt->SetTextAlign(12); pt->SetTextSize(0.028);
  pt->AddText(Form("|#Deltat| < %.0f ns:", stat_window_ns));
  pt->AddText(Form("Mean       %.3f", mean_w));
  pt->AddText(Form("Std Dev   %.3f", std_w));
  pt->Draw();

  TString outp = (out_pdf && out_pdf[0]) ? out_pdf
                                         : Form("pair_dt_%d_%d_%d.pdf", module_id, pmt_a, pmt_b);
  c.Print(outp);
  printf("|dt|<%.0f: mean=%.3f std=%.3f\n", stat_window_ns, mean_w, std_w);
  printf("wrote %s\n", outp.Data());
}
