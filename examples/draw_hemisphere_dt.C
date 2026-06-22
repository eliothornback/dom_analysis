#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TDirectory.h"

namespace {
  bool read_dz(const char *detx, std::vector<double> &dz) {
    std::ifstream in(detx); if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream ss(line); std::vector<std::string> t; std::string s;
      while (ss >> s) t.push_back(s);
      if (t.size() != 9) continue;
      dz.push_back(std::stod(t[6]));
    }
    return dz.size() >= 2;
  }
  void stats(TH1D *h, double win, double &mw, double &sw) {
    h->GetXaxis()->SetRangeUser(-win, win);
    mw = h->GetMean(); sw = h->GetStdDev();
    h->GetXaxis()->UnZoom();
  }
}

void draw_hemisphere_dt(const char *root_file,
                        const char *detx_file,
                        int module_id = 810309703,
                        const char *out_pdf = "hemisphere_dt.pdf",
                        double stat_window_ns = 6.0)
{
  gStyle->SetOptStat(0);   // two overlaid histograms -> use a legend instead of two boxes

  std::vector<double> dz;
  if (!read_dz(detx_file, dz)) { printf("bad DETX %s\n", detx_file); return; }
  int npmt = (int)dz.size();

  TFile *f = TFile::Open(root_file, "READ");
  if (!f || f->IsZombie()) { printf("cannot open %s\n", root_file); return; }
  TDirectory *pdir = (TDirectory*)f->Get(Form("pairs_%d", module_id));
  if (!pdir) { printf("no pairs_%d directory in %s\n", module_id, root_file); return; }

  TH1D *same = 0, *cross = 0;
  for (int a = 0; a < npmt; ++a)
    for (int b = a + 1; b < npmt; ++b) {
      TH1D *h = (TH1D*)pdir->Get(Form("dt_%d_%d_%d", module_id, a, b));
      if (!h) continue;
      if (!same) {
        same  = (TH1D*)h->Clone("dt_same");  same->Reset();  same->SetDirectory(0);
        cross = (TH1D*)h->Clone("dt_cross"); cross->Reset(); cross->SetDirectory(0);
      }
      bool same_hemi = (dz[a] > 0) == (dz[b] > 0);
      if (same_hemi) same->Add(h); else cross->Add(h);
    }
  if (!same) { printf("no per-pair histograms found\n"); return; }

  double smw,ssw, cmw,csw;
  stats(same,  stat_window_ns, smw,ssw);
  stats(cross, stat_window_ns, cmw,csw);
  printf("same-hemisphere : |dt|<%.0f mean=%.3f std=%.3f\n", stat_window_ns, smw, ssw);
  printf("opp-hemisphere  : |dt|<%.0f mean=%.3f std=%.3f\n", stat_window_ns, cmw, csw);

  same->SetLineColor(kBlue); same->SetLineWidth(1);
  cross->SetLineColor(kRed);  cross->SetLineWidth(1);
  same->SetTitle(Form("DOM %d coincidence #Deltat by hemisphere;#Deltat [ns];pairs", module_id));
  double ymax = std::max(same->GetMaximum(), cross->GetMaximum());
  same->SetMinimum(0); same->SetMaximum(1.15*ymax);

  TCanvas c("c","c",900,650); c.SetGrid();
  same->Draw("HIST"); cross->Draw("HIST SAME");

  TLegend leg(0.13,0.76,0.62,0.88);
  leg.SetBorderSize(0); leg.SetFillStyle(0);
  leg.AddEntry(same,  Form("same hemisphere   (|#Deltat|<%.0f: mean %.2f, std %.2f)", stat_window_ns, smw, ssw), "l");
  leg.AddEntry(cross, Form("opposite hemisphere   (|#Deltat|<%.0f: mean %.2f, std %.2f)", stat_window_ns, cmw, csw), "l");
  leg.Draw();

  c.Print(out_pdf);
  printf("wrote %s\n", out_pdf);
}
