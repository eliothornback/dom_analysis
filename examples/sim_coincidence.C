#include <map>
#include <vector>
#include <cmath>
#include <iterator>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"

void sim_coincidence(const char *fname,
                     const char *tag = "sim",
                     double window_ns = 20.0)
{
  TFile *f = TFile::Open(fname);
  if (!f || f->IsZombie()) { printf("cannot open %s\n", fname); return; }

  // --- geometry from meta tree (one entry) ---
  TTree *meta = (TTree*)f->Get("meta");
  std::vector<double> *px=nullptr,*py=nullptr,*pz=nullptr;
  meta->SetBranchAddress("pmtX",&px);
  meta->SetBranchAddress("pmtY",&py);
  meta->SetBranchAddress("pmtZ",&pz);
  meta->GetEntry(0);
  int NP = (int)px->size();
  printf("PMTs: %d\n", NP);

  // --- hits from output tree (one entry per muon) ---
  TTree *out = (TTree*)f->Get("output");
  std::vector<int>    *hid=nullptr;
  std::vector<double> *ht =nullptr;
  out->SetBranchAddress("hitPMTID",  &hid);
  out->SetBranchAddress("hitPMTTime",&ht);

  TH1D *dt  = new TH1D("dt",  Form("%s coincidence #Deltat;#Deltat [ns];pairs", tag),
                       40, -window_ns, window_ns);
  TH2D *mat = new TH2D("mat", Form("%s coincidence count;PMT A;PMT B", tag),
                       NP,-0.5,NP-0.5, NP,-0.5,NP-0.5);

  Long64_t n = out->GetEntries();
  long npairs = 0;
  for (Long64_t i=0;i<n;i++){
    out->GetEntry(i);
    if (hid->size()<2) continue;
    // earliest hit time per PMT in this event
    std::map<int,double> best;
    for (size_t k=0;k<hid->size();k++){
      int id=hid->at(k); double t=ht->at(k);
      auto it=best.find(id);
      if (it==best.end() || t<it->second) best[id]=t;
    }
    if (best.size()<2) continue;
    // all distinct-PMT pairs within the window
    for (auto a=best.begin(); a!=best.end(); ++a)
      for (auto b=std::next(a); b!=best.end(); ++b){
        double d = b->second - a->second;
        if (std::fabs(d) <= window_ns){
          dt->Fill(d);
          mat->Fill(a->first, b->first);
          mat->Fill(b->first, a->first);
          ++npairs;
        }
      }
  }
  printf("coincidence pairs: %ld\n", npairs);

  // Delta-t plot (keep the default stats box, like your reference)
  gStyle->SetOptStat(1);
  TCanvas c("c","c",900,650); c.SetGrid();
  dt->SetLineColor(kBlue); dt->SetLineWidth(1);
  dt->Draw("HIST");
  c.Print(Form("%s_dt.pdf", tag));

  // count matrix (no stats box, like the boss wanted)
  gStyle->SetOptStat(0);
  TCanvas c2("c2","c2",760,640); c2.SetRightMargin(0.15);
  mat->Draw("COLZ");
  c2.Print(Form("%s_matrix.pdf", tag));

  printf("wrote %s_dt.pdf and %s_matrix.pdf\n", tag, tag);
}
