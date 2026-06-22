#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1.h"
#include "TH2.h"
#include "TProfile.h"
#include "TString.h"
#include "TSystem.h"

// ---------------------------------------------------------------------------
// draw_pairs_by_angle.C
//
// Companion to draw_pairs_by_distance.C.  Instead of the straight-line
// (Euclidean) separation between two PMTs, the x-axis here is the ANGULAR
// separation between their pointing directions, measured from the DOM centre:
//
//     theta_AB = arccos( dhat_A . dhat_B )
//
// Because the 31 PMTs are mounted radially on the glass sphere, the angle
// between their direction unit vectors (dx,dy,dz from the DETX) is the angle
// they subtend at the centre of the module.  This is the natural variable for
// a timing/track analysis: the Delta-t between two PMTs is driven by how their
// look directions are oriented relative to the incoming light front, i.e. by
// the angle between them, not by the chord length across the sphere.
//
// Products (saved into out_dir):
//   1. dt_vs_angle_<module>.pdf   multi-page:
//        - 2D heat map : angular separation (deg) vs Delta-t (ns), z = counts
//          (the full per-pair Delta-t distributions stacked by angle)
//        - TProfile    : mean Delta-t vs angular separation (binned, w/ errors)
//        - TGraph      : per-pair mean Delta-t vs angular separation (scatter)
//        - TGraph      : per-pair coincidence counts vs angular separation
//   2. dt_vs_angle_<module>.root  the same objects, for further analysis
//
// Usage:
//   root -l -b -q 'draw_pairs_by_angle.C("test.root","detector.detx",810309703)'
// ---------------------------------------------------------------------------

namespace {

struct pmt_dir_t {
  double dx = 0.0, dy = 0.0, dz = 0.0;  // unit pointing direction
  bool valid = false;
};

// Read the 31 PMT direction vectors for one module out of a DETX file.
// DETX layout (handles 4- or 13-field module lines, 7- or 9-field PMT lines):
//   <module_id> ...                <- module header (matched on module_id)
//   <n_pmts>                        <- single integer
//   <id> <x> <y> <z> <dx> <dy> <dz> <t0> [<status>]   x n_pmts
// The PMT row order is the DAQ channel order, which is how the per-pair
// histograms (dt_<module>_<A>_<B>) are indexed.
std::vector<pmt_dir_t> read_pmt_directions(const char *detx_file, int module_id)
{
  std::vector<pmt_dir_t> dirs;

  std::ifstream in(detx_file);
  if (!in) {
    std::cerr << "Could not open DETX file " << detx_file << std::endl;
    return dirs;
  }

  std::string line;
  while (std::getline(in, line)) {
    // strip comments / blank lines
    if (line.empty() || line[0] == '#') continue;

    std::istringstream header(line);
    long long first = 0;
    if (!(header >> first)) continue;
    if (first != module_id) continue;

    // count the tokens on this candidate module line
    int n_tokens = 1;
    {
      std::string tok;
      while (header >> tok) ++n_tokens;
    }
    if (n_tokens != 4 && n_tokens != 13) continue;  // not a module header

    // next non-blank line is the PMT count
    int n_pmts = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream cnt(line);
      if (cnt >> n_pmts) break;
    }
    if (n_pmts <= 0) break;

    // read n_pmts PMT lines, keeping (dx,dy,dz)
    dirs.resize(n_pmts);
    int read = 0;
    while (read < n_pmts && std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream pmt(line);
      long long id;
      double x, y, z, dx, dy, dz;
      if (!(pmt >> id >> x >> y >> z >> dx >> dy >> dz)) continue;
      // normalise (the DETX vectors are already unit, but be safe)
      double n = std::sqrt(dx * dx + dy * dy + dz * dz);
      if (n > 0) { dx /= n; dy /= n; dz /= n; }
      dirs[read].dx = dx;
      dirs[read].dy = dy;
      dirs[read].dz = dz;
      dirs[read].valid = true;
      ++read;
    }
    break;  // done with the target module
  }

  return dirs;
}

// angle (degrees) between two unit direction vectors
double angle_deg(const pmt_dir_t &a, const pmt_dir_t &b)
{
  double dot = a.dx * b.dx + a.dy * b.dy + a.dz * b.dz;
  if (dot > 1.0) dot = 1.0;
  if (dot < -1.0) dot = -1.0;
  return std::acos(dot) * 180.0 / M_PI;
}

// Find a per-pair histogram by name, looking at the top level first and then
// inside a pairs_<module> subdirectory (mirrors draw_pairs.C).
TH1 *find_pair_hist(TFile *file, TDirectory *sub, const char *name)
{
  TH1 *h = dynamic_cast<TH1 *>(file->Get(name));
  if (h == nullptr && sub != nullptr) {
    h = dynamic_cast<TH1 *>(sub->Get(name));
  }
  return h;
}

}  // namespace

void draw_pairs_by_angle(const char *root_file,
                         const char *detx_file,
                         int module_id,
                         const char *out_dir = "pair_plots_angle",
                         bool skip_empty = true,
                         int rebin = 10)
{
  // ---- geometry -----------------------------------------------------------
  std::vector<pmt_dir_t> dirs = read_pmt_directions(detx_file, module_id);
  const int n_pmts = static_cast<int>(dirs.size());
  if (n_pmts == 0) {
    std::cerr << "No PMTs found for module " << module_id
              << " in " << detx_file << std::endl;
    return;
  }
  std::cout << "Loaded " << n_pmts << " PMT directions for module "
            << module_id << std::endl;

  // ---- input file ---------------------------------------------------------
  TFile *file = TFile::Open(root_file, "READ");
  if (file == nullptr || file->IsZombie()) {
    std::cerr << "Could not open " << root_file << std::endl;
    return;
  }
  TDirectory *sub =
      dynamic_cast<TDirectory *>(file->Get(Form("pairs_%d", module_id)));

  // ---- establish the Delta-t (y) axis from any one pair histogram ---------
  double y_min = -20.0, y_max = 20.0;
  int y_bins = 80;
  bool axis_set = false;
  for (int a = 0; a < n_pmts && !axis_set; ++a) {
    for (int b = a + 1; b < n_pmts && !axis_set; ++b) {
      TH1 *h = find_pair_hist(file, sub, Form("dt_%d_%d_%d", module_id, a, b));
      if (h == nullptr) continue;
      TH1 *clone = dynamic_cast<TH1 *>(h->Clone("axis_probe"));
      if (rebin > 1) clone->Rebin(rebin);
      y_bins = clone->GetNbinsX();
      y_min = clone->GetXaxis()->GetXmin();
      y_max = clone->GetXaxis()->GetXmax();
      axis_set = true;
      delete clone;
    }
  }

  // ---- output objects -----------------------------------------------------
  // x-axis: angular separation 0..180 deg, fine enough to show the discrete
  // geometric classes of a symmetric 6-ring DOM as vertical columns.
  const int ang_bins = 90;  // 2 deg / bin
  TH2D *h2 = new TH2D(Form("dt_vs_angle_%d", module_id),
                      Form("DOM %d;PMT angular separation [deg];#Deltat [ns];coincidences",
                           module_id),
                      ang_bins, 0.0, 180.0, y_bins, y_min, y_max);

  TProfile *prof = new TProfile(Form("mean_dt_vs_angle_%d", module_id),
                                Form("DOM %d;PMT angular separation [deg];mean #Deltat [ns]",
                                     module_id),
                                ang_bins, 0.0, 180.0);

  TGraph *g_mean = new TGraph();
  g_mean->SetName(Form("pair_mean_dt_vs_angle_%d", module_id));
  g_mean->SetTitle(Form("DOM %d;PMT angular separation [deg];per-pair mean #Deltat [ns]",
                        module_id));

  TGraph *g_counts = new TGraph();
  g_counts->SetName(Form("pair_counts_vs_angle_%d", module_id));
  g_counts->SetTitle(Form("DOM %d;PMT angular separation [deg];coincidences in pair",
                          module_id));

  // ---- loop over unique pairs --------------------------------------------
  int used = 0;
  for (int a = 0; a < n_pmts; ++a) {
    if (!dirs[a].valid) continue;
    for (int b = a + 1; b < n_pmts; ++b) {
      if (!dirs[b].valid) continue;

      TH1 *h = find_pair_hist(file, sub, Form("dt_%d_%d_%d", module_id, a, b));
      if (h == nullptr) continue;
      if (skip_empty && h->GetEntries() == 0) continue;

      const double theta = angle_deg(dirs[a], dirs[b]);
      const double mean = h->GetMean();
      const double entries = h->GetEntries();

      g_mean->SetPoint(g_mean->GetN(), theta, mean);
      g_counts->SetPoint(g_counts->GetN(), theta, entries);
      prof->Fill(theta, mean, entries);  // weight by statistics

      // stack the full Delta-t distribution into the 2D map
      TH1 *clone = dynamic_cast<TH1 *>(h->Clone("tmp_pair"));
      if (rebin > 1) clone->Rebin(rebin);
      for (int ib = 1; ib <= clone->GetNbinsX(); ++ib) {
        const double c = clone->GetBinContent(ib);
        if (c != 0.0) h2->Fill(theta, clone->GetBinCenter(ib), c);
      }
      delete clone;
      ++used;
    }
  }
  std::cout << "Used " << used << " PMT pairs." << std::endl;

  if (used == 0) {
    std::cerr << "No pair histograms found (check module id with _file0->ls())."
              << std::endl;
    file->Close();
    return;
  }

  // ---- draw / save --------------------------------------------------------
  gSystem->mkdir(out_dir, kTRUE);
  TString pdf = Form("%s/dt_vs_angle_%d.pdf", out_dir, module_id);

  TCanvas c("c_angle", "dt vs angle", 900, 700);
  c.Print(pdf + "[");

  h2->Draw("COLZ");
  c.Print(pdf);

  prof->SetMarkerStyle(20);
  prof->SetLineColor(kAzure + 1);
  prof->SetMarkerColor(kAzure + 1);
  prof->Draw("E1");
  c.Print(pdf);

  c.SetGrid();
  g_mean->SetMarkerStyle(20);
  g_mean->SetMarkerSize(0.7);
  g_mean->SetMarkerColor(kAzure + 1);
  g_mean->Draw("AP");
  c.Print(pdf);

  g_counts->SetMarkerStyle(20);
  g_counts->SetMarkerSize(0.7);
  g_counts->SetMarkerColor(kRed + 1);
  g_counts->Draw("AP");
  c.Print(pdf);

  c.Print(pdf + "]");
  std::cout << "Wrote " << pdf << std::endl;

  // also persist the objects
  TString out_root = Form("%s/dt_vs_angle_%d.root", out_dir, module_id);
  TFile fout(out_root, "RECREATE");
  h2->Write();
  prof->Write();
  g_mean->Write();
  g_counts->Write();
  fout.Close();
  std::cout << "Wrote " << out_root << std::endl;

  file->Close();
}
