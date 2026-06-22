#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1.h"
#include "TH2D.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"

namespace {

  struct pmt_pos_t { double x; double y; double z; };

  std::vector<std::string> split_fields(const std::string &line)
  {
    std::vector<std::string> fields;
    std::istringstream buffer(line);
    std::string field;
    while (buffer >> field) fields.push_back(field);
    return fields;
  }

  bool read_nonempty_data_line(std::istream &input, std::string &line)
  {
    while (std::getline(input, line)) {
      if (line.empty()) continue;
      if (line[0] == '#') continue;
      if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
      return true;
    }
    return false;
  }

  // Read the PMT (x, y, z) positions of one module from a DETX file.
  // PMT lines are in channel order: id x y z dx dy dz t0 status.
  bool load_pmt_positions(const char *detector_file,
                          const int wanted_module_id,
                          std::vector<pmt_pos_t> &positions)
  {
    positions.clear();
    std::ifstream input(detector_file);
    if (!input) return false;

    std::string line;
    if (!read_nonempty_data_line(input, line)) return false;  // det_id + version
    if (!read_nonempty_data_line(input, line)) return false;  // validity
    if (!read_nonempty_data_line(input, line)) return false;  // UTM grid
    if (!read_nonempty_data_line(input, line)) return false;  // number of modules

    while (read_nonempty_data_line(input, line)) {
      const std::vector<std::string> module_fields = split_fields(line);
      if (module_fields.empty()) continue;

      int module_id = 0;
      int number_of_pmts = 0;

      if (module_fields.size() == 4) {
        module_id = std::atoi(module_fields[0].c_str());
        number_of_pmts = std::atoi(module_fields[3].c_str());
      } else if (module_fields.size() == 13) {
        module_id = std::atoi(module_fields[0].c_str());
        number_of_pmts = std::atoi(module_fields[12].c_str());
      } else {
        continue;
      }

      for (int pmt = 0; pmt != number_of_pmts; ++pmt) {
        if (!read_nonempty_data_line(input, line)) return false;
        const std::vector<std::string> pmt_fields = split_fields(line);
        if (pmt_fields.size() != 9) return false;

        if (module_id == wanted_module_id) {
          pmt_pos_t pos;
          pos.x = std::atof(pmt_fields[1].c_str());
          pos.y = std::atof(pmt_fields[2].c_str());
          pos.z = std::atof(pmt_fields[3].c_str());
          positions.push_back(pos);
        }
      }

      if (module_id == wanted_module_id) return !positions.empty();
    }

    return false;
  }

  // Pair histograms may sit at the top level or inside pairs_<module>.
  TH1 *get_pair_histogram(TFile *file, const int module_id, const int pmt_a, const int pmt_b)
  {
    TH1 *h = dynamic_cast<TH1 *>(file->Get(Form("dt_%d_%d_%d", module_id, pmt_a, pmt_b)));
    if (h == nullptr) {
      h = dynamic_cast<TH1 *>(file->Get(Form("pairs_%d/dt_%d_%d_%d", module_id, module_id, pmt_a, pmt_b)));
    }
    return h;
  }

  struct pair_info_t {
    int pmt_a;
    int pmt_b;
    double distance_m;
    TH1 *histogram;
  };

  bool closer_pair(const pair_info_t &lhs, const pair_info_t &rhs)
  {
    return lhs.distance_m < rhs.distance_m;
  }
}

// Sort PMT pairs by their physical separation, then:
//   1. multi-page PDF of all pair Delta-t plots, closest pairs first,
//      with the separation shown in each title
//   2. PMT-vs-PMT matrix color-graded by the mean Delta-t of each pair
//   3. summary graphs: coincidences vs distance, mean Delta-t vs distance
//
// Example:
//   root -l -b -q 'draw_pairs_by_distance.C("test.root","DOM_2282.detx",810309703)'
void draw_pairs_by_distance(const char *root_file,
                            const char *detx_file,
                            int module_id,
                            const char *out_dir = "pair_plots_sorted",
                            bool skip_empty = true)
{
  std::vector<pmt_pos_t> positions;

  if (!load_pmt_positions(detx_file, module_id, positions)) {
    std::cerr << "Could not read PMT positions for module " << module_id
              << " from " << detx_file << std::endl;
    return;
  }

  TFile *file = TFile::Open(root_file, "READ");
  if (file == nullptr || file->IsZombie()) {
    std::cerr << "Could not open " << root_file << std::endl;
    return;
  }

  const int n_pmts = static_cast<int>(positions.size());
  std::cout << "Module " << module_id << ": " << n_pmts << " PMT positions loaded." << std::endl;

  std::vector<pair_info_t> pairs;

  for (int a = 0; a != n_pmts; ++a) {
    for (int b = a + 1; b != n_pmts; ++b) {
      TH1 *h = get_pair_histogram(file, module_id, a, b);
      if (h == nullptr) continue;

      const double dx = positions[a].x - positions[b].x;
      const double dy = positions[a].y - positions[b].y;
      const double dz = positions[a].z - positions[b].z;

      pair_info_t info;
      info.pmt_a = a;
      info.pmt_b = b;
      info.distance_m = std::sqrt(dx * dx + dy * dy + dz * dz);
      info.histogram = h;
      pairs.push_back(info);
    }
  }

  if (pairs.empty()) {
    std::cerr << "No pair histograms found for module " << module_id << std::endl;
    file->Close();
    return;
  }

  std::sort(pairs.begin(), pairs.end(), closer_pair);
  gSystem->mkdir(out_dir, kTRUE);

  // --- 1. multi-page PDF, closest pairs first -------------------------------
  TCanvas canvas("c_sorted", "pairs by distance", 800, 600);
  canvas.SetGrid();

  const TString pdf = Form("%s/pairs_%d_by_distance.pdf", out_dir, module_id);
  canvas.Print(pdf + "[");
  int pages = 0;

  for (std::size_t i = 0; i != pairs.size(); ++i) {
    TH1 *h = pairs[i].histogram;
    if (skip_empty && h->GetEntries() == 0) continue;

    h->SetTitle(Form("DOM %d PMT %d-%d #Deltat, separation %.0f mm;#Deltat [ns];pairs",
                     module_id, pairs[i].pmt_a, pairs[i].pmt_b, pairs[i].distance_m * 1000.0));
    h->Draw("HIST");
    canvas.Print(pdf);
    ++pages;
  }

  canvas.Print(pdf + "]");
  std::cout << "Wrote " << pages << " pages to " << pdf << std::endl;

  // --- 2. PMT-vs-PMT matrix colored by mean Delta-t -------------------------
  TH2D matrix(Form("dt_mean_matrix_%d", module_id),
              Form("DOM %d mean #Deltat per PMT pair;PMT A;PMT B;mean #Deltat(B#minusA) [ns]", module_id),
              n_pmts, -0.5, n_pmts - 0.5,
              n_pmts, -0.5, n_pmts - 0.5);

  double max_abs = 0.0;

  for (std::size_t i = 0; i != pairs.size(); ++i) {
    TH1 *h = pairs[i].histogram;
    if (h->GetEntries() == 0) continue;

    const double mean = h->GetMean();
    matrix.SetBinContent(pairs[i].pmt_a + 1, pairs[i].pmt_b + 1, mean);
    matrix.SetBinContent(pairs[i].pmt_b + 1, pairs[i].pmt_a + 1, -mean);
    if (std::fabs(mean) > max_abs) max_abs = std::fabs(mean);
  }

  matrix.SetMinimum(-max_abs);   // symmetric color scale centered on 0
  matrix.SetMaximum(max_abs);
  matrix.SetStats(false);

  TCanvas matrix_canvas("c_matrix", "mean dt matrix", 900, 800);
  matrix_canvas.SetRightMargin(0.16);
  matrix.Draw("COLZ");
  matrix_canvas.SaveAs(Form("%s/dt_mean_matrix_%d.pdf", out_dir, module_id));

  // --- 3. summary graphs vs distance ----------------------------------------
  TGraph counts_graph;
  TGraph mean_graph;
  int point = 0;

  for (std::size_t i = 0; i != pairs.size(); ++i) {
    TH1 *h = pairs[i].histogram;
    if (h->GetEntries() == 0) continue;
    counts_graph.SetPoint(point, pairs[i].distance_m * 1000.0, h->GetEntries());
    mean_graph.SetPoint(point, pairs[i].distance_m * 1000.0, h->GetMean());
    ++point;
  }

  TCanvas graph_canvas("c_graphs", "vs distance", 800, 600);
  graph_canvas.SetGrid();

  counts_graph.SetTitle(Form("DOM %d coincidences vs PMT separation;separation [mm];coincidence pairs", module_id));
  counts_graph.SetMarkerStyle(20);
  counts_graph.Draw("AP");
  graph_canvas.SaveAs(Form("%s/coincidences_vs_distance_%d.pdf", out_dir, module_id));

  mean_graph.SetTitle(Form("DOM %d mean #Deltat vs PMT separation;separation [mm];mean #Deltat [ns]", module_id));
  mean_graph.SetMarkerStyle(20);
  mean_graph.Draw("AP");
  graph_canvas.SaveAs(Form("%s/mean_dt_vs_distance_%d.pdf", out_dir, module_id));

  std::cout << "Wrote matrix and distance graphs into " << out_dir << "/" << std::endl;

  file->Close();
}
