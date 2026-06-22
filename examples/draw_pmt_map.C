#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "TCanvas.h"
#include "TEllipse.h"
#include "TLatex.h"
#include "TMarker.h"
#include "TString.h"
#include "TSystem.h"

namespace {

  struct pmt_info_t {
    int pmt_id;
    double x, y, z;
    double dx, dy, dz;
  };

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

  bool load_module_pmts(const char *detector_file,
                        const int wanted_module_id,
                        std::vector<pmt_info_t> &pmts)
  {
    pmts.clear();
    std::ifstream input(detector_file);
    if (!input) return false;

    std::string line;
    for (int i = 0; i != 4; ++i) {            // header: id+version, validity, UTM, n_modules
      if (!read_nonempty_data_line(input, line)) return false;
    }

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
        const std::vector<std::string> f = split_fields(line);
        if (f.size() != 9) return false;

        if (module_id == wanted_module_id) {
          pmt_info_t info;
          info.pmt_id = std::atoi(f[0].c_str());
          info.x  = std::atof(f[1].c_str());
          info.y  = std::atof(f[2].c_str());
          info.z  = std::atof(f[3].c_str());
          info.dx = std::atof(f[4].c_str());
          info.dy = std::atof(f[5].c_str());
          info.dz = std::atof(f[6].c_str());
          pmts.push_back(info);
        }
      }

      if (module_id == wanted_module_id) return !pmts.empty();
    }

    return false;
  }
}

// Map the PMT layout of one DOM:
//   1. pmt_map_<module>.pdf        flattened sphere: azimuth phi vs dz, labeled by channel
//   2. pmt_map_views_<module>.pdf  upper / lower hemisphere face-on views
//   3. pmt_positions_<module>.txt  table: channel, pmt_id, position, direction, ring
//
// Example:  root -l -b -q 'draw_pmt_map.C("DOM_2282.detx", 810309703)'
void draw_pmt_map(const char *detx_file,
                  int module_id,
                  const char *out_dir = "pmt_map")
{
  std::vector<pmt_info_t> pmts;

  if (!load_module_pmts(detx_file, module_id, pmts)) {
    std::cerr << "Could not read module " << module_id << " from " << detx_file << std::endl;
    return;
  }

  const int n = static_cast<int>(pmts.size());

  // Fit DOM center and radius from position = center + R * direction
  // (linear regression of positions against directions).
  double mpx = 0, mpy = 0, mpz = 0, mdx = 0, mdy = 0, mdz = 0;
  for (int i = 0; i != n; ++i) {
    mpx += pmts[i].x;  mpy += pmts[i].y;  mpz += pmts[i].z;
    mdx += pmts[i].dx; mdy += pmts[i].dy; mdz += pmts[i].dz;
  }
  mpx /= n; mpy /= n; mpz /= n; mdx /= n; mdy /= n; mdz /= n;

  double num = 0, den = 0;
  for (int i = 0; i != n; ++i) {
    num += (pmts[i].x - mpx) * (pmts[i].dx - mdx)
         + (pmts[i].y - mpy) * (pmts[i].dy - mdy)
         + (pmts[i].z - mpz) * (pmts[i].dz - mdz);
    den += (pmts[i].dx - mdx) * (pmts[i].dx - mdx)
         + (pmts[i].dy - mdy) * (pmts[i].dy - mdy)
         + (pmts[i].dz - mdz) * (pmts[i].dz - mdz);
  }
  const double radius = num / den;
  const double cx = mpx - radius * mdx;
  const double cy = mpy - radius * mdy;
  const double cz = mpz - radius * mdz;

  std::cout << "DOM " << module_id << ": " << n << " PMTs, center ("
            << cx << ", " << cy << ", " << cz << ") m, radius "
            << radius << " m" << std::endl;

  // Ring number = rank of the PMT's dz among the distinct dz values (1 = bottom).
  std::vector<double> ring_dz;
  for (int i = 0; i != n; ++i) {
    const double rounded = std::floor(pmts[i].dz * 100.0 + 0.5) / 100.0;
    bool known = false;
    for (std::size_t r = 0; r != ring_dz.size(); ++r) {
      if (std::fabs(ring_dz[r] - rounded) < 0.02) known = true;
    }
    if (!known) ring_dz.push_back(rounded);
  }
  std::sort(ring_dz.begin(), ring_dz.end());

  gSystem->mkdir(out_dir, kTRUE);

  // --- text table -----------------------------------------------------------
  const TString table_name = Form("%s/pmt_positions_%d.txt", out_dir, module_id);
  std::ofstream table(table_name.Data());
  table << "# DOM " << module_id << "  center ("
        << cx << ", " << cy << ", " << cz << ") m  radius " << radius << " m\n";
  table << "# channel  pmt_id        x        y        z      dx      dy      dz  theta_deg  phi_deg  ring\n";

  for (int i = 0; i != n; ++i) {
    const double theta = std::acos(pmts[i].dz) * 180.0 / M_PI;     // 0 = up, 180 = down
    const double phi   = std::atan2(pmts[i].dy, pmts[i].dx) * 180.0 / M_PI;

    int ring = 0;
    for (std::size_t r = 0; r != ring_dz.size(); ++r) {
      if (std::fabs(ring_dz[r] - pmts[i].dz) < 0.02) ring = static_cast<int>(r) + 1;
    }

    table << Form("%8d %7d %8.3f %8.3f %8.3f %7.3f %7.3f %7.3f %10.1f %8.1f %5d\n",
                  i, pmts[i].pmt_id, pmts[i].x, pmts[i].y, pmts[i].z,
                  pmts[i].dx, pmts[i].dy, pmts[i].dz, theta, phi, ring);
  }
  table.close();

  // --- flattened sphere map: phi vs dz ---------------------------------------
  TCanvas map_canvas("c_map", "pmt map", 1000, 700);
  map_canvas.SetGrid();
  map_canvas.DrawFrame(-200, -1.2, 200, 1.2,
                       Form("DOM %d PMT map (label = channel);azimuth #phi [deg];facing direction d_{z}", module_id));

  TLatex label;
  label.SetTextSize(0.03);
  label.SetTextColor(kRed + 1);

  for (int i = 0; i != n; ++i) {
    const double phi = std::atan2(pmts[i].dy, pmts[i].dx) * 180.0 / M_PI;
    TMarker *m = new TMarker(phi, pmts[i].dz, 20);
    m->Draw();
    label.DrawLatex(phi + 5, pmts[i].dz + 0.04, Form("%d", i));
  }

  map_canvas.SaveAs(Form("%s/pmt_map_%d.pdf", out_dir, module_id));

  // --- hemisphere views (projected onto x-y, viewed from above) --------------
  TCanvas view_canvas("c_views", "hemisphere views", 1200, 600);
  view_canvas.Divide(2, 1);

  for (int side = 0; side != 2; ++side) {
    view_canvas.cd(side + 1);
    gPad->SetGrid();
    gPad->DrawFrame(-0.3, -0.3, 0.3, 0.3,
                    side == 0
                      ? Form("DOM %d upper hemisphere (d_{z} > 0);x #minus x_{DOM} [m];y #minus y_{DOM} [m]", module_id)
                      : Form("DOM %d lower hemisphere (d_{z} < 0);x #minus x_{DOM} [m];y #minus y_{DOM} [m]", module_id));

    TEllipse *sphere = new TEllipse(0, 0, radius, radius);
    sphere->SetFillStyle(0);
    sphere->SetLineColor(kGray + 1);
    sphere->Draw();

    for (int i = 0; i != n; ++i) {
      const bool upper = pmts[i].dz > 0;
      if ((side == 0) != upper) continue;

      const double px = pmts[i].x - cx;
      const double py = pmts[i].y - cy;
      TMarker *m = new TMarker(px, py, 20);
      m->Draw();
      label.DrawLatex(px + 0.012, py + 0.012, Form("%d", i));
    }
  }

  view_canvas.SaveAs(Form("%s/pmt_map_views_%d.pdf", out_dir, module_id));

  std::cout << "Wrote " << out_dir << "/pmt_map_" << module_id << ".pdf, pmt_map_views_"
            << module_id << ".pdf and " << table_name << std::endl;
}
