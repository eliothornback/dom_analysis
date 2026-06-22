#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "TDirectory.h"
#include "TError.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TNamed.h"
#include "TString.h"
#include "TTree.h"
#include "TGraph.h"
#include "TMath.h"
#include <cmath>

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
    int module_id;
    double module_t0_ns;
    std::vector<double> pmt_t0_ns;
    std::vector<double> pmt_dx;
    std::vector<double> pmt_dy;
    std::vector<double> pmt_dz;
  };


  struct dom_histograms_t {
    dom_histograms_t() :
      count_matrix(NULL),
      dt_histogram(NULL),
      frames_histogram(NULL),
      frame_count(0),
      livetime_ns(0.0),
      unique_coincidences(0.0)
    {}

    TH2D *count_matrix;
    TH1D *dt_histogram;
    TH1D *frames_histogram;
    std::vector<TH1D *> pair_dt_histograms;
    Long64_t frame_count;
    double livetime_ns;
    double unique_coincidences;
  };


  std::vector<std::string> split_fields(const std::string &line)
  {
    std::vector<std::string> fields;
    std::istringstream buffer(line);
    std::string field;

    while (buffer >> field) {
      fields.push_back(field);
    }

    return fields;
  }


  bool read_nonempty_data_line(std::istream &input, std::string &line)
  {
    while (std::getline(input, line)) {
      if (line.empty()) {
        continue;
      }

      if (line[0] == '#') {
        continue;
      }

      if (line.find_first_not_of(" \t\r\n") == std::string::npos) {
        continue;
      }

      return true;
    }

    return false;
  }


  bool load_detx_modules(const char *detector_file,
                         std::map<int, detx_module_t> &modules,
                         std::string &format_version)
  {
    modules.clear();
    format_version.clear();

    std::ifstream input(detector_file);

    if (!input) {
      return false;
    }

    std::string line;

    if (!read_nonempty_data_line(input, line)) {
      return false;
    }

    {
      const std::vector<std::string> fields = split_fields(line);

      if (fields.size() < 2) {
        return false;
      }

      format_version = fields[1];
    }

    if (!read_nonempty_data_line(input, line)) {
      return false;
    }

    if (!read_nonempty_data_line(input, line)) {
      return false;
    }

    if (!read_nonempty_data_line(input, line)) {
      return false;
    }

    while (read_nonempty_data_line(input, line)) {
      const std::vector<std::string> module_fields = split_fields(line);

      if (module_fields.empty()) {
        continue;
      }

      int module_id = 0;
      int number_of_pmts = 0;
      double module_t0_ns = 0.0;

      if (module_fields.size() == 4) {
        module_id = std::atoi(module_fields[0].c_str());
        number_of_pmts = std::atoi(module_fields[3].c_str());
      } else if (module_fields.size() == 13) {
        module_id = std::atoi(module_fields[0].c_str());
        module_t0_ns = std::atof(module_fields[10].c_str());
        number_of_pmts = std::atoi(module_fields[12].c_str());
      } else {
        continue;
      }

      detx_module_t module;
      module.module_id = module_id;
      module.module_t0_ns = module_t0_ns;
      module.pmt_t0_ns.reserve(number_of_pmts);

      for (int pmt = 0; pmt != number_of_pmts; ++pmt) {
        if (!read_nonempty_data_line(input, line)) {
          return false;
        }

        const std::vector<std::string> pmt_fields = split_fields(line);

        if (pmt_fields.size() != 9) {
          return false;
        }

        module.pmt_t0_ns.push_back(std::atof(pmt_fields[7].c_str()));
      }

      modules[module_id] = module;
    }

    return !modules.empty();
  }


  dom_histograms_t &get_dom_histograms(std::map<int, dom_histograms_t> &storage,
                                       const int module_id,
                                       const double threshold_ns)
  {
    std::map<int, dom_histograms_t>::iterator found = storage.find(module_id);

    if (found != storage.end()) {
      return found->second;
    }

    dom_histograms_t created;

    created.count_matrix = new TH2D(Form("coincidence_count_%d", module_id),
                                    Form("DOM %d coincidence counts;PMT A;PMT B", module_id),
                                    KM3NETDAQ::NUMBER_OF_PMTS,
                                    -0.5,
                                    KM3NETDAQ::NUMBER_OF_PMTS - 0.5,
                                    KM3NETDAQ::NUMBER_OF_PMTS,
                                    -0.5,
                                    KM3NETDAQ::NUMBER_OF_PMTS - 0.5);

    created.dt_histogram = new TH1D(Form("dt_%d", module_id),
                                    Form("DOM %d coincidence #Deltat;#Deltat [ns];pairs", module_id),
                                    200,
                                    -threshold_ns,
                                    threshold_ns);

    created.frames_histogram = new TH1D(Form("frame_coincidences_%d", module_id),
                                        Form("DOM %d coincidence pairs per frame;coincidence pairs / frame;frames", module_id),
                                        200,
                                        -0.5,
                                        199.5);

    created.count_matrix->SetDirectory(NULL);
    created.dt_histogram->SetDirectory(NULL);
    created.frames_histogram->SetDirectory(NULL);

    // One Delta-t histogram per unordered PMT pair (A, B) with A < B.
    // Stored in a flat vector indexed by [pmt_a * NUMBER_OF_PMTS + pmt_b];
    // only the upper triangle (a < b) is allocated, the rest stay NULL.
    created.pair_dt_histograms.assign(KM3NETDAQ::NUMBER_OF_PMTS * KM3NETDAQ::NUMBER_OF_PMTS,
                                      static_cast<TH1D *>(NULL));

    for (int pmt_a = 0; pmt_a != KM3NETDAQ::NUMBER_OF_PMTS; ++pmt_a) {
      for (int pmt_b = pmt_a + 1; pmt_b != KM3NETDAQ::NUMBER_OF_PMTS; ++pmt_b) {
        TH1D *pair_histogram =
          new TH1D(Form("dt_%d_%d_%d", module_id, pmt_a, pmt_b),
                   Form("DOM %d PMT %d-%d coincidence #Deltat;#Deltat [ns];pairs", module_id, pmt_a, pmt_b),
                   200,
                   -threshold_ns,
                   threshold_ns);
        pair_histogram->SetDirectory(NULL);
        created.pair_dt_histograms[pmt_a * KM3NETDAQ::NUMBER_OF_PMTS + pmt_b] = pair_histogram;
      }
    }

    std::pair<std::map<int, dom_histograms_t>::iterator, bool> inserted = storage.insert(std::make_pair(module_id, created));

    return inserted.first->second;
  }


  double fill_pair_coincidences(const std::vector<double> &times_a,
                                const std::vector<double> &times_b,
                                const double threshold_ns,
                                const int pmt_a,
                                const int pmt_b,
                                TH2D *matrix,
                                TH1D *dt_histogram,
                                TH1D *pair_dt_histogram)
  {
    if (times_a.empty() || times_b.empty()) {
      return 0.0;
    }

    double coincidences = 0.0;
    std::size_t low = 0;
    std::size_t high = 0;

    for (std::size_t i = 0; i != times_a.size(); ++i) {
      const double t_a = times_a[i];
      const double lower = t_a - threshold_ns;
      const double upper = t_a + threshold_ns;

      while (low < times_b.size() && times_b[low] < lower) {
        ++low;
      }

      if (high < low) {
        high = low;
      }

      while (high < times_b.size() && times_b[high] <= upper) {
        ++high;
      }

      for (std::size_t j = low; j != high; ++j) {
        const double dt = times_b[j] - t_a;
        matrix->Fill(pmt_a, pmt_b);
        matrix->Fill(pmt_b, pmt_a);
        dt_histogram->Fill(dt);
        if (pair_dt_histogram != NULL) {
          pair_dt_histogram->Fill(dt);
        }
        coincidences += 1.0;
      }
    }

    return coincidences;
  }
}

void pair_coincidence_counter(const char *input_file_name,
                         const char *detector_file,
                         const char *output_file = "coincidence_counter.root",
                         const double threshold_ns = 10.0,
                         const Long64_t max_slices = -1,
                         const double tot_min_ns = 0.0)
{
  using namespace std;
  using namespace KM3NETDAQ;

  if (input_file_name == NULL || string(input_file_name).empty()) {
    ::Error("JCoincidenceCounter", "No input file provided.");
    return;
  }

  if (detector_file == NULL || string(detector_file).empty()) {
    ::Error("JCoincidenceCounter", "A DETX file is required for calibrated times.");
    return;
  }

  if (threshold_ns <= 0.0) {
    ::Error("JCoincidenceCounter", "Threshold must be positive.");
    return;
  }

  std::map<int, detx_module_t> modules;
  std::string detx_version;

  if (!load_detx_modules(detector_file, modules, detx_version)) {
    ::Error("JCoincidenceCounter", "Failed to parse DETX file <%s>.", detector_file);
    return;
  }

  TFile *input_file = TFile::Open(input_file_name, "READ");

  if (input_file == NULL || input_file->IsZombie()) {
    ::Error("JCoincidenceCounter", "Failed to open input file <%s>.", input_file_name);
    return;
  }

  TTree *tree = dynamic_cast<TTree *>(input_file->Get("KM3NET_TIMESLICE_L0"));

  if (tree == NULL) {
    ::Error("JCoincidenceCounter", "Tree <KM3NET_TIMESLICE_L0> not found in <%s>.", input_file_name);
    input_file->Close();
    return;
  }

  tree->SetMakeClass(1);
  TH1::AddDirectory(kFALSE);

  Int_t frame_index = 0;
  std::vector<JDAQSuperFrame> frames;
  TBranch *frame_index_branch = tree->GetBranch("frame_index");
  TBranch *frames_branch = tree->GetBranch("vector<KM3NETDAQ::JDAQSuperFrame>");

  if (frame_index_branch == NULL || frames_branch == NULL) {
    ::Error("JCoincidenceCounter", "Required split branches not found in KM3NET_TIMESLICE_L0.");
    input_file->Close();
    return;
  }

  frame_index_branch->SetAddress(&frame_index);
  frames_branch->SetAddress(&frames);

  const double frame_time_ns = getFrameTime();

  map<int, dom_histograms_t> dom_data;
  set<int> missing_modules;

  Long64_t processed_timeslices = 0;
  Long64_t processed_dom_frames = 0;
  double timeslice_livetime_ns = 0.0;

  const Long64_t entries = tree->GetEntries();
  const Long64_t limit = (max_slices < 0 ? entries : std::min(entries, max_slices));

  for (Long64_t entry = 0; entry != limit; ++entry) {
    frame_index_branch->GetEntry(entry);
    frames_branch->GetEntry(entry);

    if (entry < 3) {
      ::Info("JCoincidenceCounter", "Loaded entry %lld with frame_index=%d and %zu DOM frames.", entry, frame_index, frames.size());
    }

    ++processed_timeslices;
    timeslice_livetime_ns += frame_time_ns;

    for (std::vector<JDAQSuperFrame>::const_iterator frame = frames.begin(); frame != frames.end(); ++frame) {
      if (entry == 0) {
        ::Info("JCoincidenceCounter", "Inspecting first DOM frame: module=%d hits=%d.", frame->getModuleID(), frame->size());
      }

      const int module_id = frame->getModuleID();
      std::map<int, detx_module_t>::const_iterator module = modules.find(module_id);

      if (module == modules.end()) {
        missing_modules.insert(module_id);
        continue;
      }

      dom_histograms_t &histograms = get_dom_histograms(dom_data, module_id, threshold_ns);

      ++processed_dom_frames;
      ++histograms.frame_count;
      histograms.livetime_ns += frame_time_ns;

      vector< vector<double> > times(NUMBER_OF_PMTS);

      for (JDAQSuperFrame::const_iterator hit = frame->begin(); hit != frame->end(); ++hit) {
        const int channel = static_cast<int>(hit->getPMT());

        if (channel < 0 || channel >= NUMBER_OF_PMTS) {
          continue;
        }

        if (channel >= static_cast<int>(module->second.pmt_t0_ns.size())) {
          continue;
        }

        if (static_cast<double>(hit->getToT()) < tot_min_ns) {
          continue;
        }

        const double calibrated_time_ns = static_cast<double>(hit->getT()) +
                                          module->second.module_t0_ns +
                                          module->second.pmt_t0_ns[channel];

        times[channel].push_back(calibrated_time_ns);
      }

      if (entry == 0) {
        ::Info("JCoincidenceCounter", "Finished hit extraction for first DOM frame.");
      }

      for (int pmt = 0; pmt != NUMBER_OF_PMTS; ++pmt) {
        sort(times[pmt].begin(), times[pmt].end());
      }

      double frame_unique_coincidences = 0.0;

      for (int pmt_a = 0; pmt_a != NUMBER_OF_PMTS; ++pmt_a) {
        for (int pmt_b = pmt_a + 1; pmt_b != NUMBER_OF_PMTS; ++pmt_b) {
          frame_unique_coincidences += fill_pair_coincidences(times[pmt_a],
                                                              times[pmt_b],
                                                              threshold_ns,
                                                              pmt_a,
                                                              pmt_b,
                                                              histograms.count_matrix,
                                                              histograms.dt_histogram,
                                                              histograms.pair_dt_histograms[pmt_a * NUMBER_OF_PMTS + pmt_b]);
        }
      }

      histograms.unique_coincidences += frame_unique_coincidences;
      histograms.frames_histogram->Fill(frame_unique_coincidences);

      if (entry == 0) {
        ::Info("JCoincidenceCounter", "Finished coincidence counting for first DOM frame: %.0f unique pairs.", frame_unique_coincidences);
      }
    }
  }

  input_file->Close();

  ::Info("JCoincidenceCounter", "Finished input scan: %lld timeslices, %lld DOM frames.", processed_timeslices, processed_dom_frames);

  if (processed_timeslices == 0) {
    ::Error("JCoincidenceCounter", "No timeslices were processed.");
    return;
  }

  vector<int> module_ids;
  module_ids.reserve(dom_data.size());

  for (map<int, dom_histograms_t>::const_iterator it = dom_data.begin(); it != dom_data.end(); ++it) {
    module_ids.push_back(it->first);
  }

  sort(module_ids.begin(), module_ids.end());

  TH1D dom_frame_summary("dom_frames", "Processed DOM frames;DOM;frames", module_ids.size(), -0.5, module_ids.size() - 0.5);
  TH1D dom_livetime_summary("dom_livetime_s", "DOM livetime;DOM;livetime [s]", module_ids.size(), -0.5, module_ids.size() - 0.5);
  TH1D dom_coinc_summary("dom_total_unique_coincidences", "Total unique coincidence pairs;DOM;unique coincidence pairs", module_ids.size(), -0.5, module_ids.size() - 0.5);
  TH1D dom_rate_summary("dom_total_rate_hz", "Total coincidence pair rate;DOM;rate [Hz]", module_ids.size(), -0.5, module_ids.size() - 0.5);

  for (std::size_t index = 0; index != module_ids.size(); ++index) {
    const int module_id = module_ids[index];
    const int bin = static_cast<int>(index) + 1;
    const TString label = Form("%d", module_id);
    dom_histograms_t &histograms = dom_data[module_id];

    dom_frame_summary.GetXaxis()->SetBinLabel(bin, label);
    dom_livetime_summary.GetXaxis()->SetBinLabel(bin, label);
    dom_coinc_summary.GetXaxis()->SetBinLabel(bin, label);
    dom_rate_summary.GetXaxis()->SetBinLabel(bin, label);

    dom_frame_summary.SetBinContent(bin, histograms.frame_count);
    dom_livetime_summary.SetBinContent(bin, histograms.livetime_ns * 1.0e-9);
    dom_coinc_summary.SetBinContent(bin, histograms.unique_coincidences);

    if (histograms.livetime_ns > 0.0) {
      dom_rate_summary.SetBinContent(bin, histograms.unique_coincidences * 1.0e9 / histograms.livetime_ns);
    }
  }

  TH1D metadata("metadata", "Run metadata;quantity;value", 6, 0.5, 6.5);
  metadata.GetXaxis()->SetBinLabel(1, "threshold_ns");
  metadata.GetXaxis()->SetBinLabel(2, "frame_time_ns");
  metadata.GetXaxis()->SetBinLabel(3, "processed_timeslices");
  metadata.GetXaxis()->SetBinLabel(4, "timeslice_livetime_s");
  metadata.GetXaxis()->SetBinLabel(5, "processed_dom_frames");
  metadata.GetXaxis()->SetBinLabel(6, "doms_found");
  metadata.SetBinContent(1, threshold_ns);
  metadata.SetBinContent(2, frame_time_ns);
  metadata.SetBinContent(3, processed_timeslices);
  metadata.SetBinContent(4, timeslice_livetime_ns * 1.0e-9);
  metadata.SetBinContent(5, processed_dom_frames);
  metadata.SetBinContent(6, module_ids.size());

  TFile output(output_file, "recreate");

  ::Info("JCoincidenceCounter", "Opened output file %s.", output_file);

  for (std::size_t index = 0; index != module_ids.size(); ++index) {
    const int module_id = module_ids[index];
    dom_histograms_t &histograms = dom_data[module_id];

    ::Info("JCoincidenceCounter", "Writing DOM %d output.", module_id);

    TH2D count_matrix_copy(*histograms.count_matrix);
    TH1D dt_histogram_copy(*histograms.dt_histogram);
    TH1D frames_histogram_copy(*histograms.frames_histogram);

    count_matrix_copy.SetDirectory(&output);
    dt_histogram_copy.SetDirectory(&output);
    frames_histogram_copy.SetDirectory(&output);

    count_matrix_copy.Write();
    dt_histogram_copy.Write();
    frames_histogram_copy.Write();

    ::Info("JCoincidenceCounter", "Wrote base histograms for DOM %d.", module_id);

    // Write one Delta-t histogram per PMT pair into a dedicated subdirectory
    TDirectory *pair_dir = output.mkdir(Form("pairs_%d", module_id));
    pair_dir->cd();
    int written_pairs = 0;

    for (int pmt_a = 0; pmt_a != NUMBER_OF_PMTS; ++pmt_a) {
      for (int pmt_b = pmt_a + 1; pmt_b != NUMBER_OF_PMTS; ++pmt_b) {
        TH1D *pair_histogram = histograms.pair_dt_histograms[pmt_a * NUMBER_OF_PMTS + pmt_b];

        if (pair_histogram == NULL) {
          continue;
        }

        TH1D pair_histogram_copy(*pair_histogram);
        pair_histogram_copy.SetDirectory(pair_dir);
        pair_dir->WriteTObject(&pair_histogram_copy);
        ++written_pairs;
      }
    }

    output.cd();

    ::Info("JCoincidenceCounter", "Wrote %d per-pair #Deltat histograms for DOM %d.", written_pairs, module_id);

    TH2D rate_matrix_copy(*histograms.count_matrix);
    rate_matrix_copy.SetName(Form("coincidence_rate_%d", module_id));
    rate_matrix_copy.SetTitle(Form("DOM %d coincidence rates;PMT A;PMT B", module_id));
    rate_matrix_copy.SetDirectory(&output);

    if (histograms.livetime_ns > 0.0) {
      rate_matrix_copy.Scale(1.0e9 / histograms.livetime_ns);
    }

    rate_matrix_copy.Write();

    ::Info("JCoincidenceCounter", "Wrote rate histogram for DOM %d.", module_id);

    TH1D dom_metadata(Form("dom_metadata_%d", module_id), "DOM metadata;quantity;value", 3, 0.5, 3.5);
    dom_metadata.GetXaxis()->SetBinLabel(1, "frames");
    dom_metadata.GetXaxis()->SetBinLabel(2, "livetime_s");
    dom_metadata.GetXaxis()->SetBinLabel(3, "unique_pairs");
    dom_metadata.SetBinContent(1, histograms.frame_count);
    dom_metadata.SetBinContent(2, histograms.livetime_ns * 1.0e-9);
    dom_metadata.SetBinContent(3, histograms.unique_coincidences);
    dom_metadata.Write();
  }

  output.cd();
  metadata.Write();
  dom_frame_summary.Write();
  dom_livetime_summary.Write();
  dom_coinc_summary.Write();
  dom_rate_summary.Write();

  ::Info("JCoincidenceCounter", "Wrote global summary objects.");

  TNamed input_name("input_file", input_file_name);
  TNamed detector_name("detector_file", detector_file);
  TNamed tree_name("tree_name", "KM3NET_TIMESLICE_L0");
  TNamed detx_name("detx_version", detx_version.c_str());
  input_name.Write();
  detector_name.Write();
  tree_name.Write();
  detx_name.Write();

  if (!missing_modules.empty()) {
    std::ostringstream warning;
    bool first = true;

    for (std::set<int>::const_iterator it = missing_modules.begin(); it != missing_modules.end(); ++it) {
      if (!first) {
        warning << ',';
      }
      warning << *it;
      first = false;
    }

    TNamed missing("missing_modules", warning.str().c_str());
    missing.Write();
  }

  output.Write();
  output.Close();

  ::Info("JCoincidenceCounter",
         "Wrote %s from %lld timeslices and %lld DOM frames across %zu DOMs.",
         output_file,
         processed_timeslices,
         processed_dom_frames,
         module_ids.size());
}
