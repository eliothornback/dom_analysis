void rate_check() {
  TFile *fc = TFile::Open("coincidence_counter.root");
  if (!fc || fc->IsZombie()) { printf("missing coincidence_counter.root\n"); return; }
  TH1 *meta = (TH1*)fc->Get("metadata");
  double T = meta ? meta->GetBinContent(4) : 0;
  TFile *fu = TFile::Open("updown.root");
  if (!fu || fu->IsZombie()) { printf("missing updown.root\n"); return; }
  TH1 *mult = (TH1*)fu->Get("cluster_multiplicity");
  if (!mult) { printf("no cluster_multiplicity. contents:\n"); fu->ls(); return; }
  printf("livetime = %.1f s   (expected cosmic rate ~15 Hz)\n", T);
  for (double thr : {5.,6.,8.,10.,12.}) {
    double n = mult->Integral(mult->FindBin(thr), mult->GetNbinsX());
    printf("  >= %2.0f PMTs: %8.0f clusters  ->  %6.2f Hz\n", thr, n, T>0 ? n/T : 0);
  }
}
