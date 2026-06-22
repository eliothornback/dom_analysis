void draw_matrix(const char *root_file = "coincidence_counter.root",
                 int module_id = 810309703,
                 const char *out_pdf = "coincidence_count.pdf")
{
  gStyle->SetOptStat(0);
  TFile *f = TFile::Open(root_file);
  if (!f || f->IsZombie()) { printf("cannot open %s\n", root_file); return; }
  TH2D *h = (TH2D*)f->Get(Form("coincidence_count_%d", module_id));
  if (!h) { printf("no coincidence_count_%d in %s\n", module_id, root_file); return; }
  TCanvas c("c","c",900,700); c.SetRightMargin(0.15);
  h->Draw("COLZ");
  c.Print(out_pdf);
  printf("wrote %s\n", out_pdf);
}
