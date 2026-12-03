// Overwrite events/<sample>/<hist> (the single-bin exposure TH1D medulla writes
// per sample, "Livetime" by default, or "POT") in place. Used by
// run_cc_sideband.sh --offbeam-exposure to fill the off-beam gate count that
// ReCAF2026 off-beam headers do not carry, and the on-beam good-run POT and
// livetime from the selection's <tree>_exposure trees (offbeam_gates.py).
// Prints "SET_LIVETIME_OK <hist> <old> -> <new>" on success.
#include <cstdio>
#include "TFile.h"
#include "TDirectory.h"
#include "TH1D.h"
#include "TString.h"

void set_livetime(const char * fn, const char * sample, double value, const char * hist = "Livetime")
{
    TFile f(fn, "UPDATE");
    if(f.IsZombie()) { printf("SET_LIVETIME_FAIL cannot open %s\n", fn); return; }
    TDirectory * d = f.GetDirectory(Form("events/%s", sample));
    TH1D * h = d ? (TH1D *) d->Get(hist) : nullptr;
    if(!h) { printf("SET_LIVETIME_FAIL no events/%s/%s in %s\n", sample, hist, fn); return; }
    double old = h->GetBinContent(1);
    h->SetBinContent(1, value);
    d->cd();
    h->Write(hist, TObject::kOverwrite);
    f.Close();
    printf("SET_LIVETIME_OK %s %.10g -> %.10g\n", hist, old, value);
}
