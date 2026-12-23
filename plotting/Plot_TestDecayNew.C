// plots pi0 decay photons with EMCal shower reconstruction simulated by TestDecayNew.C
//
// usage: .x plotting/Plot_TestDecayNew.C  or  .x plotting/Plot_TestDecayNew.C("file.root")
// needs the MyPlot repository (https://github.com/axeldrees/MyPlot) next to the HELIOS directory
//
#include <iostream>
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TF1.h>
#include <TMath.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include "../../MyPlot/MyPlot.C"

using namespace std;

///////////////////////////////////////////////////////////////////////////////
void Plot_TestDecayNew(TString InputName = "output/TestDecayNew.root"){
//
  TFile *fin = TFile::Open(InputName);
  if (!fin || fin->IsZombie()) { cout << "run TestDecayNew.C first, no file " << InputName << endl; return; }
  TH1::AddDirectory(kFALSE);                                  // histograms stay in memory after file is closed

  TH1D *h_ptpi             = (TH1D*)fin->Get("h_ptpi");
  TH1D *h_ptpiReco         = (TH1D*)fin->Get("h_ptpiReco");
  TH1D *h_pt_gpi           = (TH1D*)fin->Get("h_pt_gpi");
  TH1D *h_pt_gpi1          = (TH1D*)fin->Get("h_pt_gpi1");
  TH1D *h_pt_gpi2          = (TH1D*)fin->Get("h_pt_gpi2");
  TH1D *h_pteta            = (TH1D*)fin->Get("h_pteta");
  TH1D *h_pt_geta          = (TH1D*)fin->Get("h_pt_geta");
  TH1D *h_pt_geta1         = (TH1D*)fin->Get("h_pt_geta1");
  TH1D *h_ptomega          = (TH1D*)fin->Get("h_ptomega");
  TH1D *h_pt_gomega        = (TH1D*)fin->Get("h_pt_gomega");
  TH1D *h_ptetap           = (TH1D*)fin->Get("h_ptetap");
  TH1D *h_pt_getap         = (TH1D*)fin->Get("h_pt_getap");
  fin->Close();
  TH1::AddDirectory(kTRUE);
  gROOT->cd();

  Double_t pt_low  = 0.1;                                     // range of plots
  Double_t pt_high = 20.;

  MyPlot plot;

  plot.StyleMe(h_ptpi,   20, kBlue, 1., 1, 2);
  plot.StyleMe(h_ptpiReco,   20, kBlue+3, 1.,1, 2);
  plot.StyleMe(h_pt_gpi, 20, kBlue, 1., 2, 2);
  plot.StyleMe(h_pt_gpi1, 20, kBlue+3, 1., 10, 2);
  plot.StyleMe(h_pt_gpi2, 20, kBlue-9, 1., 6, 2);
  plot.StyleMe(h_pteta,   20, kRed, 1., 1, 2);
  plot.StyleMe(h_pt_geta, 20, kRed, 1., 2, 2);
  plot.StyleMe(h_pt_geta1, 20, kRed+3, 1., 10, 2);
  plot.StyleMe(h_ptomega,   20, kGreen+2, 1., 1, 2);
  plot.StyleMe(h_pt_gomega, 20, kGreen+2, 1., 2, 2);
  plot.StyleMe(h_ptetap,   20, kOrange+2, 1., 1, 2);
  plot.StyleMe(h_pt_getap, 20, kOrange+2, 1., 2, 2);

  TH1D *h_R_g         = (TH1D*)h_pt_gpi1->Clone("h_R_g");         // (B) single gamma from pi0
  TH1D *h_R_g1        = (TH1D*)h_pt_gpi1->Clone("h_R_g1");
  h_R_g->Divide(h_pt_gpi);                                        // (1+K) = (A)/(B)                             
  
  h_R_g1->Add(h_pt_gpi2);
  h_R_g1->Divide(h_pt_gpi);
  plot.StyleMe(h_R_g1, 20, kBlue-9, 1., 6, 2); 

  TH1D *h_ae_pi      = (TH1D*)h_ptpiReco->Clone("h_ae_pi");
  h_ae_pi->Divide(h_ptpi);
  TCanvas *c1 = plot.Canvas ("c1",400,600,10,10,1);
  TH1D *pt1 = plot.Frame("pt1","p_{T} [GeV/c^{2}]","dN/dp_{T} [a.u.]",pt_low,pt_high*.999,1e-12,0.01);
  pt1->Draw();
  h_ptpi->Draw("sameL Chist");
  h_ptpiReco->Draw("sameL Chist");
//  h_pteta->Draw("sameL Chist");
//  h_ptomega->Draw("sameL Chist");
//  h_ptetap->Draw("sameL Chist");

  TLegend *L1 = plot.Legend("" ,0.4,.79,.9,.95);
  L1->AddEntry(h_ptpi,"#pi^{0} generated" ,"l");
  L1->AddEntry(h_ptpiReco,"#pi^{0} reconstructed" ,"l");
//  L1->AddEntry(h_pteta,"#eta","l");
//  L1->AddEntry(h_ptomega,"#omega","l");  
//  L1->AddEntry(h_ptetap,"#eta'","l");  
  L1->Draw("same");

///////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c11 = plot.Canvas ("c11",400,600,410,10,1);
  TH1D *pt2 = plot.Frame("pt2","p_{T} [GeV/c^{2}]","dN/dp_{T} [a.u.]",pt_low,pt_high*.999,1e-13,0.001);
  pt2->Draw();
//  h_ptpi->Draw("sameL Chist");
//  h_ptpiReco->Draw("sameL Chist");
  h_pt_gpi->Draw("same Chist" );
  h_pt_gpi1->Draw("same Chist" );
  h_pt_gpi2->Draw("same Chist" );
//  h_pt_geta->Draw("same Chist");
//  h_pt_geta1->Draw("same Chist");
//  h_pt_gomega->Draw("same Chist");
//  h_pt_getap->Draw("same Chist");

  TLegend *L11 = plot.Legend("#gamma from #pi^{0} decays of" ,0.3,.69,.9,.95);
  L11->AddEntry(h_pt_gpi,"no shower merging","l");
  L11->AddEntry(h_pt_gpi1,"#gamma's lost #Delta < 2 towers","l");
  L11->AddEntry(h_pt_gpi2,"#pi^{0} one shower  < 2 towers","l");
//  L11->AddEntry(h_pt_geta,"#eta","l");
//  L11->AddEntry(h_pt_gomega,"#omega","l");  
//  L11->AddEntry(h_pt_getap,"#eta'","l");  
  L11->Draw("same");
  plot.Reset();

////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c22= plot.Canvas ("c22",400,300,810,610);
  TH1D *ptr2 = plot.Frame("ptr2","p_{T} [GeV/c^{2}]","(1+K)",pt_low,pt_high*.999,0.002,3.5);
  ptr2->Draw();
  h_R_g->Draw("same Chist");
  h_R_g1->Draw("same Chist");

  plot.Reset();

  TLegend *L22 = plot.Legend(" " ,0.25,.69,.55,.9,1.2);
  L22->AddEntry(h_R_g,"#gamma loss only","l");
  L22->AddEntry(h_R_g1,"#gamma loss and #pi^{0} merged","l");
  L22->Draw("same");

  plot.Reset();

////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c21= plot.Canvas ("c21",400,300,410,610);
  TH1D *ptr3 = plot.Frame("ptr3","p_{T} [GeV/c^{2}]","acc x #epsilon",pt_low,pt_high*.999,0.002,.27);
  ptr3->Draw();
  h_ae_pi->Draw("same Chist");

  TLegend *L21 = plot.Legend("#pi^{0} " ,0.25,.79,.55,.9,1.2);
  L21->Draw("same");

  plot.Reset();
}
