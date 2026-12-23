// plots momentum and angular resolution of the tracking simulated by TestDCReso.C
//
// usage: .x plotting/Plot_TestDCReso.C  or  .x plotting/Plot_TestDCReso.C("file.root")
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
void Plot_TestDCReso(TString InputName = "output/TestDCReso.root"){
//
  TFile *fin = TFile::Open(InputName);
  if (!fin || fin->IsZombie()) { cout << "run TestDCReso.C first, no file " << InputName << endl; return; }
  TH1::AddDirectory(kFALSE);                                  // histograms stay in memory after file is closed

  TH1D *h_ptpi             = (TH1D*)fin->Get("h_ptpi");
  TH1D *h_ptpireco         = (TH1D*)fin->Get("h_ptpireco");
  TH2D *h_butsyk           = (TH2D*)fin->Get("h_butsyk");
  TH2D *h_areso            = (TH2D*)fin->Get("h_areso");
  TH2D *h_ptreso           = (TH2D*)fin->Get("h_ptreso");
  TH2D *h_ptreso2          = (TH2D*)fin->Get("h_ptreso2");
  TH2D *h_phireso          = (TH2D*)fin->Get("h_phireso");
  TH2D *h_etareso          = (TH2D*)fin->Get("h_etareso");
  fin->Close();
  TH1::AddDirectory(kTRUE);
  gROOT->cd();

  Double_t pt_low  = 0.1;                                     // range of plots
  Double_t pt_high = 15.;

  MyPlot plot;

  plot.StyleMe(h_ptpi,   20, kBlue, 1., 1, 2);
  plot.StyleMe(h_ptpireco, 20, kTeal, 1., 1, 2);

  h_ptreso2->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_reso_mean = (TH1D*)gDirectory->Get("h_ptreso2_1");
  h_reso_mean->SetName("h_reso_mean");
  plot.StyleMe(h_reso_mean,20,kTeal,.8);
  TH1D * h_reso_sigma = (TH1D*)gDirectory->Get("h_ptreso2_2");
  h_reso_sigma->SetName("h_reso_sigma");
  plot.StyleMe(h_reso_sigma,20,kTeal,.8);

  h_phireso->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_phi_mean = (TH1D*)gDirectory->Get("h_phireso_1");
  h_phi_mean->SetName("h_phi_mean");
  plot.StyleMe(h_phi_mean,20,kOrange+2l,.8);
  TH1D * h_phi_sigma = (TH1D*)gDirectory->Get("h_phireso_2");
  h_phi_sigma->SetName("h_phi_sigma");
  plot.StyleMe(h_phi_sigma,20,kOrange+2,.8);

  h_etareso->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_eta_mean = (TH1D*)gDirectory->Get("h_etareso_1");
  h_eta_mean->SetName("h_eta_mean");
  plot.StyleMe(h_eta_mean,20,kGreen+2l,.8);
  TH1D * h_eta_sigma = (TH1D*)gDirectory->Get("h_etareso_2");
  h_eta_sigma->SetName("h_eta_sigma");
  plot.StyleMe(h_eta_sigma,20,kGreen+2,.8);

 ////////////////////////////////////////////////////////////////////////////

  TCanvas *c1 = plot.Canvas ("c1",400,500,10,10,1);
  TH1D *frame1 = plot.Frame("frame1","pt","counts",pt_low,pt_high*.999,1e-12,1.);
  frame1->Draw();
  h_ptpi->Draw("sameL Chist");
  h_ptpireco->Draw("sameL Chist");
  TCanvas *c2 = plot.Canvas ("c2",600,300,410,10);
  TH1D *frame2 = plot.Frame("frame2","phi","q/pt",-2.*TMath::Pi(),2*TMath::Pi(),-6.,6.);
  frame2->Draw();
  h_butsyk->Draw("Col same");
  plot.Reset();
 
  TCanvas *c3 = plot.Canvas ("c3",400,400,10,510);
  TH1D *frame3 = plot.Frame("frame3","q/pt true","q/pt reco",-6.,6.,-6.,6.);
  frame3->Draw();
  h_areso->Draw("Col same");

  TCanvas *c4 = plot.Canvas ("c4",400,400,110,510);
  TH1D *frame4 = plot.Frame("frame4","pt true","pt reco",0.,15.,0.,30.);
  frame4->Draw();
  h_ptreso->Draw("Col same");

  TCanvas *c5 = plot.Canvas ("c5",400,400,210,510);
  TH1D *frame5 = plot.Frame("frame5","pt true","pt reco-true",0.,15.,-0.3,.3);
  frame5->Draw();
  h_ptreso2->Draw("Col same");
  h_reso_mean->Draw("same");

  plot.SetLeftMargin(0.2);
  TCanvas *c6 = plot.Canvas ("c6",400,400,310,510);
  TH1D *frame6 = plot.Frame("frame6","pt true","Dphi ",0.,5.,-0.1,.1);
  frame6->Draw();
  h_phireso->Draw("Col same");
  h_phi_mean->Draw("same");

  TCanvas *c7 = plot.Canvas ("c7",400,400,410,510);
  TH1D *frame7 = plot.Frame("frame7","pt true","Deta ",0.,5.,-0.1,.1);
  frame7->Draw();
  h_etareso->Draw("Col same");
  h_eta_mean->Draw("same");
  plot.Reset();

  plot.SetLeftMargin(0.2);
  TCanvas *c10 = plot.Canvas ("c10",500,300,1010,10);
  TH1D *frame10 = plot.Frame("frame10","pt true","#sigma_{pt} (%)",0.,5.,0.,.06);
  frame10->Draw();
  h_reso_sigma->Draw("same");

  TCanvas *c11 = plot.Canvas ("c11",500,300,1010,310);
  TH1D *frame11 = plot.Frame("frame11","pt true","#sigma_{#phi} (rad)",0.,5.,0.,.03499);
  frame11->Draw();
  h_phi_sigma->Draw("same");
 
  TCanvas *c12 = plot.Canvas ("c12",500,300,1010,610);
  TH1D *frame12 = plot.Frame("frame12","pt true","#sigma_{#eta} (rad)",0.,5.,0.,.03499);
  frame12->Draw();
  h_eta_sigma->Draw("same");
}
