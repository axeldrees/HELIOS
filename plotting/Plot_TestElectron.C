// plots E/p of electrons simulated by TestElectron.C
//
// usage: .x plotting/Plot_TestElectron.C  or  .x plotting/Plot_TestElectron.C("file.root")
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
#include "../HELIOSLibrary/PHENIXSetup.h"              // resolution parameters

using namespace std;
Double_t f_EcalReso(Double_t *x,Double_t *p);
Double_t f_DCReso(Double_t *x,Double_t *p);
Double_t f_EoPReso(Double_t *x,Double_t *p);

///////////////////////////////////////////////////////////////////////////////
void Plot_TestElectron(TString InputName = "output/TestElectron.root"){
//
  TFile *fin = TFile::Open(InputName);
  if (!fin || fin->IsZombie()) { cout << "run TestElectron.C first, no file " << InputName << endl; return; }
  TH1::AddDirectory(kFALSE);                                  // histograms stay in memory after file is closed

  TH1D *h_pt               = (TH1D*)fin->Get("h_pt");
  TH1D *h_ptreco           = (TH1D*)fin->Get("h_ptreco");
  TH1D *h_Ereco            = (TH1D*)fin->Get("h_Ereco");
  TH2D *h_butsyk           = (TH2D*)fin->Get("h_butsyk");
  TH2D *h_EoP              = (TH2D*)fin->Get("h_EoP");
  TH2D *h_EoP_Ereso        = (TH2D*)fin->Get("h_EoP_Ereso");
  TH2D *h_EoP_ptreso       = (TH2D*)fin->Get("h_EoP_ptreso");
  TH2D *h_EoP_corr         = (TH2D*)fin->Get("h_EoP_corr");
  TH2D *h_EoP_brems        = (TH2D*)fin->Get("h_EoP_brems");
  fin->Close();
  TH1::AddDirectory(kTRUE);
  gROOT->cd();

  Double_t pt_low  = 0.0;                                     // range of plots
  Double_t pt_high = 15.;

  MyPlot plot;

  TF1 *EMCalReso = new TF1("EMCalReso",f_EcalReso,0.,10.,2);
  EMCalReso->SetParameters(sigma_E_PbSc_c1,sigma_E_PbSc_c2); 
  TF1 *MomReso = new TF1("MomReso",f_DCReso,0.,10.,2);
  MomReso->SetParameters(sigma_p_c1,sigma_p_c2); 
  TF1 *EoPReso = new TF1("EoPReso",f_EoPReso,0.,10.,4);
  EoPReso->SetParameters(sigma_p_c1,sigma_p_c2,sigma_E_PbSc_c1,sigma_E_PbSc_c2); 
  plot.StyleMe(EMCalReso, 0, kRed, 0, 2, 1.5);
  plot.StyleMe(MomReso, 0, kRed, 0, 2, 1.5);
  plot.StyleMe(EoPReso, 0, kBlue, 0, 1, 2.5);

  plot.StyleMe(h_pt, 20, kBlue, 1., 1, 2);
  plot.StyleMe(h_ptreco, 20, kTeal, 1., 1, 2);
  plot.StyleMe(h_Ereco, 20, kOrange+2, 1., 1, 2);

  if (h_pt->GetEntries()>2000){                                // needs enough events for the fits
  h_EoP->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_EoP_mean = (TH1D*)gDirectory->Get("h_EoP_1");
  h_EoP_mean->SetName("h_EoP_mean");
  plot.StyleMe(h_EoP_mean,20,kTeal,.8);
  TH1D * h_EoP_sigma = (TH1D*)gDirectory->Get("h_EoP_2");
  h_EoP_sigma->SetName("h_EoP_sigma");
  plot.StyleMe(h_EoP_sigma,20,kTeal,.8);

  h_EoP_Ereso->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_EoP_Emean = (TH1D*)gDirectory->Get("h_EoP_Ereso_1");
  h_EoP_Emean->SetName("h_EoP_Emean");
  plot.StyleMe(h_EoP_Emean,20,kOrange+2,.8);
  TH1D * h_EoP_Esigma = (TH1D*)gDirectory->Get("h_EoP_Ereso_2");
  h_EoP_Esigma->SetName("h_EoP_Esigma");
  plot.StyleMe(h_EoP_Esigma,20,kOrange+2,.8);

  h_EoP_ptreso->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_EoP_ptmean = (TH1D*)gDirectory->Get("h_EoP_ptreso_1");
  h_EoP_ptmean->SetName("h_EoP_ptmean");
  plot.StyleMe(h_EoP_ptmean,20,kGreen+2,.8);
  TH1D * h_EoP_ptsigma = (TH1D*)gDirectory->Get("h_EoP_ptreso_2");
  h_EoP_ptsigma->SetName("h_EoP_ptsigma");
  plot.StyleMe(h_EoP_ptsigma,20,kGreen+2,.8);

  h_EoP_corr->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_EoP_cmean = (TH1D*)gDirectory->Get("h_EoP_corr_1");
  h_EoP_cmean->SetName("h_EoP_cmean");
  plot.StyleMe(h_EoP_cmean,20,kGray+2,.8);
  TH1D * h_EoP_csigma = (TH1D*)gDirectory->Get("h_EoP_corr_2");
  h_EoP_csigma->SetName("h_EoP_csigma");
  plot.StyleMe(h_EoP_csigma,20,kGray+2,.8);

  h_EoP_brems->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_EoP_bmean = (TH1D*)gDirectory->Get("h_EoP_brems_1");
  h_EoP_bmean->SetName("h_EoP_bmean");
  plot.StyleMe(h_EoP_bmean,20,kMagenta-1,.8);
  TH1D * h_EoP_bsigma = (TH1D*)gDirectory->Get("h_EoP_brems_2");
  h_EoP_bsigma->SetName("h_EoP_bsigma");
  plot.StyleMe(h_EoP_bsigma,20,kMagenta-1,.8);
  
 ////////////////////////////////////////////////////////////////////////////

  TCanvas *c1 = plot.Canvas ("c1",400,500,10,10,1);
  TH1D *frame1 = plot.Frame("frame1","pt","counts",pt_low,pt_high*.999,1e-12,1.);
  frame1->Draw();
  h_pt->Draw("sameL Chist");
  h_ptreco->Draw("sameL Chist");
  h_Ereco->Draw("sameL Chist");
  TCanvas *c2 = plot.Canvas ("c2",600,300,410,10);
  TH1D *frame2 = plot.Frame("frame2","phi","q/pt",-2.*TMath::Pi(),2*TMath::Pi(),-6.,6.);
  frame2->Draw();
  h_butsyk->Draw("Col same");
  plot.Reset();
 
  TCanvas *c3 = plot.Canvas ("c3",400,400,10,510);
  TH1D *frame3 = plot.Frame("frame3","p_{reco} [Gev/c]","E/p reconstrcuted",0.,10.,0.4,1.6);
  frame3->Draw();
  h_EoP->Draw("Col same");
  h_EoP_mean->Draw("same");

  TCanvas *c4 = plot.Canvas ("c4",400,400,210,510);
  TH1D *frame4 = plot.Frame("frame4","p_{reco} [Gev/c]","E/p reconstrcuted",0.,10.,0.4,1.6);
  frame4->Draw();
  h_EoP_Ereso->Draw("Col same");
  h_EoP_Emean->Draw("same");
  
  TCanvas *c5 = plot.Canvas ("c5",400,400,410,510);
  TH1D *frame5 = plot.Frame("frame5","p_{reco} [Gev/c]","E/p reconstrcuted",0.,10.,0.4,1.6);
  frame5->Draw();
  h_EoP_ptreso->Draw("Col same");
  h_EoP_ptmean->Draw("same");

  TCanvas *c6 = plot.Canvas ("c6",400,400,610,510);
  TH1D *frame6 = plot.Frame("frame6","p_{reco} [Gev/c]","E/p reconstrcuted",0.,10.,0.9,1.1);
  frame6->Draw();
  h_EoP_corr->Draw("Col same");
  h_EoP_cmean->Draw("same");

  TCanvas *c7 = plot.Canvas ("c7",400,400,810,510);
  TH1D *frame7 = plot.Frame("frame7","p_{reco} [Gev/c]","E/p reconstrcuted",0.,10.,0.0,1.5);
  frame7->Draw();
  h_EoP_brems->Draw("Col same");
  h_EoP_bmean->Draw("same");

  plot.SetLeftMargin(0.2);
  TCanvas *c10 = plot.Canvas ("c10",500,300,1010,10);
  TH1D *frame10 = plot.Frame("frame10","E_{reco}","#sigma_{E/p} (%)",0.,10.,0.,.2);
  frame10->Draw();
  h_EoP_sigma->Draw("same");
  h_EoP_Esigma->Draw("same");
  h_EoP_ptsigma->Draw("same");
  h_EoP_csigma->Draw("same");
  h_EoP_bsigma->Draw("same");
  EMCalReso->Draw("sameL");
  MomReso->Draw("sameL");
  EoPReso->Draw("sameL");

  TLegend *L10 = plot.Legend("E/p Fast Simulation Results",0.3,.6,.46,.92);
  L10->AddEntry(h_EoP_mean," all effects","p");
  L10->AddEntry(h_EoP_Emean," E_{reco}/p_{true} ","p");
  L10->AddEntry(h_EoP_bmean," E_{reco}/p_{true} + bremsstrahlung","p");
  L10->AddEntry(h_EoP_ptmean," E_{true}/p_{reco}","p");
  L10->AddEntry(h_EoP_cmean," impact angle contribution","p");
  L10->AddEntry(EoPReso, " energy and momentum resolution ");
  L10->Draw("same");

  TCanvas *c11 = plot.Canvas ("c11",500,300,1010,310);
  TH1D *frame11 = plot.Frame("frame11","E_{reco}","<E/p> ",0.,10.,0.92,1.02);
  frame11->Draw();
  h_EoP_mean->Draw("same");
  h_EoP_Emean->Draw("same");
  h_EoP_ptmean->Draw("same");
  h_EoP_cmean->Draw("same");
  h_EoP_bmean->Draw("same");
//  EMCalReso->Draw("sameL");
//  MomReso->Draw("sameL");
//  EoPReso->Draw("sameL");

  TLegend *L11 = plot.Legend("E/p Fast Simulation Results",0.3,.2,.5,.52);
  L11->AddEntry(h_EoP_mean," all effects","p");
  L11->AddEntry(h_EoP_Emean," E_{reco}/p_{true} ","p");
  L11->AddEntry(h_EoP_bmean," E_{reco}/p_{true} + bremsstrahlung","p");
  L11->AddEntry(h_EoP_ptmean," E_{true}/p_{reco}","p");
  L11->AddEntry(h_EoP_cmean," impact angle contribution","p");
  L11->Draw("same");

  }
}

Double_t f_EcalReso(Double_t *x, Double_t *p) {
//
  Double_t energy = x[0];
  Double_t c1    = p[0];
  Double_t c2    = p[1];
// parameters are square of resolution values!
  Double_t sigma = sqrt(c1*c1/energy + c2*c2); 
//  cout << energy << "  " << sigma << " c1=" << c1 << " c2=" << c2 << endl;  
  return sigma; 
}

Double_t f_DCReso(Double_t *x, Double_t *p) {
//
  Double_t pt    = x[0];
  Double_t c1    = p[0];
  Double_t c2    = p[1];
// parameters are square of resolution values!
  Double_t sigma = sqrt(c1*c1 + c2*c2*pt*pt); 
  return sigma; 
}

Double_t f_EoPReso(Double_t *x, Double_t *p) {
//
  Double_t E       = x[0];
  Double_t DCc1    = p[0];
  Double_t DCc2    = p[1];
  Double_t c1      = p[2];
  Double_t c2      = p[3];
// parameters are square of resolution values!
  Double_t sigma = sqrt(DCc1*DCc1 + DCc2*DCc2*E*E + c1*c1/E + c2*c2); 
  return sigma; 
}
