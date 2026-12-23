// plots EMCal energy resolution and pi0 mass simulated by TestEMCalReso.C
//
// usage: .x plotting/Plot_TestEMCalReso.C  or  .x plotting/Plot_TestEMCalReso.C("file.root")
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
Double_t f_EMCalReso(Double_t *x,Double_t *p);

///////////////////////////////////////////////////////////////////////////////
void Plot_TestEMCalReso(TString InputName = "output/TestEMCalReso.root"){
//
  TFile *fin = TFile::Open(InputName);
  if (!fin || fin->IsZombie()) { cout << "run TestEMCalReso.C first, no file " << InputName << endl; return; }
  TH1::AddDirectory(kFALSE);                                  // histograms stay in memory after file is closed

  TH1D *h_ptpi             = (TH1D*)fin->Get("h_ptpi0");
  TH1D *h_ptpireco         = (TH1D*)fin->Get("h_ptpireco");
  TH2D *h_Ereso            = (TH2D*)fin->Get("h_Ereso");
  TH2D *h_piMass           = (TH2D*)fin->Get("h_piMass");
  TH2D *h_piMassPos        = (TH2D*)fin->Get("h_piMassPos");
  TH2D *h_Ereso1           = (TH2D*)fin->Get("h_Ereso1");
  TH2D *h_piMass1          = (TH2D*)fin->Get("h_piMass1");
  TH2D *h_piMassPos1       = (TH2D*)fin->Get("h_piMassPos1");
  fin->Close();
  TH1::AddDirectory(kTRUE);
  gROOT->cd();

  Double_t pt_low  = 0.1;                                     // range of plots
  Double_t pt_high = 15.;

  MyPlot plot;

  TF1 *EMCalReso = new TF1("EMCalReso",f_EMCalReso,0.,10.,2);
  EMCalReso->SetParameters(0.081,0.021); 
  TF1 *EMCalReso1 = new TF1("EMCalReso1",f_EMCalReso,0.,10.,2);
  EMCalReso1->SetParameters(0.059,0.008); 


  h_Ereso->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_Ereso_mean = (TH1D*)gDirectory->Get("h_Ereso_1");
  h_Ereso_mean->SetName("h_Ereso_mean");
  plot.StyleMe(h_Ereso_mean,20,kTeal,.8);
  TH1D * h_Ereso_sigma = (TH1D*)gDirectory->Get("h_Ereso_2");
  h_Ereso_sigma->SetName("h_Ereso_sigma");
  plot.StyleMe(h_Ereso_sigma,20,kTeal,.8);
  plot.StyleMe(EMCalReso, 20,kTeal,.8);
  h_Ereso1->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt

  TH1D * h_Ereso1_mean = (TH1D*)gDirectory->Get("h_Ereso1_1");
  h_Ereso1_mean->SetName("h_Ereso1_mean");
  plot.StyleMe(h_Ereso1_mean,20,kBlue,.8);
  TH1D * h_Ereso1_sigma = (TH1D*)gDirectory->Get("h_Ereso1_2");
  h_Ereso1_sigma->SetName("h_Ereso1_sigma");
  plot.StyleMe(h_Ereso1_sigma,20,kBlue,.8);
  plot.StyleMe(EMCalReso1, 20,kBlue,.8);

  h_piMass->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_piMass_mean = (TH1D*)gDirectory->Get("h_piMass_1");
  h_piMass_mean->SetName("h_piMass_mean");
  plot.StyleMe(h_piMass_mean,20,kOrange+2,.8);
  TH1D * h_piMass_sigma = (TH1D*)gDirectory->Get("h_piMass_2");
  h_piMass_sigma->SetName("h_piMass_sigma");
  plot.StyleMe(h_piMass_sigma,20,kOrange+2,.8);

  h_piMass1->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_piMass1_mean = (TH1D*)gDirectory->Get("h_piMass1_1");
  h_piMass1_mean->SetName("h_piMass1_mean");
  plot.StyleMe(h_piMass1_mean,20,kRed,.8);
  TH1D * h_piMass1_sigma = (TH1D*)gDirectory->Get("h_piMass1_2");
  h_piMass1_sigma->SetName("h_piMass1_sigma");
  plot.StyleMe(h_piMass1_sigma,20,kRed,.8);

  h_piMassPos->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_piMassPos_mean = (TH1D*)gDirectory->Get("h_piMassPos_1");
  h_piMassPos_mean->SetName("h_piMassPos_mean");
  plot.StyleMe(h_piMassPos_mean,20,kGreen+2,.8);
  TH1D * h_piMassPos_sigma = (TH1D*)gDirectory->Get("h_piMassPos_2");
  h_piMassPos_sigma->SetName("h_piMassPos_sigma");
  plot.StyleMe(h_piMassPos_sigma,20,kGreen+2,.8);

  h_piMassPos1->FitSlicesY(0,0,-1,0,"Q");                            // extract mean and sigma of pi0 mass vs pt
  TH1D * h_piMassPos1_mean = (TH1D*)gDirectory->Get("h_piMassPos1_1");
  h_piMassPos1_mean->SetName("h_piMassPos1_mean");
  plot.StyleMe(h_piMassPos1_mean,20,kGreen,.8);
  TH1D * h_piMassPos1_sigma = (TH1D*)gDirectory->Get("h_piMassPos1_2");
  h_piMassPos1_sigma->SetName("h_piMassPos1_sigma");
  plot.StyleMe(h_piMassPos1_sigma,20,kGreen,.8);

  plot.StyleMe(h_ptpi,   20, kBlue, 1., 1, 2); 
  plot.StyleMe(h_ptpireco, 20, kTeal, 1., 1, 2); 
  TCanvas *c1 = plot.Canvas ("c1",400,500,10,10,1);
  TH1D *f1    = plot.Frame("f1","p_{T} [GeV/c^{2}]","dN/dp_{T} [a.u.]",pt_low,pt_high*.999,1e-12,1.);
  f1->Draw();
  h_ptpi->Draw("sameL Chist");
  h_ptpireco->Draw("sameL Chist");
  TLegend *L1 = plot.Legend(" " ,0.5,.79,.7,.95);
  L1->AddEntry(h_ptpi,"#pi^{0}","l");
  L1->AddEntry(h_ptpireco,"reconstructed #pi^{0}","l");
  L1->Draw("same");
  plot.Reset();
 
  TCanvas *c2 = plot.Canvas ("c2",400,400,10,510);
  TH1D *f2 = plot.Frame("f2","E_{true} [GeV]","(E_{reco}-E_{true})/E_{true}",0.,15.,-0.3,.3);
  f2->Draw();
  h_Ereso->Draw("Col same");
  h_Ereso_mean->Draw("same");
  TLegend *L2 = plot.Legend(" PbSc " ,0.5,.79,.7,.95);
  L2->Draw("same");

  TCanvas *c3 = plot.Canvas ("c3",400,400,260,510);
  TH1D *f3 = plot.Frame("f3","E_{true} [GeV]","(E_{reco}-E_{true})/E_{true}",0.,15.,-0.3,.3);
  f3->Draw();
  h_Ereso1->Draw("Col same");
  h_Ereso1_mean->Draw("same");
  TLegend *L3 = plot.Legend(" PbGl " ,0.5,.79,.7,.95);
  L3->Draw("same");

  TCanvas *c4 = plot.Canvas ("c4",400,400,510,510);
  TH1D *f4 = plot.Frame("f4","<E_{1}+E_{2}> [GeV]","(m_{reco}-m_{true})/m_{true}",0.,5.,0.,1.3);
  f4->Draw();
  h_piMass->Draw("Col same");
  h_piMass_mean->Draw("same");
  TLegend *L4 = plot.Legend(" PbSc " ,0.5,.29,.7,.35);
  L4->Draw("same");

  TCanvas *c5 = plot.Canvas ("c5",400,400,760,510);
  TH1D *f5 = plot.Frame("f5","<E_{1}+E_{2}> [GeV]","(m_{reco}-m_{true})/m_{true}",0.,5.,0.,1.3);
  f5->Draw();
  h_piMass1->Draw("Col same");
  h_piMass1_mean->Draw("same");
  TLegend *L5 = plot.Legend(" PbGl " ,0.5,.29,.7,.35);
  L5->Draw("same");

  TCanvas *c6 = plot.Canvas ("c6",400,400,410,10);
  TH1D *f6 = plot.Frame("f6","<E_{1}+E_{2}> [GeV]","(m_{reco}-m_{true})/m_{true}",0.,5.,0.,1.3);
  f6->Draw();
  h_piMassPos->Draw("Col same");
  h_piMassPos_mean->Draw("same");
  TLegend *L6 = plot.Legend(" PbSc - position resolution only " ,0.3,.29,.7,.35);
  L6->Draw("same");

  plot.SetLeftMargin(0.18);
  TCanvas *c10 = plot.Canvas ("c10",500,400,1010,10);
  TH1D *frame10 = plot.Frame("frame10","E_{reco} [GeV]","#sigma_{E} [%]",0.,8.,0.,.25);
  frame10->Draw();
  h_Ereso_sigma->Draw("same");
  h_piMass_sigma->Scale(sqrt(2));
  h_piMass_sigma->Draw("same");
  h_piMassPos_sigma->Scale(sqrt(2));
  h_piMassPos_sigma->Draw("sameL");
  EMCalReso->Draw("sameL");

  TLegend *L10 = plot.Legend("PbSc fast simulation ",0.5,0.6,0.88,0.95,1.);
  L10->AddEntry(h_Ereso_sigma,"energy resolution","p");
  L10->AddEntry(h_piMass_sigma,"#sqrt{2} x #sigma ( m_{ #pi^{0} }) ","p");
  L10->AddEntry(h_piMassPos_sigma,"#pi^{0} only position resolution ","p");
  L10->AddEntry(EMCalReso,"8.1%/#sqrt{E_{true}} + 2.1%","l");
  L10->Draw("same");

  TCanvas *c11 = plot.Canvas ("c11",500,400,1010,410);
  TH1D *frame11 = plot.Frame("frame11","E_{reco} [GeV]","#sigma_{E_{true}} [%]",0.,8.,0.,.25);
  frame11->Draw();
  h_Ereso1_sigma->Draw("same");
  h_piMass1_sigma->Scale(sqrt(2));
  h_piMass1_sigma->Draw("same");
  h_piMassPos1_sigma->Scale(sqrt(2));
  h_piMassPos1_sigma->Draw("sameL");
  EMCalReso1->Draw("sameL");

  TLegend *L11 = plot.Legend("PbGl fast simulation ",0.5,0.6,0.88,0.95,1.);
  L11->AddEntry(h_Ereso1_sigma,"energy resolution","p");
  L11->AddEntry(h_piMass1_sigma,"#sqrt{2} x #sigma ( m_{ #pi^{0} })","p");
  L11->AddEntry(h_piMassPos1_sigma,"#pi^{0} only position resolution","p");
  L11->AddEntry(EMCalReso1,"5.9%/#sqrt{E_{true}} + 0.8%","l");
  L11->Draw("same");
}

Double_t f_EMCalReso(Double_t *x, Double_t *p) {
//
  Double_t energy = x[0];
  Double_t c1    = p[0];
  Double_t c2    = p[1];
// parameters are square of resolution values!
  Double_t sigma = sqrt(c1*c1/energy + c2*c2); 
//  cout << energy << "  " << sigma << " c1=" << c1 << " c2=" << c2 << endl;  
  return sigma; 
}
