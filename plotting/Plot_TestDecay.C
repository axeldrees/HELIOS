// plots photons and e+e- pairs from the decays simulated by TestDecay.C
//
// usage: .x plotting/Plot_TestDecay.C  or  .x plotting/Plot_TestDecay.C("file.root")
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
void Plot_TestDecay(TString InputName = "output/TestDecay.root"){
//
  TFile *fin = TFile::Open(InputName);
  if (!fin || fin->IsZombie()) { cout << "run TestDecay.C first, no file " << InputName << endl; return; }
  TH1::AddDirectory(kFALSE);                                  // histograms stay in memory after file is closed

  TH1D *h_ptpi             = (TH1D*)fin->Get("h_ptpi");
  TH1D *h_pt_gpi           = (TH1D*)fin->Get("h_pt_gpi");
  TH1D *h_masspi           = (TH1D*)fin->Get("hmasspi");
  TH1D *h_pteta            = (TH1D*)fin->Get("h_pteta");
  TH1D *h_pt_geta          = (TH1D*)fin->Get("h_pt_geta");
  TH1D *h_masseta          = (TH1D*)fin->Get("hmasseta");
  TH1D *h_ptrho0           = (TH1D*)fin->Get("h_ptrho0");
  TH1D *h_massrho0         = (TH1D*)fin->Get("hmassrho0");
  TH1D *h_ptomega          = (TH1D*)fin->Get("h_ptomega");
  TH1D *h_pt_gomega        = (TH1D*)fin->Get("h_pt_gomega");
  TH1D *h_massomega        = (TH1D*)fin->Get("hmassomega");
  TH1D *h_ptetap           = (TH1D*)fin->Get("h_ptetap");
  TH1D *h_pt_getap         = (TH1D*)fin->Get("h_pt_getap");
  TH1D *h_massetap         = (TH1D*)fin->Get("hmassetap");
  TH1D *h_ptphi            = (TH1D*)fin->Get("h_ptphi");
  TH1D *h_massphi          = (TH1D*)fin->Get("hmassphi");
  TH1D *h_massjpsi         = (TH1D*)fin->Get("hmassjpsi");
  TH1D *h_masspsip         = (TH1D*)fin->Get("hmasspsip");
  TH1D *h_pt_g             = (TH1D*)fin->Get("h_pt_g");
  TH1D *h_mass             = (TH1D*)fin->Get("hmass");
  fin->Close();
  TH1::AddDirectory(kTRUE);
  gROOT->cd();

  Double_t pt_low  = 0.1;                                     // range of plots
  Double_t pt_high = 15.;

  MyPlot plot;

  plot.StyleMe(h_ptpi,   20, kBlue, 1., 1, 2);
  plot.StyleMe(h_pt_gpi, 20, kBlue, 1., 2, 2);
  plot.StyleMe(h_masspi, 20, kBlue, 1., 1, 2);
  plot.StyleMe(h_pteta,   20, kRed, 1., 1, 2);
  plot.StyleMe(h_pt_geta, 20, kRed, 1., 2, 2);
  plot.StyleMe(h_masseta, 20, kRed, 1., 1, 2);
  plot.StyleMe(h_ptrho0,   20, kMagenta, 1., 1, 2);
  plot.StyleMe(h_massrho0, 20, kMagenta, 1., 1, 2);
  plot.StyleMe(h_ptomega,   20, kGreen+2, 1., 1, 2);
  plot.StyleMe(h_pt_gomega, 20, kGreen+2, 1., 2, 2);
  plot.StyleMe(h_massomega, 20, kGreen+2, 1., 1, 2);
  plot.StyleMe(h_ptetap,   20, kOrange+2, 1., 1, 2);
  plot.StyleMe(h_pt_getap, 20, kOrange+2, 1., 2, 2);
  plot.StyleMe(h_massetap, 20, kOrange+2, 1., 1, 2);
  plot.StyleMe(h_ptphi,   20, kTeal, 1., 1, 2);
  plot.StyleMe(h_massphi, 20, kTeal, 1., 1, 2);
  plot.StyleMe(h_pt_g,   20, kBlack, 1., 1, 2);
  plot.StyleMe(h_mass,   20, kBlack, 1., 1, 2);

  TH1D *h_etapi       = (TH1D*)h_pteta->Clone("h_etapi");
  TH1D *h_omegapi     = (TH1D*)h_ptomega->Clone("h_omegapi");
  TH1D *h_etappi      = (TH1D*)h_ptetap->Clone("h_etappi");
  
  TH1D *h_g_pih       = (TH1D*)h_pt_gpi->Clone("h_g_pih");
  TH1D *h_g_etah      = (TH1D*)h_pt_geta->Clone("h_g_etah");
  TH1D *h_g_omegah    = (TH1D*)h_pt_gomega->Clone("h_g_omegah");
  TH1D *h_g_etaph     = (TH1D*)h_pt_getap->Clone("h_g_etaph");
  TH1D *h_R_gpi       = (TH1D*)h_ptpi->Clone("h_R_gpi");
  h_R_gpi->Divide(h_pt_g);

  h_g_pih->Divide(h_pt_g);
  h_g_etah->Divide(h_pt_g);
  h_g_omegah->Divide(h_pt_g);
  h_g_etaph->Divide(h_pt_g);

  h_etapi->Divide(h_ptpi);
  h_omegapi->Divide(h_ptpi);
  h_etappi->Divide(h_ptpi);
  TCanvas *c1 = plot.Canvas ("c1",400,600,10,10,1);
  TH1D *pt1 = plot.Frame("pt1","p_{T} [GeV/c^{2}]","dN/dp_{T} [a.u.]",pt_low,pt_high*.999,1e-12,1.);
  pt1->Draw();
  h_ptpi->Draw("sameL Chist");
  h_pteta->Draw("sameL Chist");
  h_ptomega->Draw("sameL Chist");
  h_ptrho0->Draw("sameL Chist");
  h_ptetap->Draw("sameL Chist");
  h_ptphi->Draw("sameL Chist");

  TLegend *L1 = plot.Legend("m_{T} scaled spectra for" ,0.5,.59,.7,.95);
  L1->AddEntry(h_ptpi,"#pi^{0}","l");
  L1->AddEntry(h_pteta,"#eta","l");
  L1->AddEntry(h_ptrho0,"#rho^{0}","l");  
  L1->AddEntry(h_ptomega,"#omega","l");  
  L1->AddEntry(h_ptetap,"#eta'","l");  
  L1->AddEntry(h_ptphi,"#phi","l");  
  L1->Draw("same");

///////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c11 = plot.Canvas ("c11",400,600,410,10,1);
  TH1D *pt2 = plot.Frame("pt2","p_{T} [GeV/c^{2}]","dN/dp_{T} [a.u.]",pt_low,pt_high*.999,1e-12,1.);
  pt2->Draw();
  h_ptpi->Draw("sameL Chist");
  h_pt_gpi->Draw("same Chist" );
  h_pt_geta->Draw("same Chist");
  h_pt_gomega->Draw("same Chist");
  h_pt_getap->Draw("same Chist");

  TLegend *L11 = plot.Legend("#gamma from decays of" ,0.5,.69,.7,.95);
  L11->AddEntry(h_pt_gpi,"#pi^{0}","l");
  L11->AddEntry(h_pt_geta,"#eta","l");
  L11->AddEntry(h_pt_gomega,"#omega","l");  
  L11->AddEntry(h_pt_getap,"#eta'","l");  
  L11->Draw("same");
  plot.Reset();

///////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c2 = plot.Canvas ("c2",400,300,10,610);
  TH1D *ptr = plot.Frame("ptr","p_{T} [GeV/c^{2}]","hadron/#pi^{0}",pt_low,pt_high*.999,0.0,0.99);
  ptr->Draw();
  h_etapi->Draw("same Chist" );
  h_omegapi->Draw("same Chist" );
  h_etappi->Draw("same Chist" );

  plot.SetLegendColor(kRed);
  TLegend *L2a = plot.Legend("#eta",0.825,.62,.9,.67);
  L2a->Draw("same");
  plot.SetLegendColor(kGreen+2);
  TLegend *L2b = plot.Legend("#omega",0.875,.73,.9,.78);
  L2b->Draw("same");
  plot.SetLegendColor(kOrange+2);
  TLegend *L2c = plot.Legend("#eta'",0.85,.22,.9,.27);
  L2c->Draw("same");
  plot.Reset();

////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c21 = plot.Canvas ("c21",400,300,410,610,1);
  TH1D *ptr1 = plot.Frame("ptr1","p_{T} [GeV/c^{2}]","#gamma_{decay}/#gamma_{hadron}",pt_low,pt_high*.999,0.002,1.2);
  ptr1->Draw();
  h_g_pih->Draw("same Chist");
  h_g_etah->Draw("same Chist");
  h_g_omegah->Draw("same Chist");
  h_g_etaph->Draw("same Chist");

  plot.SetLegendColor(kBlue);
  TLegend *L21a = plot.Legend("#pi^{0}",0.85,.8,.9,.85);
  L21a->Draw("same");
  plot.SetLegendColor(kRed);
  TLegend *L21b = plot.Legend("#eta",0.825,.6,.9,.65);
  L21b->Draw("same");
  plot.SetLegendColor(kGreen+2);
  TLegend *L21c = plot.Legend("#omega",0.875,.52,.9,.57);
  L21c->Draw("same");
  plot.SetLegendColor(kOrange+2);
  TLegend *L21d = plot.Legend("#eta'",0.85,.32,.9,.37);
  L21d->Draw("same");
  plot.Reset();

////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c22= plot.Canvas ("c22",400,300,810,610);
  TH1D *ptr2 = plot.Frame("ptr2","p_{T} [GeV/c^{2}]","#pi^{0}/#gamma_{hadron}",pt_low,pt_high*.999,0.002,4.2);
  ptr2->Draw();
  h_R_gpi->Draw("same Chist");

  plot.SetLegendColor(kBlue);
  plot.Reset();

//////////////////////////////////////////////////////////////////////////////////////////
  TCanvas *c3 = plot.Canvas ("c3",600,600,810,10,1);
  TH1D *mass = plot.Frame("mass","mass [GeV/c^{2}]","dN/dm [a.u.]",0.,4.0,3e-12,3e-3);
  mass->Draw();
 h_masspi->Draw("same Chist");
 h_masseta->Draw("same Chist");
 h_massetap->Draw("same Chist");
 h_massomega->Draw("same Chist");
 h_massrho0->Draw("same Chist");
 h_massphi->Draw("same Chist");
 h_massjpsi->Draw("same Chist");
  h_masspsip->Draw("same Chist");

  h_mass->Draw("same Chist");

  TLegend *L3a = plot.Legend(" " ,0.7,.79,.9,.95);
  L3a->AddEntry(h_massomega,"#omega","l"); 
  L3a->AddEntry(h_massrho0,"#rho^{0}","l");
  L3a->AddEntry(h_massphi,"#phi","l");
  L3a->Draw("same"); 

  TLegend *L3 = plot.Legend("e^{+}e^{-} from decays of" ,0.5,.79,.7,.95);
  L3->AddEntry(h_masspi,"#pi^{0}","l");
  L3->AddEntry(h_masseta,"#eta","l");
  L3->AddEntry(h_massetap,"#eta'","l");  

  L3->Draw("same");
}
