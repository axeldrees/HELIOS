// calculates and plots the conditional acceptance <ef> from efFastSim.C
//
// usage: .x plotting/Plot_efFastSim.C  or  .x plotting/Plot_efFastSim.C("file.root")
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
void Plot_efFastSim(TString InputName = "output/efFastSim.root"){
//
  TFile *fin = TFile::Open(InputName);
  if (!fin || fin->IsZombie()) { cout << "run efFastSim.C first, no file " << InputName << endl; return; }
  TH1::AddDirectory(kFALSE);                                  // histograms stay in memory after file is closed

  TH1D *h_ptpi0_t          = (TH1D*)fin->Get("h_ptpi0t");
  TH1D *h_ptpi0            = (TH1D*)fin->Get("h_ptpi0");
  TH1D *h_ptpi02           = (TH1D*)fin->Get("h_ptpi02");
  TH1D *h_ptg              = (TH1D*)fin->Get("h_ptg");
  TH1D *h_pte              = (TH1D*)fin->Get("h_pte");
  TH1D *h_Nincl_t          = (TH1D*)fin->Get("h_Nincl_t");
  TH1D *h_Nincl            = (TH1D*)fin->Get("h_Nincl");
  TH1D *h_Nincl2           = (TH1D*)fin->Get("h_Nincl2");
  TH1D *h_Ntag_ideal       = (TH1D*)fin->Get("h_Ntag_ideal");
  TH1D *h_Ntag_fiducial    = (TH1D*)fin->Get("h_Ntag_fiducial");
  TH1D *h_Ntag_deadarea    = (TH1D*)fin->Get("h_Ntag_deadarea");
  TH1D *h_Ntag_VTXconv     = (TH1D*)fin->Get("h_Ntag_VTXconv");
  TH1D *h_Ntag_300         = (TH1D*)fin->Get("h_Ntag_300");
  TH1D *h_Ntag_400         = (TH1D*)fin->Get("h_Ntag_400");
  TH1D *h_Ntag_500         = (TH1D*)fin->Get("h_Ntag_500");
  TH1D *h_Ntag_600         = (TH1D*)fin->Get("h_Ntag_600");
  TH1D *h_Ntag_300_d       = (TH1D*)fin->Get("h_Ntag_300_d");
  TH1D *h_Ntag_400_d       = (TH1D*)fin->Get("h_Ntag_400_d");
  TH1D *h_Ntag_500_d       = (TH1D*)fin->Get("h_Ntag_500_d");
  TH1D *h_Ntag_600_d       = (TH1D*)fin->Get("h_Ntag_600_d");
  TH1D *h_Ntag_300_u       = (TH1D*)fin->Get("h_Ntag_300_u");
  TH1D *h_Ntag_400_u       = (TH1D*)fin->Get("h_Ntag_400_u");
  TH1D *h_Ntag_500_u       = (TH1D*)fin->Get("h_Ntag_500_u");
  TH1D *h_Ntag_600_u       = (TH1D*)fin->Get("h_Ntag_600_u");
  TH1D *h_Ntag_300_rd      = (TH1D*)fin->Get("h_Ntag_300_rd");
  TH1D *h_Ntag_400_rd      = (TH1D*)fin->Get("h_Ntag_400_rd");
  TH1D *h_Ntag_500_rd      = (TH1D*)fin->Get("h_Ntag_500_rd");
  TH1D *h_Ntag_600_rd      = (TH1D*)fin->Get("h_Ntag_600_rd");
  TH1D *h_Ntag_300_ru      = (TH1D*)fin->Get("h_Ntag_300_ru");
  TH1D *h_Ntag_400_ru      = (TH1D*)fin->Get("h_Ntag_400_ru");
  TH1D *h_Ntag_500_ru      = (TH1D*)fin->Get("h_Ntag_500_ru");
  TH1D *h_Ntag_600_ru      = (TH1D*)fin->Get("h_Ntag_600_ru");
  TH1D *h_Ntag_300_nld     = (TH1D*)fin->Get("h_Ntag_300_nld");
  TH1D *h_Ntag_400_nld     = (TH1D*)fin->Get("h_Ntag_400_nld");
  TH1D *h_Ntag_500_nld     = (TH1D*)fin->Get("h_Ntag_500_nld");
  TH1D *h_Ntag_600_nld     = (TH1D*)fin->Get("h_Ntag_600_nld");
  TH1D *h_Ntag_300_nlu     = (TH1D*)fin->Get("h_Ntag_300_nlu");
  TH1D *h_Ntag_400_nlu     = (TH1D*)fin->Get("h_Ntag_400_nlu");
  TH1D *h_Ntag_500_nlu     = (TH1D*)fin->Get("h_Ntag_500_nlu");
  TH1D *h_Ntag_600_nlu     = (TH1D*)fin->Get("h_Ntag_600_nlu");
  TH1D *h_Ntag_300_pt      = (TH1D*)fin->Get("h_Ntag_300_pt");
  TH1D *h_Ntag_400_pt      = (TH1D*)fin->Get("h_Ntag_400_pt");
  TH1D *h_Ntag_500_pt      = (TH1D*)fin->Get("h_Ntag_500_pt");
  TH1D *h_Ntag_600_pt      = (TH1D*)fin->Get("h_Ntag_600_pt");
  fin->Close();
  TH1::AddDirectory(kTRUE);
  gROOT->cd();

  Double_t pt_low  = 0.;                                     // range of plots
  Double_t pt_high = 10.8;

  MyPlot plot;

  plot.StyleMe(h_ptpi0,   20, kBlue, 1., 1, 2);
  plot.StyleMe(h_ptpi02,   20, kRed, 1., 2, 2);
  plot.StyleMe(h_ptg  , 20, kTeal, 1., 1, 2);
  plot.StyleMe(h_pte  , 20, kOrange+2, 1., 1, 2);
  plot.StyleMe(h_Nincl_t , 20, kGray+2, 1., 2, 2);
  plot.StyleMe(h_Nincl , 20, kBlack, 1., 1., 2);
  plot.StyleMe(h_Ntag_ideal, 20, kBlack, 1., 1., 2);
  plot.StyleMe(h_Ntag_fiducial, 20, kBlue, 1., 1., 2);
  plot.StyleMe(h_Ntag_deadarea, 20, kGreen+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_VTXconv, 20, kRed, 1., 1., 2);
  plot.StyleMe(h_Ntag_300, 20, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400, 20, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500, 20, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600, 20, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_pt, 21, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_pt, 21, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_pt, 21, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_pt, 21, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_d, 24, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_d, 24, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_d, 24, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_d, 24, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_u, 24, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_u, 24, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_u, 24, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_u, 24, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_rd, 25, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_rd, 25, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_rd, 25, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_rd, 25, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_ru, 25, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_ru, 25, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_ru, 25, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_ru, 25, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_nld, 33, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_nld, 33, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_nld, 33, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_nld, 33, kMagenta+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_300_nlu, 33, kTeal-1, 1., 1., 2);
  plot.StyleMe(h_Ntag_400_nlu, 33, kOrange+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_500_nlu, 33, kAzure+1, 1., 1., 2);
  plot.StyleMe(h_Ntag_600_nlu, 33, kMagenta+1, 1., 1., 2);

  TH1D *h_ef_nincl  = (TH1D*) h_Nincl_t->Clone("h_ef_nincl");
  plot.RatioBinomial(h_ef_nincl,h_Nincl,h_ef_nincl);
 
  TH1D *h_ef_ideal  = (TH1D*) h_Ntag_ideal->Clone("h_ef_ideal");
  plot.RatioBinomial(h_ef_ideal, h_Nincl, h_ef_ideal);
  TH1D *h_ef_fiducial  = (TH1D*) h_Ntag_fiducial->Clone("h_ef_fiducial");
  plot.RatioBinomial(h_ef_fiducial, h_Nincl, h_ef_fiducial);
  TH1D *h_ef_deadarea  = (TH1D*) h_Ntag_deadarea->Clone("h_ef_deadarea");
  plot.RatioBinomial(h_ef_deadarea, h_Nincl, h_ef_deadarea);
  TH1D *h_ef_VTXconv  = (TH1D*) h_Ntag_VTXconv->Clone("h_ef_VTXconv");
  plot.RatioBinomial(h_ef_VTXconv, h_Nincl, h_ef_VTXconv);
  TH1D *h_ef_300  = (TH1D*) h_Ntag_300->Clone("h_ef_300");
  plot.RatioBinomial(h_Ntag_300, h_Nincl, h_ef_300);
  TH1D *h_ef_400  = (TH1D*) h_Ntag_400->Clone("h_ef_400");
  plot.RatioBinomial(h_ef_400, h_Nincl, h_ef_400);
  TH1D *h_ef_500  = (TH1D*) h_Ntag_500->Clone("h_ef_500");
  plot.RatioBinomial(h_ef_500, h_Nincl, h_ef_500);
  TH1D *h_ef_600  = (TH1D*) h_Ntag_600->Clone("h_ef_600");
  plot.RatioBinomial(h_ef_600, h_Nincl, h_ef_600);

cout<< "------------------------------------------------------" << endl;
// different pt distribution
  TH1D *h_ef_300_pt = (TH1D*) h_Ntag_300_pt->Clone("h_ef_300_pt");
  plot.RatioBinomial(h_Ntag_300_pt, h_Nincl2, h_ef_300_pt);
  TH1D *h_ef_400_pt = (TH1D*) h_Ntag_400_pt->Clone("h_ef_400_pt");
  plot.RatioBinomial(h_Ntag_400_pt, h_Nincl2, h_ef_400_pt);
  TH1D *h_ef_500_pt = (TH1D*) h_Ntag_500_pt->Clone("h_ef_500_pt");
  plot.RatioBinomial(h_Ntag_500_pt, h_Nincl2, h_ef_500_pt);
  TH1D *h_ef_600_pt  = (TH1D*) h_Ntag_600_pt->Clone("h_ef_600_pt");
  plot.RatioBinomial(h_Ntag_600_pt, h_Nincl2, h_ef_600_pt);

  TH1D *R_300_pt  = (TH1D*) h_Ntag_300_pt->Clone("R_300_pt");
  plot.RatioBinomial(h_ef_300_pt, h_ef_300, R_300_pt);
  TH1D *R_400_pt  = (TH1D*) h_Ntag_400_pt->Clone("R_400_pt");
  plot.RatioBinomial(h_ef_400_pt, h_ef_400, R_400_pt);
  TH1D *R_500_pt  = (TH1D*) h_Ntag_500_pt->Clone("R_500_pt");
  plot.RatioBinomial(h_ef_500_pt, h_ef_500, R_500_pt);
  TH1D *R_600_pt  = (TH1D*) h_Ntag_600_pt->Clone("R_600_pt");
  plot.RatioBinomial(h_ef_600_pt, h_ef_600, R_600_pt);
cout<< "------------------------------------------------------" << endl;

// systematics of energy scale
  TH1D *R_300_d  = (TH1D*) h_Ntag_300_d->Clone("R_300_d");
  plot.RatioBinomial(h_Ntag_300_d, h_Ntag_300, R_300_d);
  TH1D *R_400_d  = (TH1D*) h_Ntag_400_d->Clone("R_400_d");
  plot.RatioBinomial(h_Ntag_400_d, h_Ntag_400, R_400_d);
  TH1D *R_500_d  = (TH1D*) h_Ntag_500_d->Clone("R_500_d");
  plot.RatioBinomial(h_Ntag_500_d, h_Ntag_500, R_500_d);
  TH1D *R_600_d  = (TH1D*) h_Ntag_600_d->Clone("R_600_d");
  plot.RatioBinomial(h_Ntag_600_d, h_Ntag_600, R_600_d);
  TH1D *R_300_u  = (TH1D*) h_Ntag_300_u->Clone("R_300_u");
  plot.RatioBinomial(h_Ntag_300_u, h_Ntag_300, R_300_u);
  TH1D *R_400_u  = (TH1D*) h_Ntag_400_u->Clone("R_400_u");
  plot.RatioBinomial(h_Ntag_400_u, h_Ntag_400, R_400_u);
  TH1D *R_500_u  = (TH1D*) h_Ntag_500_u->Clone("R_500_u");
  plot.RatioBinomial(h_Ntag_500_u, h_Ntag_500, R_500_u);
  TH1D *R_600_u  = (TH1D*) h_Ntag_600_u->Clone("R_600_u");
  plot.RatioBinomial(h_Ntag_600_u, h_Ntag_600, R_600_u);

// systematics of energy resolution 
  TH1D *R_300_rd  = (TH1D*) h_Ntag_300_rd->Clone("R_300_rd");
  plot.RatioBinomial(h_Ntag_300_rd, h_Ntag_300, R_300_rd);
  TH1D *R_400_rd  = (TH1D*) h_Ntag_400_rd->Clone("R_400_rd");
  plot.RatioBinomial(h_Ntag_400_rd, h_Ntag_400, R_400_rd);
  TH1D *R_500_rd  = (TH1D*) h_Ntag_500_rd->Clone("R_500_rd");
  plot.RatioBinomial(h_Ntag_500_rd, h_Ntag_500, R_500_rd);
  TH1D *R_600_rd  = (TH1D*) h_Ntag_600_rd->Clone("R_600_rd");
  plot.RatioBinomial(h_Ntag_600_rd, h_Ntag_600, R_600_rd);
  TH1D *R_300_ru  = (TH1D*) h_Ntag_300_ru->Clone("R_300_ru");
  plot.RatioBinomial(h_Ntag_300_ru, h_Ntag_300, R_300_ru);
  TH1D *R_400_ru  = (TH1D*) h_Ntag_400_ru->Clone("R_400_ru");
  plot.RatioBinomial(h_Ntag_400_ru, h_Ntag_400, R_400_ru);
  TH1D *R_500_ru  = (TH1D*) h_Ntag_500_ru->Clone("R_500_ru");
  plot.RatioBinomial(h_Ntag_500_ru, h_Ntag_500, R_500_ru);
  TH1D *R_600_ru  = (TH1D*) h_Ntag_600_ru->Clone("R_600_ru");
  plot.RatioBinomial(h_Ntag_600_ru, h_Ntag_600, R_600_ru);

// systematics of possible nonlinearity 
  TH1D *R_300_nld  = (TH1D*) h_Ntag_300_nld->Clone("R_300_nld");
  plot.RatioBinomial(h_Ntag_300_nld, h_Ntag_300, R_300_nld);
  TH1D *R_400_nld  = (TH1D*) h_Ntag_400_nld->Clone("R_400_nld");
  plot.RatioBinomial(h_Ntag_400_nld, h_Ntag_400, R_400_nld);
  TH1D *R_500_nld  = (TH1D*) h_Ntag_500_nld->Clone("R_500_nld");
  plot.RatioBinomial(h_Ntag_500_nld, h_Ntag_500, R_500_nld);
  TH1D *R_600_nld  = (TH1D*) h_Ntag_600_nld->Clone("R_600_nld");
  plot.RatioBinomial(h_Ntag_600_nld, h_Ntag_600, R_600_nld);
  TH1D *R_300_nlu  = (TH1D*) h_Ntag_300_nlu->Clone("R_300_nlu");
  plot.RatioBinomial(h_Ntag_300_nlu, h_Ntag_300, R_300_nlu);
  TH1D *R_400_nlu  = (TH1D*) h_Ntag_400_nlu->Clone("R_400_nlu");
  plot.RatioBinomial(h_Ntag_400_nlu, h_Ntag_400, R_400_nlu);
  TH1D *R_500_nlu  = (TH1D*) h_Ntag_500_nlu->Clone("R_500_nlu");
  plot.RatioBinomial(h_Ntag_500_nlu, h_Ntag_500, R_500_nlu);
  TH1D *R_600_nlu  = (TH1D*) h_Ntag_600_nlu->Clone("R_600_nlu");
  plot.RatioBinomial(h_Ntag_600_nlu, h_Ntag_600, R_600_nlu);

//  plot results

  pt_low = 0;
// simulated pi0, gamma, and electron sectra
  TCanvas *c1 = plot.Canvas ("c1",400,500,10,10,1,0);
  TH1D *frame1 = plot.Frame("frame1","p_{T} [GeV/c]","counts/#pi^{0}",pt_low,pt_high*.999,1e-12,1.);
  frame1->Draw();
//  h_ptpi0_t->Draw("sameL Chist");
  h_ptpi0->Draw("sameL Chist");
  h_ptpi02->Draw("sameL Chist");
  h_ptg->Draw("sameL Chist");
  h_pte->Draw("sameL Chist");

  TLegend *L1 = plot.Legend("#pi^{0} decay simulation ",0.4,0.75,0.88,0.95,1.);
  L1->AddEntry(h_ptpi0,"parent #pi^{0}","l");
  L1->AddEntry(h_ptg,  "decay #gamma " ,"l");
  L1->AddEntry(h_pte,  "conversion electrons","l");
  L1->Draw("same");

// various Nincl and Ntag
  TCanvas *c2 = plot.Canvas ("c2",400,500,410,10,1,0);
  TH1D *frame2 = plot.Frame("frame2","p_{T} [GeV/c]","counts/#pi^{0}",pt_low,pt_high*.999,1e-11,1e-3);
  frame2->Draw();
  h_Nincl_t->Draw("sameL Chist");
  h_Nincl->Draw("sameL Chist");
  h_Ntag_ideal->Draw("sameL Chist");
  h_Ntag_fiducial->Draw("sameL Chist");
  h_Ntag_deadarea->Draw("sameL Chist");
  h_Ntag_VTXconv->Draw("sameL Chist");

  TLegend *L2 = plot.Legend(" ",0.4,0.75,0.88,0.95,1.);
  L2->AddEntry(h_Nincl_t,"N_{incl} true momentum","l");
  L2->AddEntry(h_Nincl,  "N_{incl}" ,"p");
  L2->Draw("same");

  pt_high = 6.;
// <ef>
  TCanvas *c3 = plot.Canvas ("c3",700,450,810,10);
  TH1D *frame3 = plot.Frame("frame3","p_{T} [GeV/c]","<#varepsilonf>",pt_low,pt_high*.999,0.,1.099);
  frame3->Draw();
  h_ef_nincl->Draw("sameP");
  h_ef_ideal->Draw("sameP");
  h_ef_fiducial->Draw("sameP");
  h_ef_deadarea->Draw("sameP");
  h_ef_VTXconv->Draw("sameP");

  TLegend *L3a = plot.Legend("",0.12,.75,.42,.86);
  L3a->AddEntry(h_ef_nincl,"N_{incl} true/reco","p");
  L3a->Draw("same");
  TLegend *L3 = plot.Legend("Conditional Acceptace for #pi^{0} #rightarrow #gamma#gamma",0.52,.18,.95,.46);
  L3->AddEntry(h_ef_ideal,"ideal PHENIX acceptance","p");
  L3->AddEntry(h_ef_fiducial,"+ fiducial cut","p");
  L3->AddEntry(h_ef_deadarea,"+ dead area","p");
  L3->AddEntry(h_ef_VTXconv,"+ VTX conversion loss","p");
  L3->Draw("same");

// <ef>
  TCanvas *c4 = plot.Canvas ("c4",700,450,810,460);
  TH1D *frame4 = plot.Frame("frame4","p_{T} [GeV/c]","<#varepsilonf>",pt_low,pt_high*.999,0.,0.599);
  frame4->Draw();
  h_ef_300->Draw("sameP");
  h_ef_400->Draw("sameP");
  h_ef_500->Draw("sameP");
  h_ef_600->Draw("sameP");
  h_ef_300_pt->Draw("sameP");
  h_ef_400_pt->Draw("sameP");
  h_ef_500_pt->Draw("sameP");
  h_ef_600_pt->Draw("sameP");

  TLegend *L4 = plot.Legend("Conditional Acceptace for #pi^{0} #rightarrow #gamma#gamma with E_{cut}",0.2,.67,.6,.95);
  L4->AddEntry(h_ef_300,"300 MeV","p");
  L4->AddEntry(h_ef_400,"400 MeV","p");
  L4->AddEntry(h_ef_500,"500 MeV","p");
  L4->AddEntry(h_ef_600,"600 MeV","p");
  L4->Draw("same");

  TCanvas *c5 = plot.Canvas ("c5",700,450,110,460);
  TH1D *frame5 = plot.Frame("frame5","pt [GeV/c]","#sigma_{<#varepsilonf>}",0.,4.99*.999,0.901,1.099);
  frame5->Draw();

  R_300_d->Draw("sameP");
  R_400_d->Draw("sameP");
  R_500_d->Draw("sameP");
  R_600_d->Draw("sameP");
  R_300_u->Draw("sameP");
  R_400_u->Draw("sameP");
  R_500_u->Draw("sameP");
  R_600_u->Draw("sameP");

  TLegend *L5 = plot.Legend("#pm 2% energy scale",0.7,.67,.9,.95);
  L5->AddEntry(R_300_d,"300 MeV","p");
  L5->AddEntry(R_400_d,"400 MeV","p");
  L5->AddEntry(R_500_d,"500 MeV","p");
  L5->AddEntry(R_600_d,"600 MeV","p");
  L5->Draw("same");

 
  TCanvas *c6 = plot.Canvas ("c6",700,450,110,10);
  TH1D *frame6 = plot.Frame("frame6","pt [GeV/c]","#sigma_{<#varepsilonf>}",0.,4.99*.999,0.96,1.0399);
  frame6->Draw();

  R_300_rd->Draw("sameP");
  R_400_rd->Draw("sameP");
  R_500_rd->Draw("sameP");
  R_600_rd->Draw("sameP");
  R_300_ru->Draw("sameP");
  R_400_ru->Draw("sameP");
  R_500_ru->Draw("sameP");
  R_600_ru->Draw("sameP");

  TLegend *L6 = plot.Legend("#pm 10% energy resolution",0.7,.67,.9,.95);
  L6->AddEntry(R_300_rd,"300 MeV","p");
  L6->AddEntry(R_400_rd,"400 MeV","p");
  L6->AddEntry(R_500_rd,"500 MeV","p");
  L6->AddEntry(R_600_rd,"600 MeV","p");
  L6->Draw("same");

  TCanvas *c7 = plot.Canvas ("c7",700,450,360,10);
  TH1D *frame7 = plot.Frame("frame7","pt [GeV/c]","#sigma_{<#varepsilonf>}",0.,4.99*.999,0.9,1.1);
  frame7->Draw();

  R_300_nld->Draw("sameP");
  R_400_nld->Draw("sameP");
  R_500_nld->Draw("sameP");
  R_600_nld->Draw("sameP");
  R_300_nlu->Draw("sameP");
  R_400_nlu->Draw("sameP");
  R_500_nlu->Draw("sameP");
  R_600_nlu->Draw("sameP");

  TLegend *L7 = plot.Legend("using non linearity correction",0.6,.67,.9,.95);
  L7->AddEntry(R_300_nld,"300 MeV","p");
  L7->AddEntry(R_400_nld,"400 MeV","p");
  L7->AddEntry(R_500_nld,"500 MeV","p");
  L7->AddEntry(R_600_nld,"600 MeV","p");
  L7->Draw("same");

  TCanvas *c8 = plot.Canvas ("c8",700,450,360,460);
  TH1D *frame8 = plot.Frame("frame8","pt [GeV/c]","#sigma_{<#varepsilonf>}",0.,4.99*.999,0.8,1.2);
  frame8->Draw();

  R_300_pt->Draw("sameP");
  R_400_pt->Draw("sameP");
  R_500_pt->Draw("sameP");
  R_600_pt->Draw("sameP");

  TLegend *L8 = plot.Legend("using differnt pt weights",0.7,.67,.9,.95);
  L8->AddEntry(R_300_pt,"300 MeV","p");
  L8->AddEntry(R_400_pt,"400 MeV","p");
  L8->AddEntry(R_500_pt,"500 MeV","p");
  L8->AddEntry(R_600_pt,"600 MeV","p");
  L8->Draw("same");
}
