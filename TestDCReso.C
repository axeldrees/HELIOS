#include <iostream>
#include <string>
#include <sstream>
#include <stdio.h>
// 
#include <TRandom3.h>
#include <TFile.h>
#include <TSystem.h>
#include <TH1.h>
#include <TLorentzVector.h>

#include "HELIOSLibrary/HELIOSLibrary.h"

using namespace std;

// usage: .x TestDCReso.C  or  .x TestDCReso.C(nevt,"file.root")
//        writes histograms to output/TestDCReso.root, plot them with .x plotting/Plot_TestDCReso.C
///////////////////////////////////////////////////////////////////////////////
void TestDCReso(Int_t nevt = 1000000, TString OutputName = "output/TestDCReso.root"){
//
  gSystem->mkdir(gSystem->GetDirName(OutputName));             // output file, opened first so that a wrong path shows up
  TFile *fout = new TFile(OutputName,"RECREATE");              // before the event loop
  if (fout->IsZombie()) return;
  gROOT->cd();
//
  TRandom3 MyRandy = TRandom3(0);                // Random Generator

  cout << endl;

  PHENIXDetector PHENIX;

  Particle pip("pi+");
  Particle pim("pi-");

  TLorentzVector Reco1, Reco2;

  Double_t pt1,phi1,eta1,ww1;
  Double_t pt2,phi2,eta2,ww2;
  Int_t q1,q2;
   
  Double_t pt_min = 0.1;
  Double_t pt_max = 20.;
  Double_t pt_low = 0.1;
  Double_t pt_high = 15.;
  Double_t ptcut = 0.2;

  Bool_t bp = false;
  Bool_t bm = false;


  TF1 *piHagedorn      = Hagedorn("piHagedorn", piMass, pt_max, pt_min);

  TH1D *h_ptpi             = new TH1D("h_ptpi","pt",100,pt_low,pt_high);
  TH1D *h_ptpireco         = new TH1D("h_ptpireco","ptreco",100,pt_low,pt_high);

  TH2D *h_butsyk           = new TH2D("h_butsyk","butsyk",100,-2*pi,2*pi,100,-6.0,6.0);
  TH2D *h_areso            = new TH2D("h_areso","areso",250,-6.,6.0,250,-6.0,6.0);
  TH2D *h_ptreso            = new TH2D("h_ptreso","ptreso",250,pt_low,pt_max,250,pt_low,2*pt_max);
  TH2D *h_ptreso2           = new TH2D("h_ptreso2","ptreso2",250,pt_low,pt_max,250,-0.3,.3);
  TH2D *h_phireso           = new TH2D("h_phireso","phireso",250,pt_low,pt_max,250,-0.1,.1);
  TH2D *h_etareso           = new TH2D("h_etareso","etareso",250,pt_low,pt_max,250,-0.1,.1);
  

  for (int i=0; i<nevt; i++){                                     // event loop
    if(i%100000==0) cout << "event loop at " << i << endl;         // event counter printed 
/////////////////////////////////////////////// pi decays ////////////////////////////////////////////////
    bp = false;
    bm = false;

    pip.ResetP();
    pip.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi with flat distribution
    pip.SetWeight(piHagedorn->Eval(pip.Pt())/float(nevt));
    pim.ResetP();
    pim.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi with flat distribution
    pim.SetWeight(piHagedorn->Eval(pim.Pt())/float(nevt));

    if (i<10) cout << " PHENIX Acceptance " << PHENIX.InAcceptance(pip,pip.Charge()) << " " << pip.Phi() << endl;
    h_ptpi->Fill(pip.Pt(),pip.Weight());
    h_ptpi->Fill(pim.Pt(),pim.Weight());
 
    
    if (PHENIX.InAcceptance(pip,pip.Charge())>0) {                                // monitor PEHNIX acceptance 
              bp = true;
              h_butsyk->Fill(pip.Phi(),1./pip.Pt(),pip.Weight());                   //      for charged particles
    }

    if (PHENIX.InAcceptance(pim,pim.Charge())>0) {                                // monitor PEHNIX acceptance 
              bm = true;
              h_butsyk->Fill(pim.Phi(),-1./pim.Pt(),pim.Weight());                   //      for charged particles
    }

    if (i<50) cout << pip.Pt() << "  " << pt1 << endl;

   
    if (bp){
      q1 = pip.Charge();
      PHENIX.CharacterizeTrack(pip,pip.Charge(),pipID);
      Reco1 = PHENIX.ReconstructTrack(pip, pip.Charge());
      if (i<100) { 
        cout << endl;
        cout << pip.ID() << endl;
        pip.Print();
        Reco1.Print();
      }
      pt1 = Reco1.Pt();
      phi1 = Reco1.Phi();
      eta1 = Reco1.Eta();
      h_ptpireco->Fill(pt1,pip.Weight());
      h_areso->Fill(1./pip.Pt(),1./pt1);
      h_ptreso->Fill(pip.Pt(),pt1);
      h_ptreso2->Fill(pip.Pt(),(pt1-pip.Pt())/pip.Pt(),pip.Weight());
      h_phireso->Fill(pip.Pt(),(phi1-pip.Phi()),pip.Weight());
      h_etareso->Fill(pip.Pt(),(eta1-pip.Eta()),pip.Weight());

      // if (abs(phi1-pip.Phi())>0.2){
      //   cout << pip.Pt() << "   " << pip.Phi() << "   " << phi1 
      //   << " PHENIX Acceptance " << PHENIX.InAcceptance(pip,pip.Charge()) << endl; 
      // }
    }
    if (bm) {
      q2 = pim.Charge();
      PHENIX.CharacterizeTrack(pim,pim.Charge(), pimID);
      Reco2 = PHENIX.ReconstructTrack(pim, pim.Charge());
      pt2 = Reco2.Pt();
      phi2 = Reco2.Phi();
      eta2 = Reco2.Eta();
      h_areso->Fill(pim.Charge()/pim.Pt(),-1./pt2);
      h_ptreso->Fill(pim.Pt(),pt2);
      h_ptreso2->Fill(pim.Pt(),(pt2-pim.Pt())/pim.Pt(),pim.Weight());
      h_ptpireco->Fill(pt2,pim.Weight());
      h_phireso->Fill(pim.Pt(),(phi2-pim.Phi()),pim.Weight());
      h_etareso->Fill(pim.Pt(),(eta2-pim.Eta()),pim.Weight());
    }
  }

// write histograms, plotted by plotting/Plot_TestDCReso.C
  fout->cd();
  h_ptpi->Write();
  h_ptpireco->Write();
  h_butsyk->Write();
  h_areso->Write();
  h_ptreso->Write();
  h_ptreso2->Write();
  h_phireso->Write();
  h_etareso->Write();
  fout->Close();
  cout << "histograms written to " << OutputName << endl;
}
