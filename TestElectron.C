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


// usage: .x TestElectron.C  or  .x TestElectron.C(nevt,"file.root")
//        writes histograms to output/TestElectron.root, plot them with .x plotting/Plot_TestElectron.C
///////////////////////////////////////////////////////////////////////////////
void TestElectron(Int_t nevt = 1000000, TString OutputName = "output/TestElectron.root"){
//
  gSystem->mkdir(gSystem->GetDirName(OutputName));             // output file, opened first so that a wrong path shows up
  TFile *fout = new TFile(OutputName,"RECREATE");              // before the event loop
  if (fout->IsZombie()) return;
  gROOT->cd();
//
  TRandom3 MyRandy = TRandom3(0);                // Random Generator

  cout << endl;

  PHENIXDetector PHENIX;

  Particle electron("electron");
  Particle positron("positron");

  TLorentzVector eTrack, eEMCal; 
  TLorentzVector pTrack, pEMCal; 

  Double_t E1,E1nb,p1,pt1,phi1,eta1,ww1;
  Double_t E2,E2nb,p2,pt2,phi2,eta2,ww2;
  Double_t E1_true,E2_true,p1_true,p2_true;
  Int_t q1,q2;
  Double_t P1,P2;

  Double_t BE1=0, BE2=0;
   
  Double_t pt_min = 0.1;
  Double_t pt_max = 15.;
  Double_t pt_low = 0.0;
  Double_t pt_high = 15.;
  Double_t ptcut = 0.2;
  Int_t arm1, arm2; 

  Bool_t bp = false;
  Bool_t bm = false;

  Int_t is1,is2;
  Double_t y1,z1,y2,z2;
  Double_t sinT1,sinT2;
  Double_t phi_EMCal1, phi_EMCal2; 
  Bool_t isPbSc1 = false;
  Bool_t isPbSc2 = false;



// this is not the righ tdistribution, need to make an electron distribution
  TF1 *piHagedorn      = HagedornYield("piHagedorn", pi0Mass, pt_max, pt_min);


  TH1D *h_pt           = new TH1D("h_pt","pt",100,pt_low,pt_high);
  TH1D *h_ptreco       = new TH1D("h_ptreco","ptreco",100,pt_low,pt_high);
  TH1D *h_Ereco        = new TH1D("h_Ereco","Ereco",100,pt_low,pt_high);

  TH2D *h_butsyk           = new TH2D("h_butsyk","butsyk",100,-2*pi,2*pi,100,-6.0,6.0);
  TH2D *h_EoP              = new TH2D("h_EoP","EoP",250,pt_low,pt_max,250,0.4,1.6);
  TH2D *h_EoP_Ereso        = new TH2D("h_EoP_Ereso","EoP_E",250,pt_low,pt_max,250,0.4,1.6);
  TH2D *h_EoP_ptreso       = new TH2D("h_EoP_ptreso","EoP_p",250,pt_low,pt_max,250,0.4,1.6);
  TH2D *h_EoP_corr         = new TH2D("h_EoP_corr","EoP_corr",250,pt_low,pt_max,250,0.9,1.1);
  TH2D *h_EoP_brems        = new TH2D("h_EoP_brems","EoP_brems",250,pt_low,pt_max,250,0.0,1.5);
  

  for (int i=0; i<nevt; i++){                                     // event loop
  
    if(i%100000==0) cout << "event loop at " << i << endl;         // event counter printed 
/////////////////////////////////////////////// pi decays ////////////////////////////////////////////////
    bp = false;
    bm = false;

//    cout << endl;    

    electron.ResetP();
    electron.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi with flat distribution
    electron.SetWeight(piHagedorn->Eval(electron.Pt())/float(nevt));
    positron.ResetP();
    positron.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi with flat distribution
    positron.SetWeight(piHagedorn->Eval(positron.Pt())/float(nevt));

    h_pt->Fill(positron.Pt(),positron.Weight());
    h_pt->Fill(electron.Pt(),electron.Weight());
 
    q1 = electron.Charge();
    q2 = positron.Charge();
    p1_true = electron.P();
    E1_true = electron.E();
    p2_true = positron.P();
    E2_true = positron.E();

    PHENIX.CharacterizeTrack(electron, q1, electron.ID());
    arm1 = PHENIX.Arm();
    if (arm1 > 0) {          // monitor PEHNIX acceptance 
      bm = true;
      h_butsyk->Fill(electron.Phi(),q1/electron.Pt(),electron.Weight());  
      is1 = PHENIX.Sector(); 
      phi_EMCal1 = PHENIX.Phi_EMCal(); 
      y1 = PHENIX.SectorY();
      z1 = PHENIX.SectorZ();
      sinT1 = PHENIX.SectorSinT();
//
      eTrack = PHENIX.ReconstructTrack(electron, q1);
      eEMCal = PHENIX.ReconstructShower(electron, electron.ID()); 
      E1nb   = eEMCal.E();
      BE1  = BremsEnergyLoss(.05)*E1_true;
      electron.SetE(E1_true-BE1);
      eEMCal = PHENIX.ReconstructShower(electron, electron.ID()); 
      E1   = eEMCal.E();
      p1   = eTrack.P();
      pt1  = eTrack.Pt();
      phi1 = eTrack.Phi();
      eta1 = eTrack.Eta();
      P1 = p1;
    }

    PHENIX.CharacterizeTrack(positron, q2, positron.ID());
    arm2 = PHENIX.Arm();
    if (arm2 > 0) {          // monitor PEHNIX acceptance 
      bp = true;
      h_butsyk->Fill(positron.Phi(),q2/positron.Pt(),positron.Weight());                   //      for charged particles
//
      is2 = PHENIX.Sector(); 
      phi_EMCal2 = PHENIX.Phi_EMCal(); 
      y2 = PHENIX.SectorY();
      z2 = PHENIX.SectorZ();
      sinT2 = PHENIX.SectorSinT();
//
      pTrack = PHENIX.ReconstructTrack(positron, q2);
      pEMCal = PHENIX.ReconstructShower(positron, positron.ID()); 
      E2nb   = pEMCal.E();
      BE2  = BremsEnergyLoss(.05)*E2_true;
      positron.SetE(E2_true-BE2);
      pEMCal = PHENIX.ReconstructShower(positron, positron.ID()); 
      E2   = pEMCal.E();
      p2   = pTrack.P();
      pt2  = pTrack.Pt();
      phi2 = pTrack.Phi();
      eta2 = pTrack.Eta();
      P2   = p2;
    }
    
    isPbSc1 = false; 
    if (bm){
      if (i<10) { 
        cout << endl;
        cout << i << endl;
        cout << " --- energy of electron " << electron.E() << endl; 
        if (is1>0) {
           cout << " --- total Energy lost from bremsstrahlung " << BE1*electron.E() << endl;
        }
      }
      h_ptreco->Fill(pt1,electron.Weight());
      if (E1>0 && pt1>ptcut) {
        isPbSc1 = (is1 > 0 && is1 <7 );
        if (isPbSc1) {
          h_Ereco->Fill(E1,electron.Weight());
          float Ecorr = PHENIX.ShowerEnergyCorrection(electron.E(),sinT1)
                        /PHENIX.ShowerEnergyCorrection(electron.E(),y1,z1);
          float E = E1*Ecorr;
          P1 = E;
//          P1 = PHENIX.ElectronMomentum(E,p1);
          h_EoP->Fill(P1,E/p1,electron.Weight());
//
          h_EoP_Ereso->Fill(P1,E1nb/p1_true,electron.Weight());
          h_EoP_ptreso->Fill(P1,E1_true/p1,electron.Weight());
          h_EoP_corr->Fill(P1,Ecorr,electron.Weight());
          h_EoP_brems->Fill(P1,E1/p1_true,electron.Weight());
         }
      }
    }
  
    isPbSc2 = false; 
    if (bp) {
      h_ptreco->Fill(pt2,positron.Weight());
      if (E2>0 && pt2>ptcut) {
        isPbSc2 = (is2 > 0 && is2 <7 );
        if (isPbSc2) {
          h_Ereco->Fill(E2,positron.Weight());
          float Ecorr = PHENIX.ShowerEnergyCorrection(positron.E(),sinT2)
                        /PHENIX.ShowerEnergyCorrection(positron.E(),y2,z2);
          float E = E2*Ecorr;
          P2 = E;
//          P2 = PHENIX.ElectronMomentum(E,p2);
          h_EoP->Fill(P2,E/p2,positron.Weight());
//
          h_EoP_Ereso->Fill(P2,E2nb/p2_true,positron.Weight());
          h_EoP_ptreso->Fill(P2,E2_true/p2,positron.Weight());
          h_EoP_corr->Fill(P2,Ecorr,positron.Weight());
          h_EoP_brems->Fill(P2,E2/p2_true,positron.Weight());
         }
      }
    }
  }

// write histograms, plotted by plotting/Plot_TestElectron.C
  fout->cd();
  h_pt->Write();
  h_ptreco->Write();
  h_Ereco->Write();
  h_butsyk->Write();
  h_EoP->Write();
  h_EoP_Ereso->Write();
  h_EoP_ptreso->Write();
  h_EoP_corr->Write();
  h_EoP_brems->Write();
  fout->Close();
  cout << "histograms written to " << OutputName << endl;
}
