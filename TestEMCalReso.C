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

// usage: .x TestEMCalReso.C  or  .x TestEMCalReso.C(nevt,"file.root")
//        writes histograms to output/TestEMCalReso.root, plot them with .x plotting/Plot_TestEMCalReso.C
///////////////////////////////////////////////////////////////////////////////
void TestEMCalReso(Int_t nevt = 10000000, TString OutputName = "output/TestEMCalReso.root"){
//
  gSystem->mkdir(gSystem->GetDirName(OutputName));             // output file, opened first so that a wrong path shows up
  TFile *fout = new TFile(OutputName,"RECREATE");              // before the event loop
  if (fout->IsZombie()) return;
  gROOT->cd();
//
  TRandom3 MyRandy = TRandom3(0);                // Random Generator

  cout << endl;

  PHENIXDetector PHENIX;
  Particle pi0("pi0");

  TLorentzVector gamma1, gamma2; 
  TLorentzVector Reco0, Reco1, Reco2;

  Double_t pt0,phi0,eta0,ww0;
  Double_t pt1,phi1,eta1,ww1;
  Double_t pt2,phi2,eta2,ww2;
  Int_t q1,q2;
  Int_t is1,is2;
  double y,z;
   
  Double_t pt_min = 0.1;
  Double_t pt_max = 20.;
  Double_t pt_low = 0.1;
  Double_t pt_high = 15.;
  Double_t AssyCut = 0.2;                      // Assymetry cut for calibration
  Double_t Ecut = 0.05;

  Bool_t g1 = false;
  Bool_t g2 = false;
  Bool_t isPbGl1 = false;
  Bool_t isPbGl2 = false;

  Int_t ndecay; 
  Double_t ww;

//  TF1 *piHagedorn      = Hagedorn("piHagedorn", pi0Mass, pt_max, pt_min);
  TF1 *piHagedornRE    = HagedornYield("piHagedornRE", pi0Mass, pt_max, pt_min, 58, 0.661, 0.015, 0.745, -9.167);
// ppg088
  TF1 *piHagedorn     = HagedornYield("piHagedorn", pi0Mass, pt_max, pt_min, 377., 0.356, 0.068, 0.7, -8.25);

  TH1D *h_ptpi             = new TH1D("h_ptpi0","pt",100,pt_low,pt_high);
  TH1D *h_ptpireco         = new TH1D("h_ptpireco","ptreco",100,pt_low,pt_high);
  TH2D *h_butsyk           = new TH2D("h_butsyk","butsyk",100,-2*pi,2*pi,100,-6.0,6.0);
  TH2D *h_Ereso            = new TH2D("h_Ereso","Ereso",150,pt_low,pt_max,250,-.3,.3);
  TH2D *h_piMass           = new TH2D("h_piMass","piMass",150,pt_low,pt_max,250,0.12,1.3);
  TH2D *h_piMassPos        = new TH2D("h_piMassPos","piMassPos",150,pt_low,pt_max,250,0.,1.3);
  TH2D *h_Ereso1           = new TH2D("h_Ereso1","Ereso1",150,pt_low,pt_max,250,-.3,.3);
  TH2D *h_piMass1          = new TH2D("h_piMass1","piMass1",150,pt_low,pt_max,250,0.,1.3);
  TH2D *h_piMassPos1       = new TH2D("h_piMassPos1","piMassPos1",150,pt_low,pt_max,250,0.,1.3);




  for (int i=0; i<nevt; i++){                                     // event loop
    if(i%100000==0) cout << "event loop at " << i << endl;         // event counter printed 
/////////////////////////////////////////////// pi decays ////////////////////////////////////////////////
    g1 = false;
    g2 = false;

    pi0.ResetP();
    if  (i < nevt) {
      pi0.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi with flat distribution
      pi0.SetWeight(piHagedorn->Eval(pi0.Pt())/float(nevt)*pi0.Pt());
    } 
    if (PHENIX.InAcceptance(pi0,pi0.Charge())>0) {                                // monitor PEHNIX acceptance 
      h_butsyk->Fill(pi0.Phi(),1./pi0.Pt(),pi0.Weight());                   //      for charged particles
      h_ptpi->Fill(pi0.Pt(),pi0.Weight());
      
      pi0.DecaySingleBranch("pi0->gg");
      ndecay = pi0.GetNumberOfDaughters();
      if (i<50)  cout << "----- Pi0Deacy --------------------------------------------------------" << endl; 

      for (Int_t j=0; j< ndecay; j++) {
        if (j==0) {
          ww     = pi0.GetDaughterWeight(j)*pi0.Weight();
          gamma1 = pi0.GetDecayDaughter(j);
          PHENIX.CharacterizeTrack(gamma1,0,photonID);
          Reco1  = PHENIX.ReconstructShower(gamma1,pi0.GetDaughterID(j));
          if (i<50) {
                cout << " recostructed   ";
                Reco1.Print();
                cout << endl;
          }
          if (Reco1.E()>Ecut) {
              g1 = true;
              is1 =  PHENIX.EMCalSectorCoordinates(gamma1.Phi(),gamma1.Eta(),y,z);
              isPbGl1 = (is1 == 7 or is1 == 8);
              if (isPbGl1) {
                h_Ereso1->Fill(Reco1.E(),(Reco1.E()-gamma1.E())/gamma1.E());
              } else {
                h_Ereso->Fill(Reco1.E(),(Reco1.E()-gamma1.E())/gamma1.E());               
              } 
          }
        } 
        if (j==1) {

          gamma2 = pi0.GetDecayDaughter(j);
          PHENIX.CharacterizeTrack(gamma2,0,photonID);
          Reco2  = PHENIX.ReconstructShower(gamma2,pi0.GetDaughterID(j));
          if (Reco2.E()>Ecut) {
              g2 = true;
              is2 =  PHENIX.EMCalSectorCoordinates(gamma2.Phi(),gamma2.Eta(),y,z);
              isPbGl2 = (is2 == 7 or is2 == 8);
              if (isPbGl2) {
                h_Ereso1->Fill(Reco2.E(),(Reco2.E()-gamma2.E())/gamma2.E());   
              } else {
                h_Ereso->Fill(Reco2.E(),(Reco2.E()-gamma2.E())/gamma2.E());         
              }
          }
          if (i<50) {
              cout << " recostructed   ";
              Reco2.Print();
              cout << endl;
          }
        }
      }

      if (g1 && g2) {
        if (Reco1.E() > Ecut && Reco2.E()>Ecut &&
             abs((Reco1.E()-Reco2.E())/(Reco1.E()+Reco2.E()))<=AssyCut ){      // both photons in same EMCal sector and within assymetry cut
          Reco0 = Reco1+Reco2;
          h_ptpireco->Fill(Reco0.Pt(),ww);
          if (is1 == is2) {
            if (isPbGl1) {
              h_piMass1->Fill((Reco1.E()+Reco2.E())/2,Reco0.M()/pi0Mass,ww);   
            } else {
              h_piMass->Fill((Reco1.E()+Reco2.E())/2,Reco0.M()/pi0Mass,ww);               
            }
          }
        }
      }
//
// isolate position resolution part only
//      
      if (g1 && g2) {
        phi1 = Reco1.Phi();
        eta1 = Reco1.Eta();
        pt1  = gamma1.E()*cos(eta1);                         // recalculate pt     
        Reco1.SetPtEtaPhiM(pt1,eta1,phi1,0);
        phi2 = Reco2.Phi();
        eta2 = Reco2.Eta();
        pt2  = gamma2.E()*cos(eta2);                         // recalculate pt     
        Reco2.SetPtEtaPhiM(pt2,eta2,phi2,0);
        Reco0 = Reco1+Reco2;
//        if (is1 == is2) {
            if (isPbGl1) {
              h_piMassPos1->Fill((Reco1.E()+Reco2.E())/2,Reco0.M()/pi0Mass,ww);   
            } else {
              h_piMassPos->Fill((Reco1.E()+Reco2.E())/2,Reco0.M()/pi0Mass,ww);               
            }
//          }
      }
    }  
  } // end of event loop

// write histograms, plotted by plotting/Plot_TestEMCalReso.C
  fout->cd();
  h_ptpi->Write();
  h_ptpireco->Write();
  h_butsyk->Write();
  h_Ereso->Write();
  h_piMass->Write();
  h_piMassPos->Write();
  h_Ereso1->Write();
  h_piMass1->Write();
  h_piMassPos1->Write();
  fout->Close();
  cout << "histograms written to " << OutputName << endl;
}
