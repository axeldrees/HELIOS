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

// usage: .x TestDecay.C  or  .x TestDecay.C(nevt,"file.root")
//        writes histograms to output/TestDecay.root, plot them with .x plotting/Plot_TestDecay.C
///////////////////////////////////////////////////////////////////////////////
void TestDecay(Int_t nevt = 10000000, TString OutputName = "output/TestDecay.root"){
//
  gSystem->mkdir(gSystem->GetDirName(OutputName));             // output file, opened first so that a wrong path shows up
  TFile *fout = new TFile(OutputName,"RECREATE");              // before the event loop
  if (fout->IsZombie()) return;
  gROOT->cd();
//
  TRandom3 MyRandy = TRandom3(0);                // Random Generator
  TLorentzVector temp;
  Double_t ww = 0; 
  Int_t id = 0;

  Int_t iopt = 1;                                   

  cout << endl;


  Particle pi0("pi0");
  Particle eta("eta");
  Particle omega("omega");
  Particle rho0("rho0");
  Particle etap("etap");
  Particle phi_meson("phi");
  Particle jpsi_meson("jpsi");
  Particle psip_meson("psip");
//  pi0.Print();
  Particle gamma1("photon");
  Particle gamma2("photon");
  Particle electron("electron");
  Particle positron("positron");
  TLorentzVector eepair;


  Double_t E1, E2, OpeningAngle;
  Double_t e1, e2;
  Double_t pt_min = 0.1;
  Double_t pt_max = 25.;
  Double_t pt_low = 0.1;
  Double_t pt_high = 15.;
  Double_t ptcut = 0.2;
  Double_t ecut = 0.5;
  Bool_t ek  = 1;
  Bool_t out = 0;
  Bool_t elecFound = false;
  Bool_t posiFound = false;
  Double_t weight = 1.;
  Int_t ndecay =0;

  TF1 *piHagedorn      = HagedornYield("piHagedorn", pi0Mass, pt_max, pt_min);
  TF1 *etaHagedorn     = HagedornYield("etaHagedorn", etaMass, pt_max, pt_min);
  TF1 *rho0Hagedorn    = HagedornYield("omegaHagedorn", rho0Mass, pt_max, pt_min);
  TF1 *omegaHagedorn   = HagedornYield("omegaHagedorn", omegaMass, pt_max, pt_min);
  TF1 *etapHagedorn    = HagedornYield("etapHagedorn", etapMass, pt_max, pt_min);
  TF1 *phiHagedorn     = HagedornYield("phiHagedorn", phiMass, pt_max, pt_min);
  TF1 *jpsiHagedorn    = HagedornYield("jpsiHagedorn", jpsiMass, pt_max, pt_min);
  TF1 *psipHagedorn    = HagedornYield("psipHagedorn", psipMass, pt_max, pt_min);
//  TF1 *pi0Phi         = new TF1("pi0Phi","1+[0]*x",-2*pi,2*pi);
//  TF1 *pi0Rapidity    = new TF1("pi0Rapidity","1+[0]*x",-.5,.5);

  TH1D *h_ptpi             = new TH1D("h_ptpi","pt",100,pt_low,pt_high);
  TH1D *h_pt_gpi           = new TH1D("h_pt_gpi","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_epi           = new TH1D("h_pt_epi","pt_e",100,pt_low,pt_high);
  TH1D *h_masspi           = new TH1D("hmasspi","mass",300,0.,4.);

  
  TH1D *h_pteta             = new TH1D("h_pteta","pt",100,pt_low,pt_high);
  TH1D *h_pt_geta           = new TH1D("h_pt_geta","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_eeta           = new TH1D("h_pt_eeta","pt_e",100,pt_low,pt_high);
  TH1D *h_masseta           = new TH1D("hmasseta","mass",300,0.,4.0);


  TH1D *h_ptrho0             = new TH1D("h_ptrho0","pt",100,pt_low,pt_high);
  TH1D *h_pt_grho0           = new TH1D("h_pt_grho0","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_erho0           = new TH1D("h_pt_erho0","pt_e",100,pt_low,pt_high);
  TH1D *h_massrho0           = new TH1D("hmassrho0","mass",300,0.,4.0);


  TH1D *h_ptomega             = new TH1D("h_ptomega","pt",100,pt_low,pt_high);
  TH1D *h_pt_gomega           = new TH1D("h_pt_gomega","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_eomega           = new TH1D("h_pt_eomega","pt_e",100,pt_low,pt_high);
  TH1D *h_massomega           = new TH1D("hmassomega","mass",300,0.,4.0);


  TH1D *h_ptetap             = new TH1D("h_ptetap","pt",100,pt_low,pt_high);
  TH1D *h_pt_getap           = new TH1D("h_pt_getap","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_eetap           = new TH1D("h_pt_eetap","pt_e",100,pt_low,pt_high);
  TH1D *h_massetap           = new TH1D("hmassetap","mass",300,0.,4.0);


  TH1D *h_ptphi             = new TH1D("h_ptphi","pt",100,pt_low,pt_high);
  TH1D *h_pt_gphi           = new TH1D("h_pt_gphi","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_ephi           = new TH1D("h_pt_ephi","pt_e",100,pt_low,pt_high);
  TH1D *h_massphi           = new TH1D("hmassphi","mass",300,0.,4.0);


  TH1D *h_ptjpsi             = new TH1D("h_pthjpsi","pt",100,pt_low,pt_high);
  TH1D *h_pt_gjpsi           = new TH1D("h_pt_gjpsi","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_ejpsi           = new TH1D("h_pt_ejpsi","pt_e",100,pt_low,pt_high);
  TH1D *h_massjpsi           = new TH1D("hmassjpsi","mass",300,0.,4.0);


  TH1D *h_ptpsip             = new TH1D("h_pthpsip","pt",100,pt_low,pt_high);
  TH1D *h_pt_gpsip           = new TH1D("h_pt_gpsip","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_epsip           = new TH1D("h_pt_epsip","pt_e",100,pt_low,pt_high);
  TH1D *h_masspsip           = new TH1D("hmasspsip","mass",300,0.,4.0);


  TH1D *h_pt_g           = new TH1D("h_pt_g","pt_g",100,pt_low,pt_high);
  TH1D *h_pt_e           = new TH1D("h_pt_e","pt_e",100,pt_low,pt_high);
  TH1D *h_mass           = new TH1D("hmass","mass",300,0.,4.0);



  for (int i=0; i<nevt; i++){                                     // event loop
    if(i%100000==0) cout << "event loop at " << i << endl;         // event counter printed 
/////////////////////////////////////////////// pi decays ////////////////////////////////////////////////
    pi0.ResetP();
    pi0.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    pi0.SetWeight(piHagedorn->Eval(pi0.Pt())/float(nevt));
    h_ptpi->Fill(pi0.Pt(),pi0.Weight());                         // histogram pion proprety

    if (iopt == 1) pi0.DecayFlat();
    if (iopt == 2) pi0.DecaySingleBranch("pi0->gee");
    if (iopt == 3) pi0.DecaySingleBranch("pi0->gg");


    ndecay = pi0.GetNumberOfDaughters();
    if (i<10)  cout << "----- Pi0Deacy --------------------------------------------------------" << endl; 

    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 
    if (i<10) cout << " weight " << pi0.GetDaughterWeight(0) << endl;

    elecFound = false;
    posiFound = false;    

    for (Int_t j=0; j< ndecay; j++) {
      temp = pi0.GetDecayDaughter(j);
      if (i<10) temp.Print();
      ww   = pi0.GetDaughterWeight(j)*pi0.Weight();
      id   = pi0.GetDaughterID(j);
      if (i<10) cout << " weight " << ww << " id: " << id << endl;
      if (id == photonID) {
         h_pt_gpi->Fill(temp.Pt(),ww);    
      } else if (id == electronID) {
        electron.UpdateParticle(temp);
        electron.SetWeight(ww);
        elecFound = true;
        h_pt_epi->Fill(electron.Pt(),electron.Weight());          
//          if (i<10) electron.Print();
      } else if (id == positronID) {
        positron.UpdateParticle(temp);
        positron.SetWeight(ww);
        posiFound = true;
        h_pt_epi->Fill(positron.Pt(),positron.Weight());         
//          if (i<10) positron.Print();
      }
    }
    if (elecFound && posiFound) {
      eepair = electron+positron;
//      eepair.Print();
      if (i<10) eepair.Print();
      h_masspi->Fill(eepair.M(),ww);     
    }
/////////////////////////////////////////////// eta decays ////////////////////////////////////////////////
    eta.ResetP();
    eta.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    eta.SetWeight(etaHagedorn->Eval(eta.Pt())/float(nevt)*0.5);
    h_pteta->Fill(eta.Pt(),eta.Weight());                         // histogram pion proprety
      
    if (iopt == 1) eta.Decay();
    if (iopt == 2) eta.DecayFlat();
    if (iopt == 3) eta.DecaySingleBranch("eta->gg");
    if (iopt == 4) eta.DecaySingleBranch("eta->gee");

    ndecay = eta.GetNumberOfDaughters();
    if (i<10)  cout << "----- EtaDeacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 
     
    elecFound = false;
    posiFound = false;    

    for (Int_t j=0; j< ndecay; j++) {
      temp = eta.GetDecayDaughter(j);
      if (i<10) temp.Print();
      ww   = eta.GetDaughterWeight(j)*eta.Weight();
      id   = eta.GetDaughterID(j);
      if (i<10) cout << " weight " << ww << " id: " << id << endl;
      if (id == photonID) {
         h_pt_geta->Fill(temp.Pt(),ww);    
      } else if (id == electronID) {
        electron.UpdateParticle(temp);
        electron.SetWeight(ww);
        elecFound = true;
        h_pt_eeta->Fill(electron.Pt(),electron.Weight());          
//          if (i<10) electron.Print();
      } else if (id == positronID) {
        positron.UpdateParticle(temp);
        positron.SetWeight(ww);
        posiFound = true;
        h_pt_eeta->Fill(positron.Pt(),positron.Weight());         
//          if (i<10) positron.Print();
      }
    }
    if (elecFound && posiFound) {
      eepair = electron+positron;
//        eepair.Print();
      if (i<10) eepair.Print();
      h_masseta->Fill(eepair.M(),ww);     
    }
/////////////////////////////////////////////// rho0 decays ////////////////////////////////////////////////
    rho0.ResetP();
    electron.ResetP();
    positron.ResetP();
    rho0.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    rho0.SetWeight(rho0Hagedorn->Eval(rho0.Pt())/float(nevt)*1.15);
    h_ptrho0->Fill(rho0.Pt(),rho0.Weight());                         // histogram pion proprety

    if (iopt == 1) rho0.Decay();
    if (iopt == 2) rho0.DecayFlat();
//      if (iopt == 5) rho0.DecaySingleBranch("rho0->ee");

    ndecay = rho0.GetNumberOfDaughters();
    if (i<10)  cout << "----- rho0Deacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 

    elecFound = false;
    posiFound = false;    
      
    for (Int_t j=0; j< ndecay; j++) {
       temp = rho0.GetDecayDaughter(j);
       if (i<10) temp.Print();
       ww   = rho0.GetDaughterWeight(j)*rho0.Weight();
       id   = rho0.GetDaughterID(j);
       if (i<10) cout << " weight " << ww << " id: " << id << endl;
       if (id == photonID) {
          h_pt_grho0->Fill(temp.Pt(),ww);    
       } else if (id == electronID) {
         electron.UpdateParticle(temp);
         electron.SetWeight(ww);
         elecFound = true;
//           h_pt_eetap->Fill(electron.Pt(),electron.Weight());          
           if (i<10) electron.Print();
       } else if (id == positronID) {
         positron.UpdateParticle(temp);
         positron.SetWeight(ww);
         posiFound = true;
//           h_pt_eetap->Fill(positron.Pt(),positron.Weight());         
           if (i<10) positron.Print();
       }
    }   
    if (elecFound && posiFound) {
       eepair = electron+positron;
       if (i<10) cout << "                            " << eepair.M() << endl;
       if (i<10) eepair.Print();
       h_massrho0->Fill(eepair.M(),ww);
    }    
/////////////////////////////////////////////// omega decays ////////////////////////////////////////////////
    omega.ResetP();
    electron.ResetP();
    positron.ResetP();
    omega.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    omega.SetWeight(omegaHagedorn->Eval(omega.Pt())/float(nevt)*0.9);
    h_ptomega->Fill(omega.Pt(),omega.Weight());                         // histogram pion proprety

    
    if (iopt == 1) omega.Decay();
    if (iopt == 2) omega.DecayFlat();
    if (iopt == 3) omega.DecaySingleBranch("omega->gg");
    if (iopt == 4) omega.DecaySingleBranch("omega->pi0ee");
//      if (iopt == 5) omega.DecaySingleBranch("omega->ee");

    ndecay = omega.GetNumberOfDaughters();
    if (i<10)  cout << "----- omegaDeacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 

    elecFound = false;
    posiFound = false;    
      
    for (Int_t j=0; j< ndecay; j++) {
       temp = omega.GetDecayDaughter(j);
       if (i<10) temp.Print();
       ww   = omega.GetDaughterWeight(j)*omega.Weight();
       id   = omega.GetDaughterID(j);
       if (i<10) cout << " weight " << ww << " id: " << id << endl;
       if (id == photonID) {
          h_pt_gomega->Fill(temp.Pt(),ww);    
       } else if (id == electronID) {
         electron.UpdateParticle(temp);
         electron.SetWeight(ww);
         elecFound = true;
//           h_pt_eetap->Fill(electron.Pt(),electron.Weight());          
           if (i<10) electron.Print();
       } else if (id == positronID) {
         positron.UpdateParticle(temp);
         positron.SetWeight(ww);
         posiFound = true;
//           h_pt_eetap->Fill(positron.Pt(),positron.Weight());         
           if (i<10) positron.Print();
       }
    }   
    if (elecFound && posiFound) {
       eepair = electron+positron;
       if (i<10) cout << "                            " << eepair.M() << endl;
       if (i<10) eepair.Print();
       h_massomega->Fill(eepair.M(),ww);
    }    
/////////////////////////////////////////////// eta' decays ////////////////////////////////////////////////
    etap.ResetP();
    electron.ResetP();
    positron.ResetP();
    etap.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    etap.SetWeight(etapHagedorn->Eval(etap.Pt())/float(nevt)*0.25);
    h_ptetap->Fill(etap.Pt(),etap.Weight());                         // histogram pion proprety
      
    if (iopt == 1) etap.Decay();
    if (iopt == 2) etap.DecayFlat();
    if (iopt == 3) etap.DecaySingleBranch("etap->gg");
    if (iopt == 4) etap.DecaySingleBranch("etap->gee");

    ndecay = etap.GetNumberOfDaughters();
    if (i<10)  cout << "----- etapDeacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay " << etap.GetDecayName() << " with " << ndecay << " daughters " << endl; 
     
    elecFound = false;
    posiFound = false;    

    for (Int_t j=0; j< ndecay; j++) {
      temp = etap.GetDecayDaughter(j);
      if (i<10) temp.Print();
      ww   = etap.GetDaughterWeight(j)*etap.Weight();
      id   = etap.GetDaughterID(j);
      if (i<10) cout << " weight " << ww << " id: " << id << endl;
      if (id == photonID) {
         h_pt_getap->Fill(temp.Pt(),ww);    
      } else if (id == electronID) {
        electron.UpdateParticle(temp);
        electron.SetWeight(ww);
        elecFound = true;
        h_pt_eetap->Fill(electron.Pt(),electron.Weight());          
//          if (i<10) electron.Print();
      } else if (id == positronID) {
        positron.UpdateParticle(temp);
        positron.SetWeight(ww);
        posiFound = true;
        h_pt_eetap->Fill(positron.Pt(),positron.Weight());         
//          if (i<10) positron.Print();
      }
    }
    if (elecFound && posiFound) {
      eepair = electron+positron;
//        eepair.Print();
      if (i<10) eepair.Print();
      h_massetap->Fill(eepair.M(),ww);     
    }

/////////////////////////////////////////////// phi decays ////////////////////////////////////////////////
    phi_meson.ResetP();
    electron.ResetP();
    positron.ResetP();
    phi_meson.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    phi_meson.SetWeight(phiHagedorn->Eval(phi_meson.Pt())/float(nevt)*0.25);
    h_ptphi->Fill(phi_meson.Pt(),phi_meson.Weight());                         // histogram pion proprety

    if (i<10) phi_meson.Print();        
    if (iopt == 1) phi_meson.Decay();
    if (iopt == 2) phi_meson.DecayFlat();
    if (iopt == 5) phi_meson.DecaySingleBranch("phi->ee");

    ndecay = phi_meson.GetNumberOfDaughters();
    if (i<10)  cout << "----- phiDeacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 
     
    elecFound = false;
    posiFound = false;    

   for (Int_t j=0; j< ndecay; j++) {
     temp = phi_meson.GetDecayDaughter(j);
     if (i<10) temp.Print();
     ww   = phi_meson.GetDaughterWeight(j)*phi_meson.Weight();
     id   = phi_meson.GetDaughterID(j);
     if (i<10) cout << " weight " << ww << " id: " << id << endl;
     if (id == photonID) {
        h_pt_gphi->Fill(temp.Pt(),ww);    
     } else if (id == electronID) {
       electron.UpdateParticle(temp);
       electron.SetWeight(ww);
       elecFound = true;
       h_pt_ephi->Fill(electron.Pt(),electron.Weight());          
//          if (i<10) electron.Print();
     } else if (id == positronID) {
       positron.UpdateParticle(temp);
       positron.SetWeight(ww);
       posiFound = true;
       h_pt_ephi->Fill(positron.Pt(),positron.Weight());         
//          if (i<10) positron.Print();
     }
   }
  if (elecFound && posiFound) {
    eepair = electron+positron;
//        eepair.Print();
    if (i<10) eepair.Print();
    h_massphi->Fill(eepair.M(),ww);     
  }
  
/////////////////////////////////////////////// jpsi decays ////////////////////////////////////////////////
    jpsi_meson.ResetP();
    electron.ResetP();
    positron.ResetP();
    jpsi_meson.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    jpsi_meson.SetWeight(jpsiHagedorn->Eval(jpsi_meson.Pt())/float(nevt)*0.25);
    h_ptjpsi->Fill(jpsi_meson.Pt(),jpsi_meson.Weight());                         // histogram pion proprety

    if (i<10) jpsi_meson.Print();        
    if (iopt == 1) jpsi_meson.Decay();
    if (iopt == 2) jpsi_meson.DecayFlat();
    if (iopt == 5) jpsi_meson.DecaySingleBranch("jpsi->ee");

    ndecay = jpsi_meson.GetNumberOfDaughters();
    if (i<10) cout << "----- jpsiDeacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 
     
    elecFound = false;
    posiFound = false;    

   for (Int_t j=0; j< ndecay; j++) {
     temp = jpsi_meson.GetDecayDaughter(j);
     if (i<10) temp.Print();
     ww   = jpsi_meson.GetDaughterWeight(j)*jpsi_meson.Weight();
     id   = jpsi_meson.GetDaughterID(j);
     if (i<10) cout << " weight " << ww << " id: " << id << endl;
     if (id == electronID) {
       electron.UpdateParticle(temp);
       electron.SetWeight(ww);
       elecFound = true;
       h_pt_ejpsi->Fill(electron.Pt(),electron.Weight());          
          if (i<10) electron.Print();
     } else if (id == positronID) {
       positron.UpdateParticle(temp);
       positron.SetWeight(ww);
       posiFound = true;
       h_pt_ejpsi->Fill(positron.Pt(),positron.Weight());         
          if (i<10) positron.Print();
     }
   }
  if (elecFound && posiFound) {
    eepair = electron+positron;
//        eepair.Print();
    if (i<10) eepair.Print();
    h_massjpsi->Fill(eepair.M(),ww);     
  }

  /////////////////////////////////////////////// psip decays ////////////////////////////////////////////////
    psip_meson.ResetP();
    electron.ResetP();
    positron.ResetP();
    psip_meson.GenerateP(pt_min,pt_max);                                // generate 4 vector for pi0 with flat distribution
    psip_meson.SetWeight(psipHagedorn->Eval(psip_meson.Pt())/float(nevt)*0.025);
    h_ptpsip->Fill(psip_meson.Pt(),psip_meson.Weight());                         // histogram pion proprety

    if (i<10) psip_meson.Print();        
    if (iopt == 1) psip_meson.Decay();
    if (iopt == 2) psip_meson.DecayFlat();
    if (iopt == 5) psip_meson.DecaySingleBranch("psip->ee");

    ndecay = psip_meson.GetNumberOfDaughters();
    if (i<10) cout << "----- psipDeacy --------------------------------------------------------" << endl; 
    if (i<10) cout << " found decay with " << ndecay << " daughters " << endl; 
     
    elecFound = false;
    posiFound = false;    

   for (Int_t j=0; j< ndecay; j++) {
     temp = psip_meson.GetDecayDaughter(j);
     if (i<10) temp.Print();
     ww   = psip_meson.GetDaughterWeight(j)*psip_meson.Weight();
     id   = psip_meson.GetDaughterID(j);
     if (i<10) cout << " weight " << ww << " id: " << id << endl;
     if (id == electronID) {
       electron.UpdateParticle(temp);
       electron.SetWeight(ww);
       elecFound = true;
       h_pt_epsip->Fill(electron.Pt(),electron.Weight());          
          if (i<10) electron.Print();
     } else if (id == positronID) {
       positron.UpdateParticle(temp);
       positron.SetWeight(ww);
       posiFound = true;
       h_pt_epsip->Fill(positron.Pt(),positron.Weight());         
          if (i<10) positron.Print();
     }
   }
  if (elecFound && posiFound) {
    eepair = electron+positron;
//        eepair.Print();
    if (i<10) eepair.Print();
    h_masspsip->Fill(eepair.M(),ww);     
  }


 ////////////////////////////////////////////////////////////////////////////
  }

// sum of all contributions
  h_pt_g->Add(h_pt_gpi);
  h_pt_g->Add(h_pt_geta);
  h_pt_g->Add(h_pt_gomega);
  h_pt_g->Add(h_pt_getap);
  h_mass->Add(h_masspi);
  h_mass->Add(h_masseta);
  h_mass->Add(h_massomega);
  h_mass->Add(h_massetap);
  h_mass->Add(h_massrho0);
  h_mass->Add(h_massphi);
  h_mass->Add(h_massjpsi);
  h_mass->Add(h_masspsip);

// write histograms, plotted by plotting/Plot_TestDecay.C
  fout->cd();
  h_ptpi->Write();
  h_pt_gpi->Write();
  h_pt_epi->Write();
  h_masspi->Write();
  h_pteta->Write();
  h_pt_geta->Write();
  h_pt_eeta->Write();
  h_masseta->Write();
  h_ptrho0->Write();
  h_pt_grho0->Write();
  h_pt_erho0->Write();
  h_massrho0->Write();
  h_ptomega->Write();
  h_pt_gomega->Write();
  h_pt_eomega->Write();
  h_massomega->Write();
  h_ptetap->Write();
  h_pt_getap->Write();
  h_pt_eetap->Write();
  h_massetap->Write();
  h_ptphi->Write();
  h_pt_gphi->Write();
  h_pt_ephi->Write();
  h_massphi->Write();
  h_ptjpsi->Write();
  h_pt_gjpsi->Write();
  h_pt_ejpsi->Write();
  h_massjpsi->Write();
  h_ptpsip->Write();
  h_pt_gpsip->Write();
  h_pt_epsip->Write();
  h_masspsip->Write();
  h_pt_g->Write();
  h_pt_e->Write();
  h_mass->Write();
  fout->Close();
  cout << "histograms written to " << OutputName << endl;
}
