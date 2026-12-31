////// Decay.h //////////////////////////////////////////////////////////////////////////////////////////////////
//
// Header for Class Decay that handels all decay branches defined for particles in HELIOS
//
// currently defined decay names (selfexplanatory) used to identify the correct parent specific decay branch 
//
//     "pi0->gg"       "pi0->gee"
//     "eta->gg"       "eta->gee"         "eta->gmm"      "eta->mm"          "eta->3pi0"
//     "etap->gg"      "etap->gee"        "etap->rho0g"   "etap->gmm"        "etap->wg"       "etap->2pi0eta"
//     "omega->pi0g"   "omega->pi0ee"     "omega->ee"     "omega->pi0mm"     "omega->mm"
//     "rho0->ee"      "rho0->mm"
//     "phi->ee"       "phi->mm"
//     "jpsi->ee"      "jpsi->mm"
//     "psip->ee"      "psip->mm"
//     "K0s->2pi0"
//     "Delta->Ng"
//     "Lambda->ppi-"
//     "g->ee"
//
// currently defined decay types of decay branches used internaly to select correct decay function
//     "TwoBody"    two body decay, isotropic in rest frame of parent
//                  for omega, rho0, phi -> ll and g->ee the pair mass is sampled from a TF1
//                  (finite width), for all other decays the parent mass is used
//                  for etap->rho0g the mass of the rho0 is sampled from a TF1
//                  for omega, rho0, phi, jpsi, psip -> ll the leptons radiate photons, see below
//     "Dalitz"     Dalitz decay p -> o l+l-, pair mass sampled from TF1 (Kroll-Wada x formfactor),
//                  l+l- decay with 1+lambda cos^2(theta) angular distribution if o is a photon,
//                  theta in helicity frame (lepton vs pair direction in the parent rest frame)
//     "ThreeBody"  three body decay, uniform population of Dalitz plot (phase space)
//
// internal radiation (final state QED radiation, V -> l+l- gamma) for omega, rho0, phi, jpsi, psip -> ee and mm
//     each lepton radiates one collinear photon with energy fraction u, 0<u<1
//          f(u) = beta/2 u^(beta/2-1) (1+(1-u)^2)/2      normalized to 1
//          beta = 2 alpha/pi (ln(M^2/ml^2)-1)            M mass of this decay, ml lepton mass
//     pair mass m^2 = (1-u1)(1-u2) M^2, first order: dGamma/dz = beta/2 (1+z^2)/(1-z), z = m^2/M^2
//     (Spiridonov, hep-ex/0510076). About 10% of omega, rho0, phi -> ee and 12% of jpsi, psip -> ee
//     have a pair mass more than 5% below M, 2-5% for mm. Branching ratios are not changed
//     leptons are daughters 0 and 1, photons with more than 1 MeV in the lab are daughters 2 and 3,
//     GetNumberDecayParticles() is 2, 3 or 4 for each decay
//     HELIOSSetInternalRadiation(false) switches the radiation off (PDG.h), default is on
//     not included for Dalitz decays, eta->mm and g->ee
//
// Particle class defines each decay branch for non stable particle with Decay constructor and sets 
// properties using:
//   SetName("name")                   as defined above
//   SetType("type")                   as defined above
//   SetBR(BR)                         branching ratio of decay 
//   SetNumberOfDecayParticles(n)      # of decay particles
//   SetMassDistributions()            of lepton pairs from Dalitz or vector meson decays 
//   DefineDaughters(*4vector)         preset array of TLorentz vectors of decay particles  
//
// random decay particle generation for defined branch:
//   GenerateDecay()                   produces random decay particles for this branch boosted in to parent frame
//   SetParent(pt,eta,phi,m)           used to update parent particle prior to decay simulation
//
// decay particles and properties can be accessed via:
//  GetNumberDecayParticles()    returns number of decay particles for this decay branch
//  GetDaughter(i)               returns TLorentzVector of daughter i    
//  GetBR()                      returns branching ratio
//  GetName()                    returns name of decay branch
//  GetType()                    returns type of decay branch
//
// defined operators:    " = "   set one decay branch equal to another
//
//
//  8/23/2021     originally developed Axel Drees 
//  9/21/2021     addpted to HELIOS   
//  3/18/2022     muon decay channels added 
//  11/13/2022    3 body decays 
//  22/03/2023    add more decays, including K0s
//  7/31/2025     anisotropic lepton pair decay for Dalitz decays
//  12/20/2026    code review: SetName accepted any name (always true condition), now checks list,
//                fixed typos in names (jpsi->mm, etap->2pi0eta, omega->pi0mm), added Lambda->ppi-,
//                initialize loop index in = operator
//  12/20/2026    Dalitz decay angular distribution now in helicity frame (was pair direction in lab)
//  12/20/2026    mass distribution TF1 pointer cached (GetMassFunction), shared random generator
//  12/30/2026    etap->rho0g with rho0 line shape, was fixed rho0 mass
//  12/30/2026    internal radiation for omega, rho0, phi, jpsi, psip -> ee and mm
//

#ifndef Decay_h
#define Decay_h

#include <TLorentzVector.h>
#include <TRandom3.h>
#include <TF1.h>
#include "PDG.h"
#include "DecayAuxilliaryFunctions.h"

class Decay {
 public:
                                                           
  Decay();                                                  // constructor for decay                 
  virtual ~Decay();                                         // destructor

// access to member variables 
  TLorentzVector GetDaughter(Int_t index){                  // returns daughter 4 vector from list
    return Daughter[index];
  }
  Int_t GetNumberDecayParticles() {                         // returns number of decay particles generated
    return NumberDecayParticles;
  }
  TString GetType() {                                       // return type of decay
    return DecayType;
  }
  TString GetName() {                                       // return name of decay
    return DecayName;
  }
  Double_t GetBR() {                                        // returns branching ratio of decay
    return BR;
  }

// functions allowing to set some member variables          
  void SetBR(Double_t br){                                  // set branching ratios
    BR = br;
  }
  void SetType(TString t){                                  // set decay type
    if (t == "TwoBody" or t == "Dalitz" or t == "ThreeBody") {
      DecayType = t;
    } else {
      std::cout << " decay type " << t << " not known" << std::endl;
      DecayType = "unknown";
    }
  }
  void SetName(TString n){
    if (   n == "pi0->gg" or n == "pi0->gee"
        or n == "eta->gg" or n == "eta->gee" or n == "eta->gmm" or n == "eta->mm" or n == "eta->3pi0"
        or n == "omega->pi0g"  or n == "omega->pi0ee" or n == "omega->ee" or n == "omega->pi0mm" or n == "omega->mm"
        or n == "rho0->ee" or n == "rho0->mm"
        or n == "etap->gg" or n == "etap->gee" or n == "etap->rho0g" or n == "etap->wg" or n == "etap->gmm" or n == "etap->2pi0eta"
        or n == "phi->ee" or  n == "phi->mm"
        or n == "jpsi->ee" or  n == "jpsi->mm"
        or n == "psip->ee" or  n == "psip->mm"
        or n == "K0s->2pi0"
        or n == "Delta->Ng"
        or n == "Lambda->ppi-"
        or n == "g->ee") {
      DecayName = n;
    } else {
      std::cout << " decay name " << n << " not known" << std::endl;
      DecayName = "unknown";
    }
  }
  void SetNumberOfDecayParticles(Int_t n){                   // set number of decay particles
    NumberDecayParticles = n;
  }
  void DefineDaughters(TLorentzVector *daughter){            // set daughter 4 vectors
    for (int i=0; i<NumberDecayParticles; i++){
      Daughter[i] = daughter[i];
      DaughterMass[i] = daughter[i].M();                    // nominal mass, used for every decay
    }
  }                                                         // set parent kinematics
  void SetParent(Double_t pt, Double_t phi, Double_t eta, Double_t m){   // note order: pt, phi, eta, m
    Parent.SetPtEtaPhiM(pt,eta,phi,m);
  }
  void SetMassDistributions();         // used for Dalitz decays and decays with finite width 


// define = operator for this class
  void operator=(Decay &D){
   DecayType = D.DecayType;
   DecayName = D.DecayName;
   NumberDecayParticles = D.NumberDecayParticles;
   for (Int_t i=0; i<10;i++){
    Daughter[i] = D.Daughter[i];
    DaughterMass[i] = D.DaughterMass[i];
   }
   BR = D.BR;
   MassFunction = D.MassFunction;
//   std::cout << " created Decay through = operator " << std::endl;
  }

// mass distribution TF1 of this branch, set in SetMassDistributions(), looked up by name only once
  TF1* GetMassFunction(){
    if (!MassFunction) MassFunction = (TF1 *)gROOT->FindObject(DecayName);
    return MassFunction;
  }

// generator of decay  
  void GenerateDecay();

 private:
// core member variables for Deacy class
   TString DecayType;
   TString DecayName;
   Int_t NumberDecayParticles;
   TLorentzVector Daughter[10];
   Double_t DaughterMass[10] = {0.};       // nominal daughter masses; until 12/20/2026 each decay took
                                           // the mass from the previous decay's boosted 4 vector, so
                                           // rounding errors accumulated and m_e could collapse to ~0
   TLorentzVector Parent;
   Double_t BR;
   TF1 *MassFunction = nullptr;            // pair mass distribution (Dalitz and finite width decays)
   Bool_t debug = false;

// defined decay member functions
   bool TwoBodyDecay(TLorentzVector &parent, TLorentzVector &daughter1, TLorentzVector &daughter2);
   bool TwoBodyDecayAnisotropic(TLorentzVector &parent, TLorentzVector &daughter1, TLorentzVector &daughter2, Double_t lambda);
   void DalitzDecay (TLorentzVector &parent, TLorentzVector &daughter1, TLorentzVector &daughter2, TLorentzVector &daughter3);
   void ThreeBodyDecay(TLorentzVector &parent, TLorentzVector &daughter1, TLorentzVector &daughter2, TLorentzVector &daughter3);
   bool IsVectorMesonToLeptons();                         // true for omega, rho0, phi, jpsi, psip -> ee or mm
   Double_t RadiatedFraction(Double_t beta);              // energy fraction radiated by one lepton
   void InternalRadiation(TLorentzVector &parent, TLorentzVector &lepton1, TLorentzVector &lepton2, TLorentzVector &photon1, TLorentzVector &photon2);

}; //end of class


#endif 
