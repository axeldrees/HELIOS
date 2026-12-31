//// Decay.C /////////////////////////////////////////////////////////////////////////////////////////////////
//
// see Decay.h for detailed description
//
// handels decay branches defined as particle properties in HELIOS 
// 
//
// Axel Drees 11/19/2019
// addaped to HELIOS 9/21/2021
// 12/20/2026 code review: rho0->mm uses f_rho0mm (was f_rho0ee), cleaner 4 vector in ThreeBodyDecay
//            Dalitz decay angular distribution in helicity frame, rho0 mass range starts at 2 m_pi
//            shared random generator HELIOSRandom() (was a new TRandom3(0) in every call, ~3 us each),
//            mass distribution TF1 cached in MassFunction instead of gROOT->FindObject per decay
//            daughter masses from DaughterMass[] (nominal); they were taken from the previous decay's
//            boosted 4 vectors, so rounding errors accumulated over millions of decays and m_e could
//            collapse to ~0
// 12/30/2026 etap->rho0g: rho0 mass sampled from f_etapRho0g, was fixed to rho0Mass
// 12/30/2026 internal radiation for omega, rho0, phi, jpsi, psip -> ee and mm
//
//
//

#include "Decay.h"

Decay::Decay(){             // Default constructor
  BR = 0;
  DecayType = "unkown";
  DecayName = "unkown";
  NumberDecayParticles = 0; 
}
Decay::~Decay(void){}      // destructor

////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void Decay::GenerateDecay(){
//
// generate random decay particles depending on the defined decay type
//
  TLorentzVector parent;
  TLorentzVector daughter1;
  TLorentzVector daughter2;
  TLorentzVector daughter3;
  Double_t pt, eta, phi, pairMass; 

  if (debug)   std::cout << "Decay name " << DecayName << std::endl; 
  if (DecayType == "TwoBody") {
    if (DecayName == "omega->ee" or DecayName == "omega->mm" or DecayName == "rho0->ee" or DecayName == "rho0->mm"
        or DecayName == "phi->ee" or DecayName == "phi->mm" or DecayName == "g->ee") {
       TF1 *h = GetMassFunction();                       // get leptonPair mass distribution
       if (debug) std::cout << " root object found" << DecayName << std::endl;
       pairMass = h->GetRandom(); 
       pt  = Parent.Pt();
       eta = Parent.Eta();
       phi = Parent.Phi();
       if (debug)  std::cout << " ----- " << pairMass  << std:: endl; 
       parent.SetPtEtaPhiM(pt,eta,phi,pairMass);
    } else {
      parent = Parent;
    }
    daughter1.SetPtEtaPhiM(0.,0.,0.,DaughterMass[0]);
    if (DecayName == "etap->rho0g") daughter1.SetPtEtaPhiM(0.,0.,0.,GetMassFunction()->GetRandom());  // rho0 line shape
    daughter2.SetPtEtaPhiM(0.,0.,0.,DaughterMass[1]);
    TwoBodyDecay(parent,daughter1,daughter2);
    if (IsVectorMesonToLeptons()) {                      // internal radiation, V -> l+l- gamma
      Int_t ng = 0;                                      // number of photons kept
      if (HELIOSInternalRadiationFlag()) {
        TLorentzVector photon1, photon2;
        InternalRadiation(parent,daughter1,daughter2,photon1,photon2);
        if (photon1.E() > 0.001) Daughter[2+ng++] = photon1;   // keep photons above 1 MeV in the lab
        if (photon2.E() > 0.001) Daughter[2+ng++] = photon2;
      }
      NumberDecayParticles = 2+ng;                       // changes from decay to decay
    }
    Daughter[0] = daughter1;
    Daughter[1] = daughter2;
  } else if (DecayType == "Dalitz" ){
    parent = Parent;
    daughter1.SetPtEtaPhiM(0.,0.,0.,DaughterMass[0]);
    daughter2.SetPtEtaPhiM(0.,0.,0.,DaughterMass[1]);
    daughter3.SetPtEtaPhiM(0.,0.,0.,DaughterMass[2]);
    DalitzDecay(parent,daughter1,daughter2,daughter3);
    Daughter[0] = daughter1;
    Daughter[1] = daughter2;
    Daughter[2] = daughter3;
  } else if (DecayType == "ThreeBody" ){
    parent = Parent;
    daughter1.SetPtEtaPhiM(0.,0.,0.,DaughterMass[0]);
    daughter2.SetPtEtaPhiM(0.,0.,0.,DaughterMass[1]);
    daughter3.SetPtEtaPhiM(0.,0.,0.,DaughterMass[2]);
    ThreeBodyDecay(parent,daughter1,daughter2,daughter3);
    Daughter[0] = daughter1;
    Daughter[1] = daughter2;
    Daughter[2] = daughter3;
  } else {
    BR = 0;
    NumberDecayParticles=0;
  }
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
bool Decay::TwoBodyDecay(TLorentzVector &parent, TLorentzVector &daughter1, TLorentzVector &daughter2){
//
// Isotropic two body decay of parent into two particles
//
// input:  parent 4 vector
// output: daughter1 &2 4 vector 
//
// Axel Drees 10/17/2018 - checked to work for 2 photon decays
//            8/29/2021  - adapted from standalone function to this class
//            7/30/2025  - recoded to avoid numerical issues causing mass-E1-E2 != 0 
//
  TRandom3 &randy = HELIOSRandom();              // Random Generator
  Double_t pi = 3.1415926536;                  // define pi

  Double_t px,py,pz,E1,E2,p;                   // define generic 4 vector component 
  Double_t mass = parent.M();                  // mass of parent particle
  Double_t m1 = daughter1.M();                 // mass of decay particle 1 
  Double_t m2 = daughter2.M();                 // mass of decay particle 2
  TVector3 boost = parent.BoostVector();       // boost vector of parent particle
//
// decay in rest frame 
//
  E1 = (mass*mass - m2*m2 + m1*m1)/2/mass;      // energy of daughter 1
  E2 = mass - E1;                               // energy of daugther 2
  p  = sqrt((E1+m1)*(E1-m1));                   // momemtum in rest frame
  Double_t phi = randy.Uniform(0.,2.*pi);       // phi random from 0. to 2pi
  Double_t costheta = randy.Uniform(-1.,1.);    // generate cos(theta)
  Double_t sintheta = sqrt((1+costheta)*(1-costheta)); // calculate sin(theta)
  pz = p*costheta;                              // longitudinal momentum
  px = p*sintheta*cos(phi);                     // transverse momentum x component
  py = p*sintheta*sin(phi);                     // transverse momentum y component
  daughter1.SetPxPyPzE(px,py,pz,E1);            // set 4 vector of 1 decay particle
  daughter2.SetPxPyPzE(-px,-py,-pz,E2);         // set 4 vector of 2 decay particle in opposit direction
  if (mass-E1-E2 != 0) {
    if (debug) cout << "------------ bad energy balance " << mass-E1-E2 << endl;
    return false;
  }
  if (parent.P()>0.001) {
     daughter1.Boost(boost);                     // boost with parent momentum
     daughter2.Boost(boost);                     // boost with parent momentum
  }
  return true;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
bool Decay::IsVectorMesonToLeptons(){
//
// true for the decay branches with internal radiation
//
  return DecayName == "omega->ee" or DecayName == "omega->mm" or DecayName == "rho0->ee" or DecayName == "rho0->mm"
      or DecayName == "phi->ee"   or DecayName == "phi->mm"   or DecayName == "jpsi->ee" or DecayName == "jpsi->mm"
      or DecayName == "psip->ee"  or DecayName == "psip->mm";
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
Double_t Decay::RadiatedFraction(Double_t beta){
//
// energy fraction u radiated by one lepton, f(u) = beta/2 u^(beta/2-1) (1+(1-u)^2)/2 normalized to 1
//
// u = r^(2/beta) has the density beta/2 u^(beta/2-1), accepted with probability (1+(1-u)^2)/2
// most values are tiny, equivalent to no radiation
//
  TRandom3 &randy = HELIOSRandom();              // Random Generator
  Double_t u;
  do { u = pow(randy.Rndm(),2./beta); }
  while (randy.Rndm() > 0.5*(1.+(1.-u)*(1.-u)));
  return u;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
void Decay::InternalRadiation(TLorentzVector &parent, TLorentzVector &lepton1, TLorentzVector &lepton2,
                              TLorentzVector &photon1, TLorentzVector &photon2){
//
// final state QED radiation of the two leptons from a vector meson decay
//
// input:  parent      4 vector, mass is the one sampled for this decay
//         lepton1&2   4 vectors after TwoBodyDecay, replaced by the 4 vectors after radiation
// output: photon1&2   4 vectors of the photons radiated by lepton 1 and 2
//
//   1. boost leptons into the rest frame of the parent
//   2. split each momentum p into a photon u p and a lepton (1-u) p, total momentum remains 0
//   3. scale all momenta with a common factor so that the energies add up to the parent mass
//      (factor differs from 1 by about ml^2/E^2, needed for muons)
//   4. boost back into the lab frame
//
// Axel Drees 12/30/2026
//
  Double_t mass = parent.M();                    // mass of parent particle
  Double_t ml   = DaughterMass[0];               // lepton mass
  Double_t beta = 2.*alpha/pi*(log(mass*mass/(ml*ml))-1.);  // radiator strength of the lepton pair
  TVector3 boost = parent.BoostVector();         // boost vector of parent particle

  lepton1.Boost(-boost);
  lepton2.Boost(-boost);
  Double_t u1 = RadiatedFraction(beta);
  Double_t u2 = RadiatedFraction(beta);
  TVector3 p[4] = {(1.-u1)*lepton1.Vect(), (1.-u2)*lepton2.Vect(), u1*lepton1.Vect(), u2*lepton2.Vect()};
  Double_t m[4] = {DaughterMass[0], DaughterMass[1], 0., 0.};

  Double_t scale = 1.;                           // common scale factor, found with Newton steps
  for (Int_t it=0; it<20; it++) {
    Double_t f  = -mass;                         // energy sum minus parent mass
    Double_t df = 0.;                            // derivative with respect to scale
    for (Int_t k=0; k<4; k++) {
      Double_t E = sqrt(scale*scale*p[k].Mag2() + m[k]*m[k]);
      f += E;
      if (E > 0.) df += scale*p[k].Mag2()/E;     // E = 0 if u is so small that the momentum underflows
    }
    if (fabs(f) < 1e-12*mass) break;
    scale -= f/df;
  }
  lepton1.SetVectM(scale*p[0],m[0]);
  lepton2.SetVectM(scale*p[1],m[1]);
  photon1.SetVectM(scale*p[2],0.);
  photon2.SetVectM(scale*p[3],0.);

  lepton1.Boost(boost);
  lepton2.Boost(boost);
  photon1.Boost(boost);
  photon2.Boost(boost);
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
bool Decay::TwoBodyDecayAnisotropic(TLorentzVector &parent, 
                                    TLorentzVector &daughter1, 
                                    TLorentzVector &daughter2,
                                    Double_t lambda=1.){
//
// Anisotropic two body decay of parent into two particles
// with a (1 + lambda Cos(theta)^2)
//
// input:  parent 4 vector
// output: daughter1 &2 4 vector 
//
// Axel Drees 7/31/2025  - addapted from TwoBodyDecay 
//
  TRandom3 &randy = HELIOSRandom();              // Random Generator
  Double_t pi = 3.1415926536;                  // define pi
  Double_t px,py,pz,E1,E2,p;                   // define generic 4 vector component 
  Double_t mass = parent.M();                  // mass of parent particle
  Double_t m1 = daughter1.M();                 // mass of decay particle 1 
  Double_t m2 = daughter2.M();                 // mass of decay particle 2
  TVector3 boost = parent.BoostVector();       // boost vector of parent particle
//
// decay in rest frame 
//
  E1 = (mass*mass - m2*m2 + m1*m1)/2/mass;      // energy of daughter 1
  E2 = mass-E1;                                 // energy of daugther 2
  p  = sqrt((E1+m1)*(E1-m1));                   // momemtum in rest frame
  Double_t phi = randy.Uniform(0.,2.*pi);       // phi random from 0. to 2pi
  Double_t costheta;                            // generate cos(theta)
  do {costheta = (randy.Uniform(-1,1));}
  while ((1.0+lambda*costheta*costheta)<(randy.Uniform(0.,2.0)));
  Double_t sintheta = sqrt((1+costheta)*(1-costheta)); // calculate sin(theta)
  pz = p*costheta;                              // longitudinal momentum
  px = p*sintheta*cos(phi);                     // transverse momentum x component
  py = p*sintheta*sin(phi);                     // transverse momentum y component
  daughter1.SetPxPyPzE(px,py,pz,E1);            // set 4 vector of 1 decay particle
  daughter2.SetPxPyPzE(-px,-py,-pz,E2);         // set 4 vector of 2 decay particle in opposit direction
  if (mass-E1-E2 != 0) {
    cout << "------------ bad energy balance " << mass-E1-E2 << endl;
    return false;
  }
  if (parent.P()>0.001) {
     daughter1.Boost(boost);                     // boost with parent momentum
     daughter2.Boost(boost);                     // boost with parent momentum
  }
  return true;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////////
void Decay::DalitzDecay(TLorentzVector &parent, TLorentzVector &decay1, TLorentzVector &decay2, TLorentzVector &decay3){
//
// Isotropic two body decay of parent into photon and virtual photon, followed by two body decay of virtual photon 
//
// input:  parent              4 vector
// output: decay particle 3    4 vector must have E = mass p=0
//         decay particle 1&2  4 vector of electron and positron, must have E = mass electron and p=0
//         MassDistribution    - function with mass distribution for Dalitz ee pair
// 
// output: parent and decay    4 vectors
//
// The decay is calculated in several seps
//
//   1. determine mass of ee pair using MassDistribution
//   2. decay parent at rest into lepton pair and decay3 (isotropic)
//   3. decay lepton pair in its rest frame with 1 + lambda cos^2(theta) (only for photon as decay3)
//      theta is the helicity angle: angle of the lepton relative to the pair direction in the
//      parent rest frame. The z-axis is rotated onto the pair direction and the leptons are boosted
//      with the pair velocity in the parent rest frame.
//   4. boost all three decay particles with the parent momentum into the lab frame
//
// Axel Drees 11/16/2019
//            7/31/2025        add anisotropy for gee decays (taken from exodus)
//            12/20/2026       angular distribution now in helicity frame (pair direction in parent rest
//                             frame), before the pair direction in the lab frame was used as axis
//
  TRandom3 &randy = HELIOSRandom();                     // Random Generator
  double pairMass=0;
  double mass = parent.M();
  double m1 = decay1.M();
  double m2 = decay2.M();
  TLorentzVector leptonPair,leptonPairCM,parentCM;
  TVector3 parentBoost = parent.BoostVector();        // boost vector of parent particle
//
// mass of ee pair
  TF1 *h = GetMassFunction();                         // get leptonPair mass distribution

  do { pairMass = h->GetRandom(); } while ((pairMass>=mass || pairMass<=m1+m2));

  leptonPairCM.SetPxPyPzE(0.,0.,0.,pairMass);       // set leptonPair lorentz vector
  leptonPair.SetPxPyPzE(0.,0.,0.,pairMass);         // set leptonPair lorentz vector
  if(debug) std::cout << "pair mass: generated " << pairMass;

// decay parent->decay3 leptonPair in the parent rest frame
  parentCM.SetPxPyPzE(0.,0.,0.,mass);
  TwoBodyDecay(parentCM,leptonPair,decay3);

//
// decay lepton pair first, decay1, decay 2 are in the rest fram of the leptonpair
  if (decay3.M()<0.01) {
     double beta_square = 1.0 - 4.0*(m1*m1)/(pairMass*pairMass);
     double lambda      = beta_square/(2.0-beta_square);
     TwoBodyDecayAnisotropic(leptonPairCM,decay1,decay2,lambda);
  }else{
     TwoBodyDecay(leptonPairCM,decay1,decay2);
  }
//
  if(debug) std::cout << " \t mass after decay " << (decay1+decay2).M() << " \t pair pt  " << (decay1+decay2).Pt() << std::endl;
//
// rotate z-axis onto pair direction and boost decay1 and decay 2 into the parent rest frame
  TVector3 boost = leptonPair.BoostVector();      // boost vector of lepton pair in parent rest frame
  TVector3 direction = leptonPair.Vect().Unit();  // direction of lepton pair in parent rest frame
  TVector3 rotated = decay1.Vect();               // rotate decay1
  rotated.RotateUz(direction);
  decay1.SetVect(rotated);
  decay1.Boost(boost);
  rotated = decay2.Vect();                        // rotate decay2
  rotated.RotateUz(direction);
  decay2.SetVect(rotated);
  decay2.Boost(boost);
//
// boost all decay particles into the lab frame
  decay1.Boost(parentBoost);
  decay2.Boost(parentBoost);
  decay3.Boost(parentBoost);
  leptonPair.Boost(parentBoost);

  if(debug) std::cout << " \t mass after boost " << (decay1+decay2).M() << " \t pair pt  " << (decay1+decay2).Pt() << std::endl;       
  if(debug) parent.Print();
  if(debug) (decay1+decay2+decay3).Print();                   
  if(debug) decay3.Print();                   
  if(debug) decay1.Print();
  if(debug) decay2.Print();
  if(debug) leptonPair.Print(); 
  if(debug) (decay1+decay2).Print();      
}
/////////////////////////////////////////////////////////////////////////////////////////////////////////////
void Decay::ThreeBodyDecay(TLorentzVector &parent, TLorentzVector &daughter1, TLorentzVector &daughter2, TLorentzVector &daughter3){
//
// Isotropic three body decay of parent into three particles
//
// input:  parent 4 vector
// output: daughter1&2&3 4 vector 
//
// Axel Drees 11/11/2022 - based on EXODUS code, also check PDG chaper on kinematics
//
  TRandom3 &randy = HELIOSRandom();                     // Random Generator
  Double_t mp = parent.M();                           // parent mass
  Double_t md[3];                                     // 3 daughter masses
  md[0] = daughter1.M();
  md[1] = daughter2.M();
  md[2] = daughter3.M();

  TVector3 boost = parent.BoostVector();              // boost vector of parent particle

  Double_t m12,m13;                                   // invariant mass of daugther 1&2 and 1&3 pairs
  Double_t m12lo = pow(md[0]+md[1], 2);               // min. mass^2 for daughters 1&2
  Double_t m12hi = pow(mp-md[2], 2);                  // max. mass^2 for daugthers 1&2
  Double_t m13lo = pow(md[0]+md[2], 2);               // dito daughters 1&3 
  Double_t m13hi = pow(mp-md[1], 2);
  
  Double_t t1, t2, t3, e1s, e3s, m13min, m13max;      // temp variables
  while (true) {                                      // populate Dalitz plot randomly in allowed region
                                                      // see PDG chapter on Kinematics
    m12 = sqrt(randy.Uniform(m12lo,m12hi));           // start with random value m12lo<m12<m12hi
    m13 = sqrt(randy.Uniform(m13lo,m13hi));           // dito m13
    e1s = (m12*m12+md[0]*md[0]-md[1]*md[1])/(2.0*m12);// used to calculate boundary of dalitz plot
    e3s = (mp*mp-m12*m12-md[2]*md[2])/(2.0*m12);  
    t1 = e1s*e1s-md[0]*md[0];                         // used to calculate min/max m13
    t2 = e3s*e3s-md[2]*md[2];
    t3 = pow(e1s+e3s,2);
    m13max = sqrt(t3 - pow(sqrt(t1)-sqrt(t2),2));     // maximum energy for 1&3 given m12
    m13min = sqrt(t3 - pow(sqrt(t1)+sqrt(t2),2));     // minimum energy for 1&3 given m12
    if( m13<=m13max && m13>=m13min ) break;           // found a valid m12 m13 combimation
  }

                                                    // generate daughter 3 in restframe of parent
  Double_t Ed3 = (mp*mp + md[2]*md[2] - m12*m12)/(2.0*mp);   // calculate energy of daughter 3
  Double_t pd3 = sqrt((Ed3+md[2])*(Ed3-md[2]));              // calculate momentum of daughter 3
  
  Double_t phi = randy.Uniform(0.,2*pi);              // phi random from 0. to 2pi
  Double_t z   = randy.Uniform(-1.,1.);               // z used to calculate theta 
  Double_t theta = acos(z);                           // so that each angle in 4pi is equaly likely
  Double_t pz = pd3*cos(theta);                       // longitudinal momentum
  Double_t px = pd3*sin(theta)*cos(phi);              // transverse momentum x component
  Double_t py = pd3*sin(theta)*sin(phi);              // transverse momentum y component
  daughter3.SetPxPyPzE(px,py,pz,Ed3);                 // set 4 vector of 3 decay particle
  daughter3.Boost(boost);                             // boost with parent momentum

  TLorentzVector temp = parent-daughter3;             // 4 vector of daughter 1&2 system with mass m12

//
// generate daughter 1 & 2 as two body decay of (parent-daughter3)
  TwoBodyDecay(temp,daughter1,daughter2);

  if(debug) {
    std::cout << std::endl;
    std::cout << " 3 body: " << " daughter3 "; daughter3.Print(); 
    std::cout << " 3 body: " << " m12 " << m12 << " " << temp.M() << std::endl;
    std::cout << " 3 body: " << " daughter1 "; daughter1.Print(); 
    std::cout << " 3 body: " << " daughter1 "; daughter1.Print(); 
    std::cout << " 3 body: " << " daughter2 "; daughter2.Print(); 
    TLorentzVector mom = daughter1+daughter2+daughter3;
    std::cout << " 3 body: " << " parent mass " << parent.M() << "    " << mom.M() << std::endl;
    std::cout << " 3 body: " << " parent      "; parent.Print(); 
    std::cout << " 3 body: " << " mom         "; mom.Print(); 
    std::cout << std::endl;
  }

}

/////////////////////////////////////////////////////////////////////////////////////////////////////////////
void Decay::SetMassDistributions(){
//
// define TF1's used to sample mass for various decays including
//
//     - virtual photon mass from Dalitz Decays
//     - short lived resonances omega, phi J/psi etc
//     - longer lived rho meson
//
//
//
//   
  Double_t c1 = 2*alpha/3/pi;                         // constant factor
  
  if (DecayName == "pi0->gee") {
      MassFunction = new TF1(DecayName,f_pi0Dalitz,2.*eMass,pi0Mass);

  } else if (DecayName == "eta->gee") {
      MassFunction = new TF1(DecayName,f_etaDalitz,2.*eMass,etaMass);
  } else if (DecayName == "eta->gmm") {
      MassFunction = new TF1(DecayName,f_etaDalitz2,2.*muMass,etaMass);

  } else if (DecayName == "etap->gee") {
      MassFunction = new TF1(DecayName,f_etapDalitz,2.*eMass,etapMass);
  } else if (DecayName == "etap->gmm") {
      MassFunction = new TF1(DecayName,f_etapDalitz2,2.*muMass,etapMass);

  } else if (DecayName == "etap->rho0g") {
      MassFunction = new TF1(DecayName,f_etapRho0g,2.*piMass,etapMass);

  } else if (DecayName == "omega->pi0ee") {
      MassFunction = new TF1(DecayName,f_omegaDalitz,2.*eMass,omegaMass-pi0Mass);

  } else if (DecayName == "omega->ee") {
      MassFunction = new TF1(DecayName,f_omegaee,2.*pi0Mass,2*omegaMass); 

  } else if (DecayName == "omega->pi0mm") {
      MassFunction = new TF1(DecayName,f_omegaDalitz2,2.*muMass,omegaMass-pi0Mass);
  } else if (DecayName == "omega->mm") {
      MassFunction = new TF1(DecayName,f_omegamm,2.*pi0Mass,2*omegaMass); 

  } else if (DecayName == "g->ee") {
      MassFunction = new TF1(DecayName,f_gee,2.*eMass,vphotonMass); 

  } else if (DecayName == "rho0->ee") {
      MassFunction = new TF1(DecayName,f_rho0ee,2.*piMass,2*rho0Mass); 
  } else if (DecayName == "rho0->mm") {
      MassFunction = new TF1(DecayName,f_rho0mm,2.*piMass,2*rho0Mass);

  } else if (DecayName == "phi->ee") {
      MassFunction = new TF1(DecayName,f_phiee,2.*pi0Mass,2*phiMass); 
  } else if (DecayName == "phi->mm") {
      MassFunction = new TF1(DecayName,f_phimm,2.*pi0Mass,2*phiMass); 
  }
}

