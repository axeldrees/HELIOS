////// DecayAuxilliaryFunctions.h ///////////////////////////////////////////////////////////////////////////////////////
//
// Auxiliary functions used in Class Decays  
//
// mass distributions functions use to define TF1's for Dalitz Decays: 
//
// f_pi0Dalitz           ee Dalitz
// f_etaDalitz 
// f_etapDalitz 
// f_omegaDalitz 
// f_etaDalitz2          mumu Dalitz
// f_etapDalitz2 
// f_omegaDalitz2 
//
// mass distributions functions used to define TF1's for 2 body decays with finite width:
//
// f_gee
// f_omegaee
// f_rho0ee
// f_phiee
// f_omegamm
// f_rho0mm
// f_phimm
//
// mass distribution of the rho0 in eta' -> rho0 gamma:
//
// f_etapRho0g
//
// Support functions:
// 
// KrollWada:        is a generalized Kroll Wada Function for p -> o e+e-, where p is the parent 
//                   and o is the "other" particle. For o being a photon this will be the well 
//                   known Kroll Wada distribution. 
//
// BreitWigner:      Breit-Wigner parameterisation of resonances.
//
// GounarisSakurai:  Generalized (relativistic) Breit-Wigner function, commonly used for all 2 body
//                   decays with finite width, times lepton phase space sqrt(1-4ml^2/m^2)(1+2ml^2/m^2).
//                   Mass dependent p-wave width from the dominant hadronic decay into 2 hadrons of mass mh
//                   Gamma(m) = Gamma0 m0/m ((m^2/4-mh^2)/(m0^2/4-mh^2))^3/2, Gamma = 0 below 2 mh
//                   rho: mh = m_pi and pi+pi- phase space factor (1-4 m_pi^2/m^2)^3/2
//                   phi: mh = m_K
//                   omega: constant width (narrow, dominant decay is 3 body)
//
// EMTFormFactor:    Lepton G parameterization of Electro Magnetic Tranition Form Factor in
//                   Dalitz decays |F|^2 = (1-b m^2)^-2, b = 1/Lambda^2 in GeV^-2 (see PDG.h).
//
// rho0 line shape:  GounarisSakurai x (m T)^3/2 exp(-m/T), T = T_rho0_ll (NA60)
//
// eta' -> rho0 gamma: vacuum line shape of rho -> pi+pi-, the eta' decays outside of the medium
//                   dGamma/dm = k^3 q^3 / ((m0^2-m^2)^2 + m0^2 Gamma(m)^2), 2 m_pi < m < m_eta'
//                   k = (m_eta'^2-m^2)/(2 m_eta') photon and q = sqrt(m^2/4-m_pi^2) pion momentum
//                   no Boltzmann factor, rho-omega interference and box anomaly are not included
//                   e+e- pairs from this decay are part of eta' -> gamma e+e- (f_etapDalitz, formfactor
//                   with the rho pole). Do not add rho0 -> ee for the rho0 from this decay
//
// all distributions are used as shapes only, normalization is arbitrary
//
// Axel Drees 8/30/2021
// expanded   9/9/2021
// muon decays added 3/18/2022
// bug fix 3/2 -> 1.5 8/1/2025
// 12/20/2026 code review: 3/2 -> 1.5 applied to f_rho0ee and f_rho0mm (integer division gave exponent 1),
//            mass dependent width in GounarisSakurai used ml instead of ml^2 in denominator
//            12/20/2026 mass dependent width now uses the hadronic decay threshold (pi for rho, K for phi)
//            instead of the lepton mass, pipi phase space factor only for rho (was applied to omega
//            and phi with m_pi0), pi0 formfactor slope from PDG (see PDG.h)
// 12/30/2026 f_etapRho0g added, returned 0 before
//
#ifndef Aux_h
#define Aux_h

#include "PDG.h"

// generalized Kroll Wada function 
double KrollWada(const double mll, const double mp, const double ml, const double mo=0)
//
// mll  = lepton pair mass
// mp   = parent mass
// ml   = lepton mass
// mo   = other decay particle mass - default 0 for photon
{
  Double_t val = 0;
  Double_t c1 = 2.*alpha/3./pi;

  Double_t q = pow(mll/mp,2.);
  Double_t eps = pow(ml/mp,2.);
  Double_t delta = pow(mo/mp,2.);

  Double_t f = (1.+q/(1.-delta))*(1.+q/(1.-delta)) - 4.*q/(1.-delta)/(1.-delta); 
  val = 2.*c1/mll *  pow(f,1.5) * sqrt(1.-4.*eps/q) * (1.+2.*eps/q);
  return val;
}
// short lived resonances
//
// mll    = lepton pair mass
// mp     = resonance pole mass
// Gp     = total width at the pole
// ml     = lepton mass
// mh     = mass of the hadrons in the dominant 2 body decay (pi for rho, K for phi), defines the
//          p-wave mass dependence of the width Gamma(m) = Gp mp/m (q(m)/q(mp))^3, q = sqrt(m^2/4-mh^2),
//          Gamma = 0 below 2 mh; mh <= 0 gives a constant width (used for the narrow omega)
// pipi   = true: multiply by the pi+pi- phase space factor (1-4 m_pi^2/m^2)^3/2 (rho line shape),
//          returns 0 below 2 m_pi
double GounarisSakurai(const double mll, const double mp, const double Gp, const double ml,
                       const double mh = 0., const bool pipi = false)
{
  Double_t value = 0.;
  Double_t eps = pow(ml/mll,2.);
  if (4.*eps >= 1.) return 0.;                                       // below lepton pair threshold

  Double_t Gamma = Gp;                                               // mass dependent width
  if (mh > 0.) {
    Double_t q2  = mll*mll/4.-mh*mh;
    Double_t q2p = mp*mp/4.-mh*mh;
    Gamma = (q2 > 0.) ? Gp*mp/mll * pow(q2/q2p,1.5) : 0.;
  }

  value = sqrt(1.-4.*eps)*(1.+2.*eps);
  if (pipi) {
    Double_t delta = pow(piMass/mll,2.);
    if (4.*delta >= 1.) return 0.;
    value = value * pow((1.-4.*delta),1.5);
  }
  value = value / (pow((mp*mp-mll*mll),2.) + mp*mp*Gamma*Gamma);
  return value;

  }
double BreitWigner(const double mll, const double mp, const double Gp, const double ml)
{ 
  Double_t value = 0;
  value = Gp / ( pow(mll-mp ,2.) + Gp*Gp/4.);
//  std::cout << mll << "   " << Gp << "  "  << mp << "   " << pow(mll-mp,2) << "  " << Gp*Gp/4 << "   " << value << std::endl;
  return value;
}

// Electro magnetic Transition Form Factor
double EMTFormFactor(const double mee, const double b)
{
  Double_t value = pow(1.0/(1.0-b*mee*mee),2.);
  return value;

}
// Mass distributions used in Decays to define TF1's  
//
// Virtual photon
  double f_gee(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,vphotonMass,eMass);
  return y; 
}

// Dalitz Decay functions for individual decays including formfactors
double f_pi0Dalitz(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,pi0Mass,eMass) * EMTFormFactor(mll,b_pi0_Dalitz);
  return y; 
}
//
double f_etaDalitz(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,etaMass,eMass) * EMTFormFactor(mll,b_eta_Dalitz);
  return y; 
}
double f_etaDalitz2(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,etaMass,muMass) * EMTFormFactor(mll,b_eta_Dalitz);
  return y; 
}
//
// taken from EXODUS code
double f_etapDalitz(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,etapMass,eMass) * pow(0.764, 4) 
             / (pow( pow(0.764, 2.) - mll*mll, 2) + pow(0.1020*0.764, 2.));
  return y; 
}
double f_etapDalitz2(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,etapMass,muMass) * pow(0.764, 4) 
             / (pow( pow(0.764, 2.) - mll*mll, 2) + pow(0.1020*0.764, 2.));
  return y; 
}
//
double f_omegaDalitz(Double_t *x, Double_t *p) {
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,omegaMass,eMass,pi0Mass) *  EMTFormFactor(mll,b_omega_pi0ll);
  return y; 
}
double f_omegaDalitz2(Double_t *x, Double_t *p) {
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
  Double_t mll=x[0];
  Double_t y = KrollWada(mll,omegaMass,muMass,pi0Mass) *  EMTFormFactor(mll,b_omega_pi0ll);
  return y; 
}
double f_omegaee(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
//  Double_t y = BreitWigner(x[0],omegaMass,omegaWidth,eMass);
  Double_t y = GounarisSakurai(mll,omegaMass,omegaWidth,eMass);
  return y; 
}
double f_omegamm(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
//  Double_t y = BreitWigner(x[0],omegaMass,omegaWidth,eMass);
  Double_t y = GounarisSakurai(mll,omegaMass,omegaWidth,muMass);
  return y; 
}
double f_rho0ee(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
//  Double_t y = BreitWigner(x[0],omegaMass,omegaWidth,eMass);
  Double_t y = GounarisSakurai(mll,rho0Mass,rho0Width,eMass,piMass,true)
               * pow(mll*T_rho0_ll,1.5) * exp(-mll/T_rho0_ll);
  return y; 
}
double f_rho0mm(Double_t *x, Double_t *p) {
  Double_t mll=x[0];
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
//  Double_t y = BreitWigner(x[0],omegaMass,omegaWidth,eMass);
  Double_t y = GounarisSakurai(mll,rho0Mass,rho0Width,muMass,piMass,true)
               * pow(mll*T_rho0_ll,1.5) * exp(-mll/T_rho0_ll);
  return y; 
}
double f_phiee(Double_t *x, Double_t *p) {
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
//  Double_t y = BreitWigner(x[0],omegaMass,omegaWidth,eMass);
  Double_t y = GounarisSakurai(x[0],phiMass,phiWidth,eMass,KMass);
  return y; 
}
double f_phimm(Double_t *x, Double_t *p) {
//  std::cout << " ----------- " << x[0] << " " << p[0] << " " << p[1] << " " << p[2] << std::endl;
//  Double_t y = BreitWigner(x[0],omegaMass,omegaWidth,eMass);
  Double_t y = GounarisSakurai(x[0],phiMass,phiWidth,muMass,KMass);
  return y; 
}
// rho0 mass in eta' -> rho0 gamma, vacuum line shape of rho -> pi+pi- times photon phase space k^3
double f_etapRho0g(Double_t *x, Double_t *p) {
  Double_t m=x[0];
  if (m >= etapMass) return 0.;
  Double_t k = (etapMass*etapMass-m*m)/2./etapMass;                  // photon momentum in eta' rest frame
  Double_t y = pow(k*m,3.) * GounarisSakurai(m,rho0Mass,rho0Width,0.,piMass,true);  // m^3 (1-4 m_pi^2/m^2)^3/2 = 8 q^3
  return y; 
}


#endif 