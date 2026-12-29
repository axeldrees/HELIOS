//// Hadron2026.h ////////////////////////////////////////////////////////////////////////////////////////
//
// pi0, eta, omega, rho0, eta', phi, J/psi and psi' spectra at sqrt(s_NN) = 200 GeV with systematic uncertainties, used as weights
//
// all parameters are in this file, no data files and no other packages are needed
//
//   Hadron2026 h("AuAu","0-20");               system and centrality, "MB" is min. bias (default)
//
//       "pp"    MB
//       "pAl"   MB, 0-20, 20-40, 40-60, 60-72
//       "pAu"   MB, 0-20, 20-40, 40-60, 60-84
//       "dAu"   MB, 0-20, 20-40, 40-60, 60-88
//       "HeAu"  MB, 0-20, 20-40, 40-60, 60-88          3He+Au
//       "CuCu"  MB, 0-10, 10-20, 20-40, 40-60
//       "CuAu"  MB, 0-10, 0-20, 10-20, 20-40, 40-60, 60-90
//       "AuAu"  MB, 0-20, 20-40, 40-60, 60-92, 0-10, 10-20, ..., 70-80, 80-92
//
//   functions of pt, opt is the number of sigma: 0 central value, +1 upper, -1 lower systematic uncertainty
//
//       h.Pi0(pt,opt)                          invariant yield 1/(2 pi pt) d2N/dptdy per event, same as Hagedorn()
//       h.Eta(pt,opt)  h.Omega(pt,opt)  h.Etap(pt,opt)  h.Phi(pt,opt)  h.Jpsi(pt,opt)  h.Psip(pt,opt)
//                                              p+p is the invariant cross section in mb/GeV^2, not a yield
//                                              no branching ratios included
//       h.EtaPi0(pt,opt)  h.OmegaPi0(pt,opt)   ratio to the pi0, uncertainty of the ratio only
//       h.Rho(pt,opt)  h.RhoPi0(pt,opt)        rho0, 1.4 x omega, 30% uncertainty, 0 in A+A
//       h.PhiPi0(pt,opt)                       ratio to the pi0, uncertainty of the phi only
//       h.PsipJpsi(pt,opt)                     psi'/J/psi, uncertainty of the ratio only
//       h.JpsiRAB(pt,opt)                      J/psi nuclear modification factor relative to p+p, 42 mb, uncertainty of R_AB only
//       h.Weight(ID,pt,opt)                    d2N/dptdy, for particles generated flat in pt, same as HagedornYield()
//                                              ID is the PDG ID: pi0ID, etaID, omegaID, rho0ID, etapID, phiID, jpsiID, psipID or particle.ID()
//       h.WeightVaried(ID,pt,npi,nratio,nnorm) same, the three parts of the uncertainty are moved separately
//                                              npi: pi0 spectrum, nratio: eta/pi0, omega/pi0 or rho0/omega, nnorm: eta'/eta
//                                              phi, J/psi, psi': npi: phi or p+p J/psi, nratio: J/psi R_AB, nnorm: psi'/J/psi
//       h.RelErr(ID,pt)                        relative uncertainty of the spectrum, all parts in quadrature
//       h.YieldTF1(name,ID,ptmax,ptmin,opt)    d2N/dptdy as TF1, for example for GetRandom()
//
//   example:   Hadron2026 h("AuAu","0-20");
//              eta.GenerateP(pt_min,pt_max);
//              eta.SetWeight(h.Weight(eta.ID(),eta.Pt())/float(nevt));             // upper: h.Weight(eta.ID(),eta.Pt(),1.)
//
//   The uncertainty of the pi0 spectrum is common to pi0, eta, omega, rho0 and eta', the one of eta/pi0 to eta and eta'. To vary the sum of all
//   mesons, for example the decay photons, move one part at a time for all of them with WeightVaried and add the changes in quadrature
//   The phi is independent of the other mesons. The J/psi and psi' have the p+p J/psi and R_AB in common. Vary these two groups separately
//
// parameterizations
//   pi0      Hagedorn function fit to PHENIX pi0, PHENIX, STAR and BRAHMS charged pions, 12/26/2026, PHENIX sets the scale
//            uncertainty: total band of the fits, in tables versus pt, linear in ln(pt), constant outside of 0.2 to 25 GeV/c
//            p+Au includes PHENIX charged pions that are not published
//   eta/pi0  0.523 (1-exp[-(pt/2.07)^1.07]) x flow correction, note on eta/pi0, 12/26/2026
//            flow correction from K/pi in Au+Au as function of Npart. Not used for p+p, p+A, d+A and 3He+Au
//            used with Npart also for Cu+Cu and Cu+Au, this is an assumption, there it was not compared to K/pi
//            Npart is outside of the range of the note, 15 to 350, for Au+Au 70-80, 80-92% and Cu+Au 60-90%
//            MB: effective Npart that gives the average of the classes weighted with their pi0 yield, better than 0.3%
//   omega/pi0  R (1-exp[-(pt/p0)^n]), R = 0.80+-0.08, p0 = 1.59+-0.36 GeV/c, n = 1.51+-0.14, note on omega/pi0
//            same for all systems
//   rho0/pi0 1.4 x omega/pi0, p+p, p+A, d+A and 3He+Au, 30% uncertainty of the factor
//            1.38 +- 0.18 +- 0.19 (normalization) from STAR p+p 5-15 GeV/c, PRL 108, 072302, 1.7 +- 0.3 below 3 GeV/c, PRL 92, 092301
//            d+Au, PRC 78, 044906: 1.0 to 2.0 depending on pt and centrality, 1.6 to 1.9 in MB, STAR rho0 / pi0 and omega of this file
//            Cu+Cu, Cu+Au and Au+Au: 0 in all centralities, the rho is regenerated many times and does not belong in the cocktail
//   eta'     mt scaled from the eta: Etap(pt) = 0.46 Eta(pt'), pt' = sqrt(pt^2 + m_eta'^2 - m_eta^2)
//            eta'/eta = 0.46+-0.16 at high pt, from eta'/pi0 = 0.225 and eta/pi0 = 0.487
//            not the ratio of Etap_to_Pi0 and Eta_to_Pi0 in PDG.h, which is 0.51
//   phi      Hagedorn function A [exp(-a x-b x^2) + x/p0]^n, x = mt-m, HagedornMtM, fitted to the phi data of each class
//            PHENIX and STAR in p+p, p+Al, p+Au, d+Au, 3He+Au, Cu+Cu, Cu+Au and Au+Au. n is taken from the pi0 of the same class
//            PHENIX sets the scale, STAR constrains the shape with free normalization: x1.25 p+p, x1.3-1.5 d+Au, x1.4-1.75 A+A
//            classes with data below 0.6 GeV/c (p+p, d+Au, Cu+Cu 0-60%, Au+Au 0-80%): fitted alone
//            other classes: a and b constrained by all classes, a = 0.147 + 0.081 ln(Npart/2), b = 0.055
//                           the difference to the fit without this constraint is part of the uncertainty
//            Au+Au 0-20, 20-40, 40-60: average of the 10% classes. Au+Au 60-70, 70-80: STAR data only, divided by 1.60
//            classes without data (p+Al 40-60, 60-72, p+Au 40-60, 60-84, Cu+Au 0-10, 10-20, 60-90, Au+Au 80-92):
//                           shape of the class that contains it, yield scaled with Npart
//            uncertainty: fit including 10% PHENIX normalization, constraint, and 8% p+p, 15% p+A, d+A, 3He+Au, 23% A+A
//                           for the difference between PHENIX and STAR. In a table versus pt, constant above 15 GeV/c
//   J/psi    p+p: dsigma/dy = 0.788 ub, invariant cross section 82.3 nb/GeV^2 [1+(pt/3.367)^2]^-4.723, no branching ratio
//            PHENIX sets the scale, STAR constrains the shape with free normalization: x0.84, x0.84 and x0.94 for the three sets
//            includes feed down and B decays, as measured
//            A+B = Ncoll/42 mb x p+p x R,   R is relative to this p+p curve
//            p+A, d+A, 3He+Au: R = 0.696 + 0.638 (1-exp[-(pt/3.66)^3]), no centrality dependence within uncertainties,
//                              from d+Au and p+Au data. Empirical form, same type as omega/pi0. The plateau is not a measured
//                              feature, the data do not distinguish it from a further rise or a return to 1 at high pt
//            A+A:              R = exp[-(Npart/241)^0.359] { [1+(pt/3.367)^2]/[1+(pt/3.367/1.019)^2] }^4.723
//                              from Au+Au and Cu+Cu data
//            Cu+Au, p+Al, 3He+Au have no mid-rapidity J/psi data here, interpolated, larger uncertainty
//   psi'     B ratio psi'/J/psi = 1.17% + 2.72% pt^2/(pt^2+1.658^2), PHENIX mid and forward rapidity, high pt constrained by CMS
//            A+B: times exp[-(Npart/123)^0.47], from PHENIX d+Au and STAR Ru+Ru, Zr+Zr, no pt dependence
//            there are no Au+Au data at 200 GeV, Npart > 137 is an extrapolation
//            phi, J/psi and psi' are described in the note on vector mesons, 12/29/2026
//
//   lowest pt with pion data: 0.2-0.3 GeV/c for p+p, d+Au, Cu+Cu, Au+Au, 0.5 GeV/c for p+Al, p+Au, 3He+Au, Cu+Au
//   range of the phi data: 0.1-7 GeV/c for p+p, d+Au, 0.45-7 for Cu+Cu, Au+Au, 1-7 for p+Al, p+Au, 3He+Au, Cu+Au
//   J/psi 0-13 GeV/c, psi' 0-6 GeV/c
//
// 12/27/2026
// 12/29/2026  phi, J/psi and psi' added
// 12/29/2026  rho0 added, p+p and small systems only
//
#ifndef Hadron2026_h
#define Hadron2026_h

#include <iostream>
#include <TF1.h>
#include <TMath.h>
#include <TString.h>

#include "PDG.h"
#include "KinematicDistributions.h"

const int Hadron2026_npt = 14;                                  // pt in GeV/c for the uncertainty of the pi0
const double Hadron2026_pt[Hadron2026_npt] = {0.2,0.28,0.4,0.5,0.65,0.9,1.3,2.,3.2,5.,8.,12.,18.,25.};

struct Hadron2026_Par {
  const char *sys, *cent;                                       // system and centrality
  double npart;                                                 // for the flow correction of eta/pi0, 0: no correction
  double par[5];                                                // A, a, b, p0, n of the Hagedorn function
  double err[Hadron2026_npt];                                   // relative uncertainty of the pi0 at Hadron2026_pt
};

const Hadron2026_Par Hadron2026_table[] = {
//   system  cent.   Npart   A          a         b         p0        n          relative uncertainty
    {"pp",   "MB",      0.0, {   317.91,  0.41000,  0.01740,  0.73810, -8.36930}, {.100,.106,.112,.116,.121,.126,.133,.140,.148,.156,.165,.172,.179,.184}},
    {"pAl",  "MB",      0.0, {   16.748,  0.21830,  0.14720,  0.69691, -8.23600}, {.314,.258,.204,.179,.161,.155,.153,.152,.150,.148,.145,.146,.150,.157}},
    {"pAl",  "0-20",    0.0, {   18.532,  0.24519,  0.13460,  0.74017, -8.30916}, {.310,.257,.207,.183,.167,.161,.158,.157,.155,.153,.150,.151,.157,.166}},
    {"pAl",  "20-40",   0.0, {   22.099,  0.20076,  0.17351,  0.66352, -8.11590}, {.326,.264,.206,.178,.161,.155,.152,.151,.149,.147,.144,.145,.151,.159}},
    {"pAl",  "40-60",   0.0, {   22.062,  0.19770,  0.15627,  0.64898, -8.13670}, {.302,.239,.176,.146,.125,.118,.115,.114,.113,.112,.108,.111,.120,.131}},
    {"pAl",  "60-72",   0.0, {   17.862,  0.22258,  0.18413,  0.62475, -8.03422}, {.346,.271,.199,.165,.142,.135,.132,.130,.128,.126,.121,.124,.135,.148}},
    {"pAu",  "MB",      0.0, {   23.852,  0.21590,  0.11106,  0.78875, -8.44859}, {.206,.177,.149,.135,.126,.121,.119,.116,.114,.112,.108,.108,.114,.121}},
    {"pAu",  "0-20",    0.0, {   35.528,  0.21767,  0.12268,  0.81947, -8.53457}, {.201,.170,.139,.124,.113,.108,.104,.100,.098,.095,.090,.092,.101,.113}},
    {"pAu",  "20-40",   0.0, {   27.554,  0.23765,  0.09559,  0.80575, -8.45024}, {.203,.173,.143,.129,.119,.115,.114,.111,.111,.109,.106,.107,.115,.127}},
    {"pAu",  "40-60",   0.0, {    33.05,  0.19034,  0.13156,  0.72854, -8.29233}, {.246,.217,.189,.177,.168,.164,.161,.157,.154,.152,.148,.147,.151,.157}},
    {"pAu",  "60-84",   0.0, {   20.681,  0.27863,  0.08324,  0.69094, -8.12712}, {.257,.221,.188,.174,.166,.164,.163,.163,.163,.161,.160,.161,.168,.177}},
    {"dAu",  "MB",      0.0, {    27.72,  0.27814,  0.07416,  0.83833, -8.51372}, {.073,.073,.074,.074,.074,.075,.075,.076,.076,.077,.077,.078,.078,.079}},
    {"dAu",  "0-20",    0.0, {   45.256,  0.25267,  0.08252,  0.88285, -8.65823}, {.129,.130,.130,.130,.130,.131,.131,.132,.133,.134,.134,.136,.142,.150}},
    {"dAu",  "20-40",   0.0, {   38.263,  0.26619,  0.08950,  0.82823, -8.45578}, {.146,.145,.145,.145,.144,.144,.144,.143,.143,.144,.143,.144,.149,.155}},
    {"dAu",  "40-60",   0.0, {   33.719,  0.26852,  0.10051,  0.77261, -8.31381}, {.173,.168,.164,.162,.160,.159,.157,.155,.154,.153,.150,.151,.155,.161}},
    {"dAu",  "60-88",   0.0, {   21.292,  0.29018,  0.08927,  0.72385, -8.20591}, {.205,.201,.198,.197,.196,.196,.195,.195,.194,.195,.193,.194,.199,.205}},
    {"HeAu", "MB",      0.0, {   23.971,  0.36249,  0.07311,  0.84579, -8.34558}, {.246,.206,.165,.145,.131,.126,.126,.125,.126,.125,.124,.126,.137,.150}},
    {"HeAu", "0-20",    0.0, {   44.975,  0.32783,  0.09071,  0.85680, -8.37791}, {.237,.197,.156,.136,.122,.117,.116,.116,.116,.116,.114,.118,.130,.144}},
    {"HeAu", "20-40",   0.0, {   37.373,  0.34434,  0.09886,  0.81942, -8.26489}, {.255,.212,.168,.147,.131,.125,.122,.120,.117,.115,.112,.115,.126,.140}},
    {"HeAu", "40-60",   0.0, {   30.897,  0.32671,  0.10335,  0.76848, -8.15725}, {.271,.217,.163,.137,.119,.114,.114,.114,.115,.115,.114,.120,.135,.151}},
    {"HeAu", "60-88",   0.0, {   22.873,  0.28017,  0.12006,  0.69432, -8.09511}, {.303,.254,.209,.189,.177,.174,.174,.174,.174,.175,.174,.179,.190,.204}},
    {"CuCu", "MB",     63.0, {    116.2,  0.59445,  0.12778,  0.73038, -8.01166}, {.132,.130,.129,.129,.129,.129,.129,.130,.132,.132,.143,.167,.200,.230}},
    {"CuCu", "0-10",   98.2, {   355.57,  0.59593,  0.19208,  0.71498, -7.97379}, {.121,.119,.118,.118,.118,.119,.119,.119,.121,.121,.122,.126,.132,.138}},
    {"CuCu", "10-20",  73.6, {   250.07,  0.57233,  0.13548,  0.73890, -8.06547}, {.135,.133,.132,.132,.132,.132,.133,.133,.135,.135,.147,.172,.205,.235}},
    {"CuCu", "20-40",  45.1, {   146.97,  0.56867,  0.09073,  0.74868, -8.07592}, {.145,.143,.142,.142,.142,.142,.143,.143,.145,.146,.158,.189,.232,.271}},
    {"CuCu", "40-60",  21.0, {   68.583,  0.47573,  0.00469,  0.83305, -8.47017}, {.162,.161,.160,.160,.160,.161,.161,.161,.162,.163,.169,.175,.182,.189}},
    {"CuAu", "MB",    104.0, {    619.8,  0.19027,  0.32482,  0.63797, -8.06673}, {.409,.320,.234,.193,.167,.160,.159,.159,.159,.159,.159,.161,.165,.170}},
    {"CuAu", "0-10",  177.2, {   3053.6,  0.04039,  0.42850,  0.60141, -8.11331}, {.458,.345,.229,.169,.129,.119,.117,.116,.116,.115,.115,.118,.125,.131}},
    {"CuAu", "0-20",  154.8, {   2372.5,  0.07859,  0.40328,  0.61136, -8.10392}, {.438,.329,.218,.160,.120,.109,.107,.107,.107,.106,.106,.110,.116,.123}},
    {"CuAu", "10-20", 132.4, {   1612.3,  0.14655,  0.35250,  0.63302, -8.10948}, {.408,.309,.208,.155,.118,.108,.106,.105,.105,.104,.104,.108,.115,.123}},
    {"CuAu", "20-40",  80.4, {   636.74,  0.25809,  0.27506,  0.66245, -8.05920}, {.381,.298,.216,.176,.150,.143,.142,.142,.142,.142,.142,.145,.151,.158}},
    {"CuAu", "40-60",  34.9, {   233.76,  0.32214,  0.17599,  0.68847, -8.10101}, {.351,.282,.215,.183,.162,.156,.155,.156,.157,.158,.157,.162,.170,.179}},
    {"CuAu", "60-90",   9.1, {   71.262,  0.32558,  0.11953,  0.69290, -8.21306}, {.429,.379,.335,.316,.304,.301,.300,.301,.301,.302,.302,.305,.313,.322}},
    {"AuAu", "MB",    194.5, {   559.45,  0.44350,  0.19395,  0.73065, -8.29727}, {.060,.064,.067,.069,.072,.075,.079,.083,.088,.092,.097,.101,.105,.108}},
    {"AuAu", "0-20",  281.0, {   1413.4,  0.44100,  0.25240,  0.72312, -8.31404}, {.050,.054,.059,.062,.065,.069,.074,.079,.085,.091,.097,.102,.107,.111}},
    {"AuAu", "20-40", 141.5, {   696.81,  0.41927,  0.17432,  0.74039, -8.28989}, {.041,.047,.052,.056,.061,.066,.072,.079,.087,.094,.102,.108,.115,.121}},
    {"AuAu", "40-60",  61.6, {   291.16,  0.40997,  0.11823,  0.73820, -8.22486}, {.055,.057,.060,.061,.063,.065,.068,.071,.074,.077,.081,.083,.086,.088}},
    {"AuAu", "60-92",  14.7, {   74.236,  0.36615,  0.08378,  0.72442, -8.23837}, {.074,.072,.070,.069,.068,.066,.065,.063,.060,.058,.056,.054,.052,.051}},
    {"AuAu", "0-10",  325.8, {   1708.9,  0.43048,  0.28082,  0.71566, -8.32770}, {.095,.087,.084,.084,.086,.087,.089,.091,.094,.096,.100,.104,.110,.115}},
    {"AuAu", "10-20", 236.1, {   1124.4,  0.44904,  0.21297,  0.73683, -8.31981}, {.060,.051,.048,.051,.056,.062,.068,.077,.086,.095,.105,.115,.126,.136}},
    {"AuAu", "20-30", 166.6, {   899.45,  0.41953,  0.20933,  0.71963, -8.24084}, {.080,.065,.060,.062,.066,.070,.074,.081,.089,.096,.104,.113,.125,.136}},
    {"AuAu", "30-40", 114.2, {   642.05,  0.39253,  0.19718,  0.71275, -8.19295}, {.087,.074,.066,.064,.066,.070,.074,.081,.089,.096,.104,.113,.125,.137}},
    {"AuAu", "40-50",  74.4, {   412.22,  0.38597,  0.15250,  0.71947, -8.19490}, {.084,.073,.067,.066,.068,.069,.070,.073,.077,.080,.083,.091,.103,.115}},
    {"AuAu", "50-60",  45.5, {   247.19,  0.39920,  0.11476,  0.71469, -8.16420}, {.084,.073,.067,.066,.068,.069,.070,.073,.077,.080,.084,.093,.109,.124}},
    {"AuAu", "60-70",  25.7, {   136.39,  0.40495,  0.09307,  0.70070, -8.10566}, {.098,.085,.076,.074,.072,.070,.068,.066,.065,.063,.061,.073,.097,.120}},
    {"AuAu", "70-80",  13.4, {   71.589,  0.33730,  0.06470,  0.72041, -8.25155}, {.098,.085,.076,.074,.072,.070,.068,.067,.066,.064,.063,.088,.133,.174}},
    {"AuAu", "80-92",   6.3, {   39.297,  0.32292,  0.05452,  0.72122, -8.45002}, {.098,.085,.076,.074,.072,.070,.068,.068,.067,.065,.067,.111,.179,.237}}
};
const int Hadron2026_n = sizeof(Hadron2026_table)/sizeof(Hadron2026_table[0]);

const int Hadron2026_nptphi = 11;                               // pt in GeV/c for the uncertainty of the phi
const double Hadron2026_ptphi[Hadron2026_nptphi] = {0,0.3,0.6,1,1.5,2,3,5,7,10,15};

struct Hadron2026_VMPar {                                       // phi, J/psi and psi'
  const char *sys, *cent;                                       // system and centrality, same order as Hadron2026_table
  double ncoll, npart;                                          // for the J/psi and psi'
  double par[5];                                                // phi: A, a, b, p0, n of the Hagedorn function versus mt-m
  double err[Hadron2026_nptphi];                                // relative uncertainty of the phi at Hadron2026_ptphi
};

const Hadron2026_VMPar Hadron2026_vmtable[Hadron2026_n] = {
//   system  cent.    Ncoll  Npart   A          a        b         p0       n        relative uncertainty
    {"pp",   "MB",      1.0,   2.0, {  0.24628,  0.2210,  0.0872,  1.1556, -8.3693}, {.16,.15,.13,.12,.12,.12,.12,.15,.20,.22,.22}},
    {"pAl",  "MB",      2.1,   3.1, { 0.014275,  0.1907,  0.0551,  1.1932, -8.2360}, {.43,.41,.36,.29,.23,.21,.20,.32,.40,.42,.42}},
    {"pAl",  "0-20",    3.4,   4.4, { 0.016351,  0.2126,  0.0550,  1.2624, -8.3092}, {.62,.59,.51,.40,.29,.22,.29,.57,.67,.69,.69}},
    {"pAl",  "20-40",   2.3,   3.3, { 0.020856,  0.1892,  0.0550,  1.1284, -8.1159}, {.98,.93,.79,.52,.27,.23,.29,.66,.77,.80,.80}},
    {"pAl",  "40-60",   1.8,   2.8, { 0.013105,  0.1701,  0.0550,  1.1785, -8.1367}, {.89,.84,.70,.48,.30,.25,.30,.64,.76,.79,.79}},
    {"pAl",  "60-72",   1.3,   2.3, { 0.010765,  0.1701,  0.0550,  1.1785, -8.1367}, {.89,.84,.70,.48,.30,.25,.30,.64,.76,.79,.79}},
    {"pAu",  "MB",      4.7,   5.7, { 0.027653,  0.2246,  0.0560,  1.2354, -8.4486}, {.23,.22,.21,.19,.18,.18,.18,.19,.21,.22,.22}},
    {"pAu",  "0-20",    8.2,   9.2, {  0.03429,  0.2517,  0.0550,  1.3300, -8.5346}, {.38,.35,.30,.23,.19,.19,.19,.22,.26,.28,.28}},
    {"pAu",  "20-40",   6.1,   7.1, { 0.026095,  0.2305,  0.0550,  1.2934, -8.4502}, {.46,.43,.35,.25,.19,.19,.19,.25,.33,.36,.36}},
    {"pAu",  "40-60",   4.4,   5.4, { 0.016158,  0.2031,  0.0550,  1.2692, -8.2923}, {.34,.32,.29,.24,.22,.21,.21,.24,.27,.28,.28}},
    {"pAu",  "60-84",   2.6,   3.6, { 0.010772,  0.2031,  0.0550,  1.2692, -8.2923}, {.34,.32,.29,.24,.22,.21,.21,.24,.27,.28,.28}},
    {"dAu",  "MB",      7.6,   8.5, { 0.021386,  0.3041,  0.0170,  1.4073, -8.5137}, {.21,.20,.18,.18,.17,.17,.17,.18,.25,.35,.39}},
    {"dAu",  "0-20",   15.1,  15.3, { 0.033114,  0.3497,  0.0390,  1.4098, -8.6582}, {.23,.22,.19,.18,.18,.17,.18,.19,.26,.31,.32}},
    {"dAu",  "20-40",  10.2,  11.1, { 0.024824,  0.3334,  0.0118,  1.4012, -8.4558}, {.22,.21,.19,.18,.18,.17,.17,.19,.27,.40,.46}},
    {"dAu",  "40-60",   6.6,   7.8, { 0.024909,  0.2065,  0.0733,  1.2586, -8.3138}, {.27,.25,.21,.18,.18,.18,.18,.21,.29,.33,.33}},
    {"dAu",  "60-88",   3.2,   4.3, { 0.020861,  0.2240,  0.0717,  1.0979, -8.2059}, {.28,.25,.21,.19,.18,.18,.18,.23,.35,.39,.40}},
    {"HeAu", "MB",     10.4,  11.4, { 0.048155,  0.2390,  0.0509,  1.2261, -8.3456}, {.25,.24,.22,.19,.18,.18,.18,.19,.21,.21,.21}},
    {"HeAu", "0-20",   22.3,  21.1, { 0.090999,  0.2887,  0.0550,  1.2305, -8.3779}, {.36,.34,.28,.22,.19,.18,.18,.21,.25,.26,.26}},
    {"HeAu", "20-40",  14.8,  15.4, { 0.067903,  0.2809,  0.0550,  1.2081, -8.2649}, {.35,.32,.28,.22,.19,.18,.18,.21,.24,.25,.25}},
    {"HeAu", "40-60",   8.4,   9.5, { 0.069134,  0.2315,  0.0550,  1.1080, -8.1572}, {.48,.44,.35,.24,.19,.18,.18,.26,.36,.39,.39}},
    {"HeAu", "60-88",   3.4,   4.6, { 0.017907,  0.2040,  0.0550,  1.1854, -8.0951}, {.30,.29,.25,.21,.19,.18,.18,.20,.23,.24,.24}},
    {"CuCu", "MB",     52.0,  63.0, {  0.19205,  0.4240,  0.0551,  1.1398, -8.0117}, {.34,.33,.30,.27,.26,.26,.26,.26,.27,.27,.27}},
    {"CuCu", "0-10",  182.7,  98.2, {  0.50785,  0.5194,  0.0460,  1.1362, -7.9738}, {.30,.29,.27,.26,.26,.26,.26,.28,.31,.32,.32}},
    {"CuCu", "10-20", 121.1,  73.6, {  0.45777,  0.4313,  0.0470,  1.1464, -8.0655}, {.28,.28,.27,.26,.26,.26,.26,.27,.30,.32,.32}},
    {"CuCu", "20-40",  61.6,  45.1, {     0.24,  0.3975,  0.0427,  1.1657, -8.0759}, {.30,.29,.27,.26,.26,.26,.26,.27,.31,.34,.34}},
    {"CuCu", "40-60",  22.1,  21.0, { 0.097225,  0.3121,  0.0377,  1.2506, -8.4702}, {.33,.31,.28,.26,.26,.26,.26,.28,.36,.43,.43}},
    {"CuAu", "MB",    108.0, 104.0, {  0.31856,  0.4552,  0.0547,  1.1489, -8.0667}, {.35,.34,.31,.27,.26,.26,.26,.26,.26,.26,.26}},
    {"CuAu", "0-10",  370.0, 177.2, {   1.0074,  0.5029,  0.0550,  1.1226, -8.1039}, {.37,.36,.33,.30,.28,.28,.28,.28,.28,.28,.28}},
    {"CuAu", "0-20",  313.0, 154.8, {  0.88006,  0.5029,  0.0550,  1.1226, -8.1039}, {.36,.35,.32,.28,.26,.26,.26,.26,.26,.26,.26}},
    {"CuAu", "10-20", 252.0, 132.4, {  0.75271,  0.5029,  0.0550,  1.1226, -8.1039}, {.37,.36,.33,.30,.28,.28,.28,.28,.28,.28,.28}},
    {"CuAu", "20-40", 129.0,  80.4, {  0.38643,  0.4583,  0.0550,  1.1549, -8.0592}, {.38,.36,.33,.28,.26,.26,.26,.26,.26,.26,.26}},
    {"CuAu", "40-60",  41.8,  34.9, {  0.20379,  0.3833,  0.0550,  1.1314, -8.1010}, {.33,.32,.30,.27,.26,.26,.26,.26,.27,.27,.27}},
    {"CuAu", "60-90",   7.6,   9.1, { 0.045642,  0.2996,  0.0550,  1.1530, -8.2131}, {.37,.36,.33,.30,.28,.28,.28,.28,.29,.30,.30}}, // Ncoll estimated from 60-80%
    {"AuAu", "MB",    257.8, 194.5, {  0.34879,  0.5072,  0.0550,  1.2567, -8.2973}, {.53,.50,.43,.34,.28,.26,.26,.26,.26,.26,.26}},
    {"AuAu", "0-20",  779.0, 281.0, {     1.09,  0.5357,  0.0646,  1.2094, -8.2849}, {.30,.29,.28,.27,.27,.27,.27,.28,.30,.31,.32}},
    {"AuAu", "20-40", 296.8, 141.5, {  0.46163,  0.4944,  0.0567,  1.2647, -8.2179}, {.29,.29,.27,.27,.27,.26,.26,.27,.29,.30,.30}},
    {"AuAu", "40-60",  90.7,  61.6, {  0.26353,  0.3906,  0.1071,  1.1834, -8.1845}, {.30,.29,.27,.27,.27,.26,.26,.27,.29,.29,.29}},
    {"AuAu", "60-92",  14.5,  14.7, { 0.058475,  0.3253,  0.0550,  1.2025, -8.2384}, {.67,.64,.55,.41,.29,.27,.27,.27,.30,.31,.31}},
    {"AuAu", "0-10",  955.4, 325.8, {   1.4059,  0.5063,  0.0960,  1.1786, -8.3277}, {.31,.30,.28,.27,.27,.27,.27,.28,.29,.29,.29}},
    {"AuAu", "10-20", 602.6, 236.1, {  0.78395,  0.5657,  0.0203,  1.2747, -8.3198}, {.30,.29,.27,.27,.27,.26,.26,.27,.31,.34,.34}},
    {"AuAu", "20-30", 373.8, 166.6, {  0.50097,  0.5035,  0.0474,  1.2912, -8.2408}, {.29,.29,.27,.27,.27,.26,.26,.27,.29,.30,.30}},
    {"AuAu", "30-40", 219.8, 114.2, {  0.42317,  0.4826,  0.0696,  1.2302, -8.1929}, {.29,.29,.27,.27,.26,.26,.26,.27,.29,.30,.30}},
    {"AuAu", "40-50", 120.3,  74.4, {  0.34382,  0.4161,  0.1043,  1.1775, -8.1949}, {.29,.29,.27,.27,.26,.26,.26,.27,.29,.29,.29}},
    {"AuAu", "50-60",  61.0,  45.5, {  0.18352,  0.3395,  0.1162,  1.1929, -8.1642}, {.30,.29,.28,.27,.27,.26,.26,.27,.29,.29,.29}},
    {"AuAu", "60-70",  28.5,  25.7, { 0.091404,  0.4245,  0.0083,  1.2454, -8.1057}, {.29,.28,.26,.26,.26,.26,.27,.37,.64,.90,1.00}},
    {"AuAu", "70-80",  12.4,  13.4, { 0.055023,  0.3557,  0.0867,  1.1178, -8.2515}, {.32,.30,.27,.26,.26,.26,.27,.45,.59,.62,.62}},
    {"AuAu", "80-92",   4.9,   6.3, { 0.025061,  0.3253,  0.0550,  1.2025, -8.2384}, {.68,.64,.56,.43,.31,.28,.29,.29,.32,.32,.32}}
};

class Hadron2026 {

public:

  Hadron2026(TString sys, TString cent="MB"){
    cent.ReplaceAll("%","");
    for (int i=0; i<Hadron2026_n; i++) if (sys==Hadron2026_table[i].sys && cent==Hadron2026_table[i].cent) { p = &Hadron2026_table[i]; v = &Hadron2026_vmtable[i]; }
    pp = sys=="pp";
    AA = sys=="AuAu" || sys=="CuCu" || sys=="CuAu";
    nojpsi = sys=="CuAu" || sys=="pAl" || sys=="HeAu";          // no mid-rapidity J/psi data
    if (p) return;
    std::cout << "ERROR Hadron2026: " << sys << " " << cent << " is not defined, all weights are 0. Defined are" << std::endl;
    for (int i=0; i<Hadron2026_n; i++) std::cout << "   " << Hadron2026_table[i].sys << " " << Hadron2026_table[i].cent << std::endl;
  }
  bool IsValid() const { return p!=0; }

// invariant yields
  double Pi0(double pt, double opt=0) const   { return Vary(Inv(pi0ID,pt),opt*RelErr(pi0ID,pt)); }
  double Eta(double pt, double opt=0) const   { return Vary(Inv(etaID,pt),opt*RelErr(etaID,pt)); }
  double Omega(double pt, double opt=0) const { return Vary(Inv(omegaID,pt),opt*RelErr(omegaID,pt)); }
  double Rho(double pt, double opt=0) const   { return Vary(Inv(rho0ID,pt),opt*RelErr(rho0ID,pt)); }
  double Etap(double pt, double opt=0) const  { return Vary(Inv(etapID,pt),opt*RelErr(etapID,pt)); }
  double Phi(double pt, double opt=0) const   { return Vary(Inv(phiID,pt),opt*RelErr(phiID,pt)); }
  double Jpsi(double pt, double opt=0) const  { return Vary(Inv(jpsiID,pt),opt*RelErr(jpsiID,pt)); }
  double Psip(double pt, double opt=0) const  { return Vary(Inv(psipID,pt),opt*RelErr(psipID,pt)); }

// ratios to the pi0
  double EtaPi0(double pt, double opt=0) const   { return p ? Vary(EtaPi0_pp(pt)*Rflow(pt),opt*ErrRatio(etaID,pt)) : 0.; }
  double OmegaPi0(double pt, double opt=0) const { return p ? Vary(OmegaPi0_fit(pt),opt*ErrRatio(omegaID,pt)) : 0.; }
  double RhoPi0(double pt, double opt=0) const   { return p && !AA ? Vary(rhoOmega*OmegaPi0_fit(pt),opt*ErrRatio(rho0ID,pt)) : 0.; }
  double PhiPi0(double pt, double opt=0) const   { double q = Inv(pi0ID,pt); return q>0. ? Vary(Inv(phiID,pt)/q,opt*ErrSpec(phiID,pt)) : 0.; }

// J/psi and psi'
  double PsipJpsi(double pt, double opt=0) const { return p ? Vary(PsipJpsi_fit(pt),opt*ErrNorm(psipID,pt)) : 0.; }
  double JpsiRAB(double pt, double opt=0) const  { return p ? Vary(RAB(pt),opt*ErrRatio(jpsiID,pt)) : 0.; }

// yields d2N/dptdy, for particles generated flat in pt
  double Weight(int ID, double pt, double opt=0) const {
    return 2.*TMath::Pi()*pt*Vary(Inv(ID,pt),opt*RelErr(ID,pt));
  }
  double WeightVaried(int ID, double pt, double npi, double nratio, double nnorm=0) const {
    double w = Vary(Inv(ID,pt),npi*ErrSpec(ID,pt));
    w = Vary(w,nratio*ErrRatio(ID,pt));
    return 2.*TMath::Pi()*pt*Vary(w,nnorm*ErrNorm(ID,pt));
  }

// relative uncertainty of the spectrum
  double RelErr(int ID, double pt) const {
    double e1 = ErrSpec(ID,pt), e2 = ErrRatio(ID,pt), e3 = ErrNorm(ID,pt);
    return sqrt(e1*e1+e2*e2+e3*e3);
  }

  TF1 *YieldTF1(const Char_t *name, int ID, Double_t upperlim, Double_t lowerlim, Double_t opt=0) const {
    Hadron2026 h = *this;                                       // copy, the TF1 can be used after h is deleted
    TF1 *f = new TF1(name,[h,ID](double *x, double *q){ return h.Weight(ID,x[0],q[0]); },lowerlim,upperlim,1);
    f->SetNpx(10000);
    f->SetParName(0,"opt");
    f->SetParameter(0,opt);
    return f;
  }

private:

  const Hadron2026_Par *p = 0;
  const Hadron2026_VMPar *v = 0;
  bool pp = false, AA = false, nojpsi = false;

  static double Vary(double v, double rel) { return v*TMath::Max(0.,1.+rel); }           // not below 0

// eta pt with the same mt as an eta' with pt
  static double PtEta(double pt) { return Pt_Mt_Scaled(pt,etapMass,etaMass); }

// central values of the invariant yields
  double Inv(int ID, double pt) const {
    if (!p) return 0.;
    if (ID==pi0ID) {
      double x[1] = {TMath::Max(pt,0.001)};                     // mt is not defined for smaller pt, pi0Mass < 0.13498
      double q[6] = {pi0Mass,p->par[0],p->par[1],p->par[2],p->par[3],p->par[4]};
      return Hagedorn_Func(x,q);
    }
    if (ID==etaID)   return Inv(pi0ID,pt)*EtaPi0(pt);
    if (ID==omegaID) return Inv(pi0ID,pt)*OmegaPi0(pt);
    if (ID==rho0ID)  return Inv(pi0ID,pt)*RhoPi0(pt);
    if (ID==etapID)  return 0.46*Inv(etaID,PtEta(pt));
    if (ID==phiID) {
      double x[1] = {pt}, q[6] = {phiMass,v->par[0],v->par[1],v->par[2],v->par[3],v->par[4]};
      return Hagedorn_MtM_Func(x,q);
    }
    if (ID==jpsiID) {                                           // p+p cross section in mb, branching ratio divided out
      double x[1] = {pt}, q[3] = {4.916e-6/BR_jpsi_ee,jpsip0,jpsin};
      return PowerLaw_Func(x,q)*(pp ? 1. : v->ncoll/42.*RAB(pt));
    }
    if (ID==psipID)  return Inv(jpsiID,pt)*PsipJpsi_fit(pt);
    std::cout << "ERROR Hadron2026: no weight for PDG ID " << ID << std::endl;
    return 0.;
  }

// relative uncertainties, light mesons: pi0 spectrum, ratio to the pi0, normalization of the eta'
//                         phi: spectrum.   J/psi and psi': p+p J/psi spectrum, R_AB, psi'/J/psi
  double ErrSpec(int ID, double pt) const {
    if (!p) return 0.;
    if (ID==phiID) return Linear(pt,Hadron2026_nptphi,Hadron2026_ptphi,v->err);
    if (ID==jpsiID || ID==psipID) {                             // 10% PHENIX normalization, fit and form
      const double x[7] = {0.,1.,6.,8.,10.,14.,20.}, e[7] = {0.13,0.11,0.12,0.125,0.14,0.21,0.36};
      return Linear(pt,7,x,e);
    }
    if (ID==etapID) pt = PtEta(pt);
    if (pt<=Hadron2026_pt[0]) return p->err[0];
    for (int i=1; i<Hadron2026_npt; i++) if (pt<Hadron2026_pt[i]) {
      double w = log(pt/Hadron2026_pt[i-1])/log(Hadron2026_pt[i]/Hadron2026_pt[i-1]);
      return (1.-w)*p->err[i-1]+w*p->err[i];
    }
    return p->err[Hadron2026_npt-1];
  }
  double ErrRatio(int ID, double pt) const {
    if (ID==etapID) return ErrRatio(etaID,PtEta(pt));
    if (ID==etaID) {
      double pp = 0.039+0.063/(1.+pow(pt/3.5,7)), flow = RflowErr(pt);
      return sqrt(pp*pp+flow*flow);
    }
    if (ID==rho0ID) return 0.30;                                // rho0/omega, STAR and ALICE
    if (ID==omegaID) {                                          // independent errors of R, p0 and n
      if (pt<=0.) return 0.;
      double t  = pow(pt/omegap0,omegan), g = t<1e-8 ? 1. : t/(exp(t)-1.);
      double eR = 0.08/omegaR, ep = omegan*g*0.36/omegap0, en = g*log(pt/omegap0)*0.14;
      return sqrt(eR*eR+ep*ep+en*en);
    }
    if (ID==jpsiID || ID==psipID) {                             // fit, Ncoll and scatter of the data
      if (!p || pp) return 0.;
      if (nojpsi) return 0.20;
      if (!AA) return 0.10;
      return v->npart<20. ? 0.20 : v->npart>250. ? 0.15 : 0.12;
    }
    return 0.;
  }
  double ErrNorm(int ID, double pt) const {
    if (ID==etapID) return 0.16/0.46;
    if (ID==psipID && p) {                                      // ratio in p+p, suppression in A+B
      double fit = 0.34/(1.+pow(pt/0.65,2)), form = 0.15, s = pp ? 0. : 0.15+0.0022*v->npart;
      return sqrt(fit*fit+form*form+s*s);
    }
    return 0.;
  }
// table versus pt, linear interpolation, constant above the last point
  static double Linear(double pt, int n, const double *x, const double *e) {
    if (pt>=x[n-1]) return e[n-1];
    int i = 1; while (pt>=x[i]) i++;
    return e[i-1]+(e[i]-e[i-1])*(pt-x[i-1])/(x[i]-x[i-1]);
  }

// J/psi: p+p shape and nuclear modification, psi'/J/psi without branching ratios
  static constexpr double jpsip0 = 3.3669, jpsin = 4.7226;
  double RAB(double pt) const {
    if (pp) return 1.;
    double x[1] = {pt};
    if (!AA) { double q[4] = {0.696,0.638,3.661,3.}; return Saturation_Func(x,q); }
    double q1[3] = {1.,jpsip0,jpsin}, q2[3] = {1.,jpsip0*1.01905,jpsin};                 // broadening of the p+p spectrum
    return exp(-pow(v->npart/240.9,0.3590))*PowerLaw_Func(x,q2)/PowerLaw_Func(x,q1);
  }
  double PsipJpsi_fit(double pt) const {
    double r = 0.0117+0.0272*pt*pt/(pt*pt+1.658*1.658);
    if (!pp) r *= exp(-pow(v->npart/123.,0.4715));
    return r*BR_jpsi_ee/BR_psip_ee;
  }

// rho0/omega
  static constexpr double rhoOmega = 1.4;

// omega/pi0
  static constexpr double omegaR = 0.800, omegap0 = 1.589, omegan = 1.514;
  static double OmegaPi0_fit(double pt) { return pt>0. ? omegaR*(1.-exp(-pow(pt/omegap0,omegan))) : 0.; }

// eta/pi0 in p+p and p+A, all energies, and flow correction for A+A
  static double EtaPi0_pp(double pt) { return pt>0. ? 0.523*(1.-exp(-pow(pt/2.07,1.07))) : 0.; }
  double Rflow(double pt) const {
    if (p->npart<=0. || pt<=0.) return 1.;
    double l = log(p->npart/100.);
    double A = 0.263*exp(0.286*l), pm = 1.156+0.096*l, w = 0.531+0.071*l;                // height, position, width
    return 1.+A*exp(-pow(log(pt/pm),2)/(2.*w*w));
  }
  double RflowErr(double pt) const {
    if (!p || p->npart<=0.) return 0.;
    double data = 0.038*(p->npart/100.)/(1.+pow(pt/4.1,5));                              // difference PRC 69 - PRC 88
    double ref  = 0.03;                                                                  // d+Au as reference, assumed
    double low  = pt<0.2 ? 0.10 : pt<0.6 ? 0.10*(0.6-pt)/0.4 : 0.;                       // no K/pi data below 0.5 GeV/c
    return sqrt(data*data+ref*ref+low*low);
  }
};

#endif
