HH  HH EEEEEE LL     IIII   OOO    SSSSS
HH  HH EE     LL      II   O   O  SS
HHHHHH EEEEE  LL      II  O     O  SSSS
HH  HH EE     LL      II   O   O      SS
HH  HH EEEEEE LLLLLL IIII   OOO   SSSSS

FAST SIMULATION          Axel Drees 2021
last updated 12/27/2026

Standalone fast simulation package that run in ROOT framework (version 6, tested with 6.32.04).
Designed to aid systematic studies of measurements of photons and lepton
pairs in high energy p+p, p+A and A+A collisions, in particular with PHENIX.

All necessary files of the HELIOS package are in /HELIOSLibrary/. Example code that
uses HELIOS package can be found in the top directory. After updateing the download
locations in /HELIOSLibrary/HELIOSLibrary.h and /HELIOSLibrary/GPRfiles/GPRFileNames.h
the example code can be executed at the ROOT prompt in ROOT 6, e.g.

   root [0] .x TestDecay.C                      simulation, writes output/TestDecay.root
   root [1] .x plotting/Plot_TestDecay.C        reads and plots the histograms

or compiled with ACLiC, which is about 1.7x faster (TestDecay.C 66 s instead of 111 s):

   root [0] .x TestDecay.C+O

On Windows ROOT must be started from the "x64 Native Tools Command Prompt for VS 2022"
(or after running vcvars64.bat), otherwise ACLiC cannot find the compiler and ROOT crashes.

Source code: https://github.com/axeldrees/HELIOS (history before 4/2026 in HELIOS-OLD)

content of /HELIOSLibrary/

main include file for user program
- HELIOSLibrary.h             use #include "...path../HELIOSLibrary.h" to include all necessary
                              components of HELIOS in your code
Particle generator
- PDG.h                       Collection of particle properties and constants (masses, widths, PDG IDs,
                              decay lengths, branching ratios, formfactor slopes)
- KinematicDistributions.h    Collection of kinematic distributions of various particles
                              (Hagedorn, power law, prompt photons, SPS, GPR parameterizations of pi and eta/pi)
- Hadron2026.h                pi0, eta, omega, rho0, eta', phi, J/psi, psi' weights with systematic uncertainties at 200 GeV,
                              p+p to Au+Au in centrality classes, all parameters are in the file
- Particle.C, Particle.h      Particle Class - inherets from TLorentzVector,
                              defines, particles and decays, includes 3-momentum generator
                              and generates decay particles using decay class
- Decay.C, Decay.h            Decay Class, used by Particle to generate decays
- DecayAuxilliaryFunctions.h  collection of functions used in Decay Class (Kroll-Wada, formfactors,
                              Breit-Wigner, Gounaris-Sakurai, rho line shape)
- GPRfiles/                   data files with Gaussian Process Regression fits used in KinematicDistributions.h,
                              GPRFileNames.h collects their full path names

Interaction with matter
- InteractionWithMaterial.h   simulation of physics processes like Photon conversions, bremmsstrahlung etc.

Experiment specific simulation
- PHENIXSetup.h               collection of constants defining PHENIXDetector
- PHENIXDetector.C, PHENIXDetector.h
                              PHENIX detector class used to approximate acceptance and detector response
                              of the main PHENIX central arm detectors, EMCal and DC/PC1

Output
- WriteEvent.C, WriteEvent.h  particle lists for ROOT and OSCAR output (not in HELIOSLibrary.h,
                              include WriteEvent.C after HELIOSLibrary.h, see WriteOscarOutput.C)

Other files
- DalitzDecaySimAI.c          standalone test of pi0 Dalitz decay kinematics with TGenPhaseSpace

Example codes running HELIOS fast simulation, can be executed at ROOT prompt from the HELIOS directory.
The first six write their histograms to output/<macro name>.root (directory is created, not in github)
and make no plots. usage: .x TestDecay.C(nevt,"file.root"), both arguments are optional.
Each has a macro plotting/Plot_<macro name>.C that reads the root file and makes the plots,
usage: .x plotting/Plot_TestDecay.C("file.root"). The plotting macros need the MyPlot class, see below.

- TestDecay.C                 Example of use of Particle class without PHENIX detector simulation
                              tests Particle and Decay class: generates all implemented decays
                              and histograms photons and e+e- pairs properties

- TestDecayNew.C              pi0 decays (gg or Dalitz) with EMCal shower reconstruction of the
                              decay photons, eta and omega sections currently commented out

- TestEMCalReso.C             Combines use of Particle class and EMCal fast simulation to simulate
                              pi0 and EMCal response. Calculate energy resolution and shift of scale from
                              pion mass (gamma+gamma) and its RMS as function of energy.

- TestElectron.C              Simulates electrons and determines E/p distribution.

- TestDCReso.C                Simulates pi+ and pi- to determine momentum and position resolution
                              of tracking as function of pt.

- efFastSim.C                 simulates pi0 decay to gamma+gamma, converts one photon to e+e- and
                              determines the conditional acceptance efficiency <ef> for the second
                              decay photon to be detected in the EMCal if the e+e- pair was
                              reconstructed. Also simulates systematic change of <ef> with variations of
                              energy scale uncertainty, energy resolution, non linearity of energy scale,
                              and different input pt distributions.
                              <ef> and its variations are calculated in plotting/Plot_efFastSim.C
                              default nevt = 1e8

- TestInternalRadiation.C     tests internal radiation in vector meson -> l+l- decays against the first order QED
                              result, prints a table and writes the pair mass with and without radiation.
                              No plotting macro, default nevt = 200000 per channel

- WriteOscarOutput.C          write generated events in OSCAR1999A format
                              usage: .x WriteOscarOutput.C(nevt,"file.dat"), default 10 events to output.dat
- WriteROOTOutput.C           write generated events to a ROOT file
                              usage: .x WriteROOTOutput.C("file.root",nevt), default nevt = 1e8
                              WriteROOT2Oscar("file.root","oscar.txt",nstart,nend) converts to OSCAR

Units: masses, momenta and energies in GeV, decay lengths and vertex positions in cm,
       PHENIX detector geometry in m, angles in rad

Review 12/20/2026 - corrections to the library (details in header files):
- mu- had electron mass and charge +1, all decays to mu+mu- were affected
- Delta->Ng and Lambda->ppi- decayed into massless daughters
- BR eta->mu mu gamma and eta->mu mu were 10x too large, neutron mass in GeV, K0s->2pi0 BR, pi in full precision
- rho0->mm used the e+e- line shape, (mT)^3/2 factor of rho line shape had exponent 1 (integer division 3/2)
- mass dependent width in Gounaris-Sakurai used m_l instead of m_l^2 (large effect for omega->mm)
- decay length of K0s and Lambda used pt instead of p
- DecayMultiBranch weight used number of all branches instead of selected branches
- Decay::SetName accepted any name (always true condition)
- BremsEnergyLoss returned only the last photon
- PHENIXDetector: phi wrapping, charge flip in SmearPt, ElectronMomentum resolution terms and PbGl,
  legacy EMCalPhi coordinate swap
- KinematicDistributions: PromptPhotonYield parameter index, array sizes in Eta2Pi and Flat
- pi0 Dalitz formfactor slope from PDG, b = 1.82 GeV^-2 (was 5.5)
- mass dependent width uses hadronic decay threshold (pi pi for rho, K K for phi, constant for omega),
  pi pi phase space factor only for the rho (was applied to omega and phi), rho mass range from 2 m_pi
- Dalitz decay: lepton angular distribution in helicity frame (pair direction in parent rest frame),
  was the pair direction in the lab, which washed out the anisotropy at high pt
- efFastSim.C, WriteOscarOutput.C, WriteROOTOutput.C run again (VTXConversion argument, WriteEvent.C
  include, WriteEvent destructors and float weight), number of events is now an argument
- removed duplicate PHENIXSetup - Copy.h
- speed: one shared random generator HELIOSRandom() instead of a new TRandom3(0) in every decay
  (~3 us each), mass TF1 cached per decay branch; decays are 5-9x faster, TestDecay.C runs in
  1.8 min instead of 7.3 min. HELIOSSetSeed(seed) makes runs reproducible (default: new seed each run)
- TestDecay.C used undefined branch names "pi0->Dalitz", "eta->Dalitz", "etap->Dalitz" (now ->gee)
- all macros compile with ACLiC: ROOT includes added to HELIOSLibrary.h and MyPlot.h, <iso646.h> for
  or/and, default arguments only in headers (Particle::GenerateP, MyPlot), dictionary pragmas for
  WriteEvent classes in WriteOscarOutput.C and WriteROOTOutput.C

Changes 12/23/2026
- examples split into simulation (top directory) and plotting macros (plotting/)
- MyPlotting/ removed, plotting macros use the MyPlot repository

Changes 12/27/2026
- Hadron2026.h added, fits to the 200 GeV data as weights for pi0, eta, omega and eta'

Changes 12/29/2026
- Hadron2026.h: phi, J/psi and psi' added, fits to the 200 GeV data, pi0, eta, omega and eta' did not change
- KinematicDistributions.h: HagedornMtM, PowerLaw and Saturation added, used for the phi and J/psi in Hadron2026.h
- Hadron2026.h: rho0 added for p+p, p+A, d+A and 3He+Au, 1.4 x omega, 0 in Cu+Cu, Cu+Au and Au+Au

Changes 12/30/2026
- etap->rho0g uses the vacuum line shape of the rho0 with photon phase space, the rho0 mass was fixed before
- internal radiation (final state QED radiation) added to omega, rho0, phi, J/psi and psi(2s) -> ee and mm, on by default.
  Moves 10-12% of the ee pairs more than 5% below the meson mass. Up to 2 photons are added after the leptons, so these
  decays have 2, 3 or 4 daughters. HELIOSSetInternalRadiation(false) gives the decays as before. Details in Decay.h

The plotting macros use the MyPlot class, this class is not needed to run HELIOS fast simulations.
It has its own repository https://github.com/axeldrees/MyPlot, which has to be next to HELIOS:

   macros/HELIOS
   macros/MyPlot

The functions of MyPlot are described in MyPlot/Readme.txt
Run the plotting macros with .x (not .x ...C+), MyPlot.C does not compile with ACLiC yet



Description of HELIOS package from header files

////// HELIOSLibrary.h /////////////////////////////////////////////////////////////////////
//
//  includes all necessary code for the HELIOS packackage and 
//  defines string with full pathlength to local directory of HELIOS package
//  used for some data files
//  
// this string need to be updated for installation on new computer
//  e.g.  C:/root_v6.32.04/macros/HELIOS/
// the same path is used for the data files in GPRfiles/GPRFileNames.h, update it there as well
//
// include order: PDG.h (constants), InteractionWithMaterial.h, KinematicDistributions.h, Hadron2026.h,
//                Particle.C (includes Decay.C), PHENIXSetup.h, PHENIXDetector.C
//
//  Axel Drees 11/15/2021
//  12/20/2026 ROOT includes added so that macros can be compiled with ACLiC (.x macro.C+)
//  12/27/2026 Hadron2026.h added, pi0, eta, omega, eta' weights at 200 GeV
//  12/29/2026 phi, J/psi and psi' added to Hadron2026.h, their fit functions to KinematicDistributions.h
//             rho0 added to Hadron2026.h, p+p and small systems only
//
////// PDG.h ///////////////////////////////////////////////////////////////////////////////////////////////
//
// Particle Properties used in HELIOS from PDG: https://pdg.lbl.gov/2021
//
//
// Axel Drees 8/30/2021
//            9/21/2021  updated
//            3/13/2021  muon decays added
// Roli Esha  5/13/2022  added photonMass = 0
// Axel Drees 11/18/2022 added several decays 
// Axel Drees 3/21/2023  added J/psi and psi(2s), and previously Lamda and K0s
// Axel Drees 4/16/2025  added virtual photon (vphoton, g->ee)
//            12/20/2026 code review: pi to full precision, neutron mass in GeV,
//                       BR eta->gmm and eta->mm corrected (were 10x too large),
//                       K0s->2pi0 updated to PDG 2024
//            12/20/2026 pi0 formfactor slope b_pi0_Dalitz 5.5 -> 1.82 GeV^-2 (PDG slope a = 0.0332),
//                       added charged kaon mass KMass (threshold of mass dependent phi width)
//            12/20/2026 shared random generator HELIOSRandom() and HELIOSSetSeed(seed)
//            12/30/2026 switch for internal radiation in vector meson -> l+l-, HELIOSSetInternalRadiation(on)
//
// content:
//   constants            pi, alpha
//   masses               in GeV/c^2
//   widths               in GeV, for particles with finite width mass distribution
//   PDG IDs              PDG Monte Carlo numbering scheme
//   decay lengths        c*tau in cm for weak decays
//   branching ratios     for all decay branches defined in Particle.C
//   formfactor slopes    b = 1/Lambda^2 in GeV^-2 for Dalitz decays (Lepton G parameterization)
//   particle ratios      at high pt, used as weights for mt scaled pt distributions
//   PDG_Charge(ID)       returns charge of particle with PDG ID
//
//// KinematicDistributions.h //////////////////////////////////////////////////////////////////////////
//
// collection of momentum spectra of various particles
//
// currently implemented:
//
//   TF1 Hagedorn (name, mass, upperlim, lowerlim, A=504.5, a=0.5169, b=0.1626, p0=0.7366, n=-8.274)
//       invariant yield 1/pt dN/dpt
//   TF1 HagedornYield (name, mass, upperlim, lowerlim, A=504.5, a=0.5169, b=0.1626, p0=0.7366, n=-8.274)
//       yield dN/dpt, use this to generate pt with GetRandom()
//   TF1 HagedornErf (name, mass, upperlim, lowerlim, A=504.5, a=0.5169, b=0.1626, p0=0.7366, n=-8.274)
//       invariant yield multiplied with Erf(mt)
//       default parameters for Au+Au 200 (see Alan Dion thesis for details)
//       pp 200 parameters: 377., 0.356, 0.068, 0.7, -8.25
//       all use mt scaling from pi0: mt = sqrt(pt^2 + m^2 - m_pi0^2)
//       note: argument order is upper limit before lower limit
//
//   TF1 HagedornMtM (name, mass, upperlim, lowerlim, A, a, b, p0, n)          invariant yield 1/pt dN/dpt
//   TF1 HagedornMtMYield (name, mass, upperlim, lowerlim, A, a, b, p0, n)     yield dN/dpt
//       Hagedorn function of x = mt - m, no mt scaling from the pi0, for fits to the data of a heavier meson
//       default parameters for phi in p+p 200, invariant cross section in mb/GeV^2, see Hadron2026.h
//   TF1 PowerLaw (name, upperlim, lowerlim, A, p0, n)                         invariant yield 1/pt dN/dpt
//   TF1 PowerLawYield (name, upperlim, lowerlim, A, p0, n)                    yield dN/dpt
//       A [1+(pt/p0)^2]^-n, default parameters for J/psi in p+p 200, mb/GeV^2, see Hadron2026.h
//   TF1 Saturation (name, upperlim, lowerlim, R0, R1, p0, n)
//       R0 + R1 (1-exp[-(pt/p0)^n]), used for omega/pi0 and for the J/psi R_AB in p+A
//       default parameters for the J/psi R_AB in p+A, d+A and 3He+Au
//
//   TF1 PromptPhotonYield(name, upperlim, lowerlim, a=0.0066, b=6.4, c=0.4, n=17.6, s=200.)
//       Prompt photon function fit from PPG140 fit to pp 200, yield pt*E d3N/dp3, s = sqrt(s) in GeV
//
//   double  Weight_GPR_pion_pp200(pt, opt=0)
//           - uses GPR for pi0 from ppg202, and pi+/pi-  ppg030 & ppg101  - Roli Esha 11/10/2021
//           - return value+opt*error, call Read_GPR_pion_pp200() once before use
//   double  Weight_GPR_etapi_uni(pt, opt=0)
//           - universal eta/pi ratio fro Yuanjie Ren thesis, call Read_GPR_etapi_uni() once before use
//   double  Weight_GPR_etapi_0020(pt, opt=0), Weight_GPR_etapi_2060(pt, opt=0)
//           - eta/pi ratio for Au+Au 0-20% and 20-60%, call Read_GPR_etapi_0020() / _2060() first
//   TGraphErrors* Eta2Pi(file), Omega2Pi(file)
//           - reads GPR eta/pi0 (500 points) or omega/pi0 (1000 points) ratio from file into graph
//
//   TF1 SPSptYield(name,mass,ptmin=0,ptmax=4)
//   TF1 SPSrapidity(name,mass,ymin,ymax,ebeam=200)
//       pt and rapidity functions for SPS fix target collisions (taken from EXODUS)
//
//   TF1 Flat(const Char_t *name, Double_t min=0, Double_t max = 2*3.1415926)  
//       generates generic flat distribution between min,max default assumes 0-2pi
//
//   double Pt_Mt_Scaled(pt,m,mref)
//       mt scales pt from particle of mass m based on pt of particle with mass mref
//   double RapidtyToEta(y,pt,m)
//       calculates eta from y,pt,m
//
// Axel Drees  11/11/2021 
// Axel Drees  3/18/2022    add SPS kinematic distributions
// Axel Drees  6/9/2022     add conversion from rapidity to eta, and mt scaling from m to m* 
// Axel Drees  11/17/2022   debug and fix SPS rapidity distributions
// 12/20/2026  code review: include path of GPRFileNames.h relative, PromptPhotonYield fixed
//             parameter index (5 -> 4), Eta2Pi graph size, Flat() array size, RapidityToEta in double
// 12/29/2026  HagedornMtM, PowerLaw and Saturation added, used for phi and J/psi in Hadron2026.h
//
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
//
//// Particle.h //////////////////////////////////////////////////////////////////////////////////////////////
//
// HELIOS Particle Class used for stand alone simulation in ROOT 6
//
// inherits from TLorentzVector
//
// Particle(name)  - Defines particles as Lorentz vectors, with parameters define in PDG.h. 
//                 - Defines decay branches as particle property if particle is not stable. 
//                 - Decays are handeled in Class Decay.C 
//
// currently implemented particles and decay branches by name used in HELIOS
// 
//     mesons        decays 
//     pi0           pi0->gg, pi0->gee
//     pi+           stable
//     pi-           stable
//     eta           eta->gg, eta->gee, eta->gmm, eta->mm, eta->3pi0
//     etap          etap->gg, etap->gee, etap->gmm, etap->rho0g, etap->wg, etap->2pi0eta
//     rho0          rho0->ee, rho0->mm
//     omega         omega->ee, omega->mm  omega->pi0g, omega->pi0ee, omega->pi0mm
//     phi           phi->ee, phi->mm
//     K0s           K0s->2pi0                 (finite decay length ct)
//     jpsi          jpsi->ee, jpsi->mm
//     psip          psip->ee, psip->mm
//
//     leptons and photons
//     photon        stable
//     vphoton       g->ee                     (virtual photon, mass sampled from 2m_e to 5 GeV)
//     electron      stable
//     positron      stable
//     mu+           stable
//     mu-           stable
//
//     baryons       
//     Delta         Delta->Ng
//     Nucleon       generic nucleon
//     proton        stable
//     neutron       stable
//     Lambda        Lambda->ppi-              (finite decay length ct)
//
// generate random 3 vector
// GenerateP()     - there are five options implemented through over loading
//                 - flat pt with |y|<0.5, flat pt and flat y in range, flat pt with TF1 for y,
//                   pt from TF1 with |y|<0.5, or pt, phi and y from TF1s (see below)
//                 - rap=true (default) interprets y as rapidity, rap=false as pseudorapidity
// GenerateVtx()   - generates decay vertex, L = beta gamma ct along momentum, (0,0,0) if ct = 0
//
// decays particle, four different options
// Decay()         - generate one random decay with probability equal to branching ratio
//                   daughter weight = sum of defined branching ratios
// DecaySingleBranch(name)   - forces a particular decay, daughter weight = BR of branch
// DecayMultiBranch(name[],n)- forces a selected subset of n decays with equal probability,
//                             daughter weight = BR x number of selected branches
// DecayFlat()     - generates one random decay with equal probability for all defined branches
//                   daughter weight = BR x number of branches
//
// member variables
//
// Double_t weight - allows to assign a weight to a given particle, e.g. dN/dpt for p generated flat
//                 - Weight() returns value
// Int_t PID       - PDG particle id, ID() returns value
// TString Name    - name used by HELIOS - defined in PDG, Name() returns value
// Int_t Charge    - charge of particle - Charge() returns value
// Double_t ct     - decay length c*tau in cm for weak decays (K0s, Lambda), 0 otherwise
//
// member functions:
//
// SetWeight(w)       - sets value of weight
// AddWeight(w)       - multiplies w to existing weight
// ResetP()           - set Lorentz vector to (0,0,0,m)
// UpdateParticle(p)  - sets TLorentz vector of particle to p
// 
// access to decay particle information:
//
//  Int_t GetNumberOfDaughters()    - returns number of daugthers generated for this particle
//                                    changes from decay to decay for omega, rho0, phi, jpsi, psip -> ee and mm: 2 leptons
//                                    and up to 2 photons from internal radiation, see Decay.h
//  Int_t GetDaughterID(i)          - returns PDG ID of daughter i 
//  Double_t GetDaughterWeight(i)   - returns get weight for daughter, depending on method used for decay generator  
//  TLorentzVector GetDecayDaughter(i) - returns 4 vector of daughter
//  TString GetDecayName()          - returns decay name (eg. pi0->gg)
//  Int_t GetDecayNumber()          - returns decay number (eg. 0 for pi0->gg) [from DefineDecays() in Particle.C]
//  TVector3 GetDecayVTX()          - returns location of decay vertex, default is 0,0,0
// 
// 11/19/2019   started by                  Axel Drees 
// 9/21/2021    integrated to HELIOS        Axel Drees
// 3/18/2022    muon decay channels added   Axel Drees
// 5/13/2022    retrieve more decay info    Roli Esha
// 6/9/2022     generate in y or eta        Axel Drees
// 11/11/2022   3 body decays and updates   Axel Drees
// 3/21/2023    add more particles & decays Axel Drees
// 3/22/2023    add finite decay length     Axel Drees
// 4/16/2025    add virtual photon          Axel Drees
// 2/11/2026    generate flat in y range    Axel Drees
// 12/20/2026   code review: mu- mass and charge, Delta and Lambda daughters,
//              decay length with p, DecayMultiBranch weight, = operator copies ct and vtx
// 12/30/2026   internal radiation in vector meson -> ll, see Decay.h
//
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
//// InteractionWithMaterial.h //////////////////////////////////////////////////////////////////////////
//
// collection of functions to simulate interaction of particles with material
//
// currently implemented:
//
//   PhotonConvert(photon, electron, positron)
//            converts photon into e+e- in the high energy limit, e+e- collinear with photon,
//            energy split from EnergySplit = 1 - 4/3 x(1-x) (PDG)
//   BremsEnergyLoss(xX0)
//            returns random fractional energy loss of electron traversing xX0 radiation lengths,
//            number of photons Poisson with mean BremsPhotons(xX0,kmin,kmax), photon energy
//            fraction y from BremsEnergy = 1/y (4/3(1-y) + y^2) for 0.005 < y < 0.99 (PDG)
//
//
// Axel Drees  9/22/2021
// 12/20/2026  code review: BremsEnergyLoss summed only last photon (BEtot = +BE), now
//             combines all photons emitted successively
// 12/20/2026  uses shared random generator HELIOSRandom() (PDG.h) instead of a new TRandom3 per call
//
/////// PHENIXSetup.h //////////////////////////////////////////////////////////////////////////////////////////
//
// Collection of constants defining PHENIX Setup 
// used in Class PHENIX 
//
// FIELD    selects magnetic field configuration, only ++ (FIELD 0) is implemented
// RHICrun  selects run specific settings: 4 (run 4, ppg086 tracking, no VTX) or 14 (Au+Au run 14
//          dead areas, VTX material for runs > 10), other values give zero tracking resolution
//
// units: lengths in m (VTX_R in cm), angles in rad, bend constants k in rad GeV
//
// Axel Drees 9/14/2021
// 12/20/2026 code review: comments on units corrected (position resolution constants are in m)
//
//////   PHENIXDetector.h //////////////////////////////////////////////////////////////////
//
// HELIOS PHENIXDetector Class used to approximate acceptance and detector response 
// of the main PHENIX central arm detectors, EMCal and DC/PC1
// 
//
// PHENIXDetector()     constructor, sets private member variables not specific to a particle   
//
// high level interface to PHENIX stand alone fast simulation
// - ReconstructParticleShower(ID, particle, vtx2)  returns reconstructed EMCal shower for photons and
//                                            electrons from primary (vtx2 = 0,0,0) or secondary vertex
//                                            (vtx2 in cm), empty TLorentzVector if not in acceptance
// - InEMCalAcceptance(ID, particle, vtx2)    checks EMCal acceptance including magnetic field bend for
//                                            charged particles, sets arm, sector and local coordinates
// - ReconstructShower(ID)                    applies energy and position resolution, must be called
//                                            after InEMCalAcceptance()
//
// LEGACY high level member functions to generated PHENIX "default" response (primary vertex only)
// - CharacterizeTrack(particle, charge, id)  sets private member variables for particle
// - ReconstructTrack(particle, charge)       returns TLorentzVector with reconstructed charged track
// - ReconstructShower(particle, id)          returns TLorentzVector with reconstrcuted EMCal shower
////// WriteEvent.h ////////////////////////////////////////////////////////////////////////////////////////
//
// 
// WriteEvent class is used to create particle list so as to write ROOT and Oscar output 
// WriteTrack stores the information at track level
//  
// Event level functions:
//     	GetNStable / SetNStable()    	- returns/sets the total number of stable particles in an event
//	AddEntry() 		     	- adds a track to the event
//	GetNEntries()			- returns total number of tracks in an event (all of parents and daughters)
//	GetWriteTrack(int i)		- returns the ith track
//
//
// Track level functions:
//	GetFinal()			- returns 1 if particle is stable else 0 if it decays
//	GetNum()			- returns the index of the track
//	GetID()				- returns the PDG ID of the particle
//	GetIst()			- always 0 (required in OSCAR1999A format)
//	GetPx()				- returns x-component of track momentum
//	GetPy()				- returns y-component of track momentum
//	GetPz()				- returns z-component of track momentum
//	GetEnergy()			- returns energy of the track
//	GetMass()			- returns mass of the track
//	GetBranch()			- returns the decay branch where it comes from
//	GetParentIndex()		- returns the index of the immediate parent particle
//	GetWeight()			- returns the weight of the track due to its branching ratio
//		
//	Every Get function comes with a similar Set function in order to set the variables
//
//	OpenOutputFile 			- opens a text file to write out the OSCAR output
//	WriteOscarEvent(std::ofstream* output_file, WriteEvent Event) - writes out OSCAR output directly [refer to WriteOscarOutput.C for more info]
//
//  In order to get a ROOT output refer to WriteROOTOutput.C
//
//
// Roli Esha 05/13/2022
// Axel Drees 12/20/2026 destructors defined, GetWeight returns float (was int), includes added
//
