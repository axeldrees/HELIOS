#include <iostream>
#include <iomanip>
// 
#include <TFile.h>
#include <TSystem.h>
#include <TH1.h>
#include <TF1.h>
#include <TLorentzVector.h>
#include "HELIOSLibrary/HELIOSLibrary.h"

using namespace std;

// test of internal radiation in omega, rho0, phi, J/psi, psi(2s) -> l+l-, see HELIOSLibrary/Decay.h
//
// for each decay channel
//   - fraction of decays with pair mass below 0.95 M and 0.90 M, compared to the first order QED result,
//     Eq. 14 of A. Spiridonov, hep-ex/0510076. M is the mass of the decay before radiation
//   - mean mass loss, fraction with a photon above 100 MeV in the meson rest frame, photons kept per decay
//     J/psi->ee: Gamma(ee gamma, E>100 MeV)/Gamma(ee) = 0.147 +/- 0.022 measured by E760
//   - largest difference between the parent and the sum of all daughters, at most 2 MeV from dropped photons
//   - decays with radiation switched off: 2 daughters, momentum and energy conserved
//
// usage: .x TestInternalRadiation.C  or  .x TestInternalRadiation.C(nevt,"file.root")
//        prints a table and writes the pair mass with and without radiation to output/TestInternalRadiation.root
//
// Axel Drees 12/30/2026
//
Double_t f_Spiridonov(Double_t *x, Double_t *p){               // 1/Gamma0 dGamma/dm, p[0] = M, p[1] = ml
  Double_t m = x[0], M = p[0], ml = p[1];
  if (m <= 2.*ml or m >= M) return 0.;
  Double_t r = sqrt(1.-4.*ml*ml/(m*m));
  return alpha/pi * 2.*m/(M*M-m*m) * (1.+pow(m/M,4)) * (log((1.+r)/(1.-r))-r);
}
///////////////////////////////////////////////////////////////////////////////
void TestInternalRadiation(Int_t nevt = 200000, TString OutputName = "output/TestInternalRadiation.root"){
//
  gSystem->mkdir(gSystem->GetDirName(OutputName));             // output file, opened first so that a wrong path shows up
  TFile *fout = new TFile(OutputName,"RECREATE");              // before the event loop
  if (fout->IsZombie()) return;
  gROOT->cd();

  const Int_t nch = 10;
  TString  meson[nch]  = {"rho0","omega","phi","jpsi","psip","rho0","omega","phi","jpsi","psip"};
  TString  lepton[nch] = {"ee","ee","ee","ee","ee","mm","mm","mm","mm","mm"};
  TF1 *fS = new TF1("fS",f_Spiridonov,0.,4.,2);

  cout << endl << nevt << " decays per channel, pt = 2 GeV/c, eta = 0.2" << endl;
  cout << "            m<0.95M  QED     m<0.90M  QED     <dm/M>   E>100MeV  photons  max |dP| (MeV)  no radiation: max |dP|" << endl;

  for (Int_t ich=0; ich<nch; ich++) {
    TString  branch = meson[ich]+"->"+lepton[ich];
    Double_t ml = (lepton[ich] == "ee") ? eMass : muMass;
    Particle parent(meson[ich]);
    Double_t M0 = parent.M();
    parent.SetPtEtaPhiM(2.,0.2,0.5,M0);

    TString hname = "h_mass_"+meson[ich]+"_"+lepton[ich];
    TH1D *h_rad   = new TH1D(hname,branch+";m_{ll} (GeV/c^{2});counts",400,0.,1.3*M0);
    TH1D *h_norad = new TH1D(hname+"_norad",branch+" without radiation;m_{ll} (GeV/c^{2});counts",400,0.,1.3*M0);

    Double_t n95=0., n90=0., loss=0., n100=0., nphoton=0., dPmax=0., dPmaxOff=0.;
    HELIOSSetInternalRadiation(true);
    for (Int_t i=0; i<nevt; i++) {
      parent.DecaySingleBranch(branch);
      Int_t ndecay = parent.GetNumberOfDaughters();
      TLorentzVector pair = parent.GetDecayDaughter(0)+parent.GetDecayDaughter(1);
      TLorentzVector sum  = pair;
      for (Int_t j=2; j<ndecay; j++) sum += parent.GetDecayDaughter(j);
      Double_t M = sum.M();                                    // mass of this decay
      Double_t Emax = 0.;                                      // harder photon in rest frame
      for (Int_t j=2; j<ndecay; j++) {
        if (parent.GetDaughterID(j) != photonID) cout << "daughter " << j << " is not a photon" << endl;
        TLorentzVector g = parent.GetDecayDaughter(j);
        g.Boost(-sum.BoostVector());
        if (g.E() > Emax) Emax = g.E();
      }
      Double_t dP = (sum.Vect()-parent.Vect()).Mag();          // 3-momentum, mass of the decay is not fixed
      if (dP > dPmax) dPmax = dP;
      if (pair.M() < 0.95*M) n95++;
      if (pair.M() < 0.90*M) n90++;
      if (Emax > 0.1) n100++;
      loss    += 1.-pair.M()/M;
      nphoton += ndecay-2;
      h_rad->Fill(pair.M());
    }
    HELIOSSetInternalRadiation(false);
    for (Int_t i=0; i<nevt; i++) {
      parent.DecaySingleBranch(branch);
      if (parent.GetNumberOfDaughters() != 2) cout << "more than 2 daughters without radiation" << endl;
      TLorentzVector pair = parent.GetDecayDaughter(0)+parent.GetDecayDaughter(1);
      Double_t dP = (pair.Vect()-parent.Vect()).Mag();
      if (dP > dPmaxOff) dPmaxOff = dP;
      h_norad->Fill(pair.M());
    }
    HELIOSSetInternalRadiation(true);

    fS->SetParameters(M0,ml);
    Double_t S95 = fS->Integral(2.*ml,0.95*M0,1e-6);
    Double_t S90 = fS->Integral(2.*ml,0.90*M0,1e-6);
    cout << fixed << setprecision(2) << setw(11) << left << branch << right
         << setw(7) << 100.*n95/nevt << "% " << setw(5) << 100.*S95 << "%  "
         << setw(6) << 100.*n90/nevt << "% " << setw(5) << 100.*S90 << "%  "
         << setw(6) << 100.*loss/nevt << "%  " << setw(6) << 100.*n100/nevt << "%   "
         << setw(6) << nphoton/nevt << "   " << setw(8) << 1000.*dPmax
         << scientific << setw(22) << 1000.*dPmaxOff << endl;
    fout->cd();
    h_rad->Write();
    h_norad->Write();
    gROOT->cd();
  }
  fout->Close();
}
