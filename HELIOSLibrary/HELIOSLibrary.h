////////////////////////////////////////////////////////////////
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

#ifndef HELIOSLibrary_h
#define HELIOSLibrary_h

#include <string>
// includes needed to compile with ACLiC (.x macro.C+), not needed by the interpreter
// compiling on Windows needs the Visual Studio environment: start ROOT from the
// "x64 Native Tools Command Prompt for VS 2022", otherwise ACLiC crashes
#include <iso646.h>                  // or, and, not keywords with the Microsoft compiler
#include <iostream>
#include <fstream>
#include <TROOT.h>
#include <TMath.h>
#include <TString.h>
#include <TRandom3.h>
#include <TVector3.h>
#include <TLorentzVector.h>
#include <TF1.h>
#include <TH1.h>
#include <TH2.h>
#include <TGraph.h>
#include <TGraphErrors.h>
using namespace std;
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/PDG.h"
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/InteractionWithMaterial.h"
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/KinematicDistributions.h"                       
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/Hadron2026.h"
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/Particle.C"
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/PHENIXSetup.h"
#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/PHENIXDetector.C"
//#include "C:/root_v6.32.04/macros/HELIOS/HELIOSLibrary/WriteEvent.C"

#endif
