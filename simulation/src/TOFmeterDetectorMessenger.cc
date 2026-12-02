//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
// $Id: TOFmeterDetectorMessenger.cc,v 1.11 2006/06/29 17:48:02 gunter Exp $
// GEANT4 tag $Name: geant4-09-00 $
//
// @author Jiancheng Zeng with Claude Opus 5.5
// @date October 2026
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "TOFmeterDetectorMessenger.hh"

#include "DetectorConstruction.hh"
#include "G4UIdirectory.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIcmdWithADouble.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithoutParameter.hh"
#include "globals.hh"
#include "global.h"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <cstdio>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

TOFmeterDetectorMessenger::TOFmeterDetectorMessenger(Pb::DetectorConstruction* myDet)
:myDetector(myDet)
{ 
// output directry
  OutDirCmd = new G4UIcmdWithAString("/OutputDirectory", this);
  OutDirCmd->SetGuidance("Directory for output files");
  OutDirCmd->SetParameterName("OutputDirectory", true );
  OutDirCmd->SetDefaultValue("./tmp");
	
// output file
  OutFileCmd = new G4UIcmdWithAString("/OutputFile", this );
  OutFileCmd->SetGuidance("Name of output file");
  OutFileCmd->SetParameterName("OutputFile",true);
  OutFileCmd->SetDefaultValue("test");

// input directry
  InDirCmd = new G4UIcmdWithAString("/InputDirectory", this);
  InDirCmd->SetGuidance("Directory for input files");
  InDirCmd->SetParameterName("InputDirectory", true );
  InDirCmd->SetDefaultValue("./");

//input file
  InFileCmd = new G4UIcmdWithAString("/InputFile", this );
  InFileCmd->SetGuidance("Name of input file");
  InFileCmd->SetParameterName("InputFile",true);
  InFileCmd->SetDefaultValue("test");
	
// seed value for random number generator
  GunSeedCmd = new G4UIcmdWithAnInteger( "/gun/seed", this );
  GunSeedCmd->SetGuidance("Seed value for random number generator");
  GunSeedCmd->SetParameterName( "num", true );
  GunSeedCmd->SetDefaultValue(9876);

// Output Format, 0 for ASCII step file (.dat), 1 for ROOT event ntuple (.root), 2 for both
  OutputFormatCmd = new G4UIcmdWithAnInteger("/OutputFormat", this );
  OutputFormatCmd->SetGuidance("OutputFormat: 0 ASCII step file (.dat), 1 ROOT event ntuple (.root), 2 both");
  OutputFormatCmd->SetParameterName("flag",true);
  OutputFormatCmd->SetDefaultValue(0);
  OutputFormatCmd->SetRange("flag>=0 && flag<=2");

// Output Type, 0 for all text, 1 for simple mode (parent process, process name = 0)
  OutputTypeCmd = new G4UIcmdWithAnInteger("/OutputType", this );
  OutputTypeCmd->SetGuidance("OutputType: 0 full ASCII lines, 1 simple mode (process names written as 0)");
  OutputTypeCmd->SetParameterName("flag",true);
  OutputTypeCmd->SetDefaultValue(0);

// Event Filter for the ROOT ntuple, 0 for every event, 1 for events with energy in an active volume or a stopped primary
  EventFilterCmd = new G4UIcmdWithAnInteger("/EventFilter", this );
  EventFilterCmd->SetGuidance("EventFilter: 0 write every event to the ROOT ntuple (default),");
  EventFilterCmd->SetGuidance("1 only events with energy in an active volume or a primary stopped inside the setup,");
  EventFilterCmd->SetGuidance("2 only events with energy in a TOF bar or a Compton-detector layer (stack YSO, camera),");
  EventFilterCmd->SetGuidance("3 only events with a muon trident or a photon conversion to mu+mu-,");
  EventFilterCmd->SetGuidance("4 only events with energy in a bar of the top TOF and in one of the middle TOF,");
  EventFilterCmd->SetGuidance("5 only events with a photon of a mu- capture (muonic X-ray or nuclear-capture gamma),");
  EventFilterCmd->SetGuidance("6 only events with energy in the Si/YSO stack (columns stk_*),");
  EventFilterCmd->SetGuidance("7 only events with energy in the CZT plane (/tof/czt/..., columns czt_*),");
  EventFilterCmd->SetGuidance("8 as 7, and a hit in the middle TOF or a primary that stopped in the target (for the pixel");
  EventFilterCmd->SetGuidance("  panel's own radioactivity, /tof/intrinsic/: drops its decays in events without a muon),");
  EventFilterCmd->SetGuidance("9 events of 4 or of 7, or whose primary ended in an Al plate of the frame (FrameworkAlPhys1-4)");
  EventFilterCmd->SetGuidance("  or in the target (/tof/target/...)");
  EventFilterCmd->SetParameterName("flag",true);
  EventFilterCmd->SetDefaultValue(0);
  EventFilterCmd->SetRange("flag>=0 && flag<=9");

// Track Type, 0 for all particles, 1 for only primary particle (trackID = 1)
  TrackTypeCmd = new G4UIcmdWithAnInteger("/TrackType", this );
  TrackTypeCmd->SetGuidance("TrackType");
  TrackTypeCmd->SetParameterName("flag",true);
  TrackTypeCmd->SetDefaultValue(1);
    
// Track Edep, 0 for all particles, 1 for only eDeo > 0.keV
  TrackEdepCmd = new G4UIcmdWithAnInteger("/TrackEdep", this );
  TrackEdepCmd->SetGuidance("TrackEdep");
  TrackEdepCmd->SetParameterName("flag",true);
  TrackEdepCmd->SetDefaultValue(1);
	
// General Particle Source, 0 for off (particle gun), 1 for on (GPS), 2 for cosmic muons (/tof/cosmic/)
  GPSCmd = new G4UIcmdWithAnInteger("/GeneralParticleSource", this );
  GPSCmd->SetGuidance("GeneralParticleSource: 0 particle gun, 1 GPS, 2 cosmic-ray muons (/tof/cosmic/),");
  GPSCmd->SetGuidance("3 one decay of the pixel panel's own radioactivity per event (/tof/intrinsic/)");
  GPSCmd->SetParameterName("flag",true);
  GPSCmd->SetDefaultValue(0);
	
// Detector Visualization
  DetectorVisualizationCmd = new G4UIcmdWithAnInteger("/Visualization",this);  
  DetectorVisualizationCmd->SetGuidance("Detector Visualization");
  DetectorVisualizationCmd->SetParameterName("DetectorVisualization",false);
  DetectorVisualizationCmd-> SetDefaultValue(0);

// Detector overlap check
  CheckOverlapCmd = new G4UIcmdWithAnInteger("/CheckOverlap", this );
  CheckOverlapCmd->SetGuidance("CheckOverlap: 1 check overlaps when volumes are placed, 0 do not");
  CheckOverlapCmd->SetParameterName("flag",true);
  CheckOverlapCmd->SetDefaultValue(0);
	
// update geometry
  UpdateCmd = new G4UIcmdWithoutParameter("/update",this);
  UpdateCmd->SetGuidance("Update geometry.");
  UpdateCmd->AvailableForStates(G4State_Idle);
	
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

TOFmeterDetectorMessenger::~TOFmeterDetectorMessenger()
{
    delete OutDirCmd;
    delete OutFileCmd;
	delete InDirCmd;
    delete InFileCmd;
    delete GunSeedCmd;
	delete OutputFormatCmd;
	delete OutputTypeCmd;
	delete EventFilterCmd;
	delete TrackTypeCmd;
    delete TrackEdepCmd;
	delete GPSCmd;
    delete DetectorVisualizationCmd;
	delete CheckOverlapCmd;
	delete UpdateCmd;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void TOFmeterDetectorMessenger::SetNewValue(G4UIcommand* command,G4String newValue)
{ 
 extern global_struct global;
	// paths go into fixed buffers of global_struct; say so when one has to be cut
	auto copyPath = [&](char* dest, std::size_t size) {
		if (newValue.size() >= size) {
			G4ExceptionDescription ed;
			ed << command->GetCommandPath() << ": \"" << newValue << "\" is longer than " << size - 1
			   << " characters and is cut to fit";
			G4Exception("TOFmeterDetectorMessenger::SetNewValue", "Messenger001", JustWarning, ed);
		}
		snprintf(dest, size, "%s", newValue.c_str());
	};
	if(command == OutDirCmd) copyPath(global.outdir, sizeof(global.outdir));
	if(command == OutFileCmd) copyPath(global.outfile, sizeof(global.outfile));
	if(command == InDirCmd) copyPath(global.indir, sizeof(global.indir));
	if(command == InFileCmd) copyPath(global.infile, sizeof(global.infile));
  if(command == GunSeedCmd)
  {
      global.seed=(GunSeedCmd->GetNewIntValue(newValue));
      G4Random::setTheSeed(global.seed); // the seed used to be stored but never applied
  }
	if(command == OutputFormatCmd) global.OutputFormat = (OutputFormatCmd->GetNewIntValue(newValue));
	if(command == OutputTypeCmd) global.OutputType = (OutputTypeCmd->GetNewIntValue(newValue));
	if(command == EventFilterCmd) global.EventFilter = (EventFilterCmd->GetNewIntValue(newValue));
	if(command == TrackTypeCmd) global.TrackType = (TrackTypeCmd->GetNewIntValue(newValue));
  if(command == TrackEdepCmd) global.TrackEdep = (TrackEdepCmd->GetNewIntValue(newValue));
	if(command == GPSCmd) global.GPS = (GPSCmd->GetNewIntValue(newValue));
  if(command == DetectorVisualizationCmd) global.DetectorVisualization = (DetectorVisualizationCmd->GetNewIntValue(newValue));
	if(command == CheckOverlapCmd)
	{
		global.CheckOverlap = (CheckOverlapCmd->GetNewIntValue(newValue));
		myDetector->SetCheckOverlaps(global.CheckOverlap != 0);
	}
	if(command == UpdateCmd) myDetector->UpdateGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
