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
/// \file B2/B2a/include/DetectorConstruction.hh
/// \brief Definition of the B2a::DetectorConstruction class
//
// TOF-meter geometry used by TOFmeter.cc.

#ifndef PbDetectorConstruction_h
#define PbDetectorConstruction_h 1

#include "globals.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4ThreeVector.hh"
#include "tls.hh"
#include "G4Material.hh"
#include "G4LogicalVolume.hh"
#include <memory>
#include <unordered_map>
#include <vector>

class G4VPhysicalVolume;
class G4LogicalVolume;
class G4Material;
class G4UserLimits;
class G4GenericMessenger;
class G4UImessenger;

namespace Pb
{

// Role of a volume, used for event-level scoring (TOFmeterSteppingAction); StackSi is passive; CZT: a pixel of the
// CZT plane (/tof/czt/...)
enum class DetectorKind { None, Bar, CameraLayer, StackYSO, StackSi, Absorber, CZT };

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
    DetectorConstruction();  // 声明构造函数
    virtual ~DetectorConstruction();  // 声明析构函数

    G4VPhysicalVolume* Construct() override;
    void ConstructSDandField() override;

    // Rebuild the geometry from the current parameters (/update)
    void UpdateGeometry();

    // Set methods
    void SetMaxStep(G4double);
    void SetCheckOverlaps(G4bool);

    DetectorKind GetKind(const G4LogicalVolume* lv) const;
    // Layers of the Compton detector: the Si/YSO stack and the camera
    G4bool IsComptonDetector(const G4LogicalVolume* lv) const;

    // Thickness of the lead layer on top, 0 when it is not built
    G4double GetLeadThickness() const { return fBuildAbsorber ? fLeadThickness : 0.; }
    // z of the bottom of the setup (Al4, corner beams, lead walls), the ground: 0
    G4double GetSetupBottomZ() const { return fSetupBottomZ; }

    // Passive boxes (/tof/blocks/add, /tof/blocks/clear); spec is
    // "name material x y z dx dy dz unit" with centre and full sizes
    void AddBlock(const G4String& spec);
    void ClearBlocks();

    // Every placed volume with its world-frame centre, axis-aligned size and
    // z range (/tof/det/print)
    void PrintGeometry();

    // The pixel panel (/tof/czt/...: the CZT plane by default), for a source inside its pixels (/tof/intrinsic/)
    struct PixelPanel {
        G4bool built;
        G4String name;                // volumes <name>Pixel (and <name>Panel, the gaps)
        const G4Material* material;   // of the pixels
        G4int pixels;                 // per side
        G4double pixelSize, pitch, thickness;
        G4ThreeVector centre;
    };
    PixelPanel GetPixelPanel() const;

private:
    void DefineMaterials();
    void DefineCommands();
    void SetVisualAttributes();  // 声明可视化属性设置方法
    void ConstructComptonCamera();
    void ConstructTargetAndDegrader();
    void ConstructCZT();
    void ConstructBlocks();
    G4Material* FindMaterial(const G4String& name) const;
    G4Material* TargetMaterial() const;   // the target's material, with its impurity if one is set
    G4Material* CompositionMaterial() const;   // the target from /tof/target/composition
    void SetTargetComposition(const G4String& composition)   // /tof/target/composition; none clears it
    {
        G4String c;
        for (char ch : composition) if (ch != '"') c += ch;
        fTargetComposition = (c == "none") ? G4String() : c;
    }

    G4VPhysicalVolume* fWorldPhys;

    // 逻辑体积指针
    G4LogicalVolume* logic_world;
    G4LogicalVolume* logic_Absorber;
    G4LogicalVolume* logic_framework_Fe;
    G4LogicalVolume* logic_framework_Al;
    G4LogicalVolume* logic_YSO;
    G4LogicalVolume* logic_Silicon;
    G4LogicalVolume* logic_CdZnTe;
    G4LogicalVolume* logic_CameraYSO;
    G4LogicalVolume* logic_CameraLYSO;
    std::vector<G4LogicalVolume*> chamberComponents;

    // 材料指针
    G4Material* world_mat;
    G4Material* Absorber_mat;
    G4Material* framework_Fe_mat;
    G4Material* framework_Al_mat;
    G4Material* fChamberMaterial;
    G4Material* Silicon_mat;
    G4Material* fdetector_mat;
    G4Material* fdetector_mat1;
    G4Material* fLYSO_mat;
    G4int fNbOfChambers;
    G4Material* fTargetMaterial;

    G4UserLimits* fStepLimit;
    G4bool fCheckOverlaps;

    // Parts of the original setup that can be switched off (/tof/det/...)
    G4bool fBuildStations;
    G4double fBarPitch;             // centre-to-centre distance of a station's 9 bars (/tof/det/barPitch)
    G4bool fBottomAlongY;           // the bottom station's bars long along y, as the middle's (/tof/det/bottomAlongY)
    G4bool fBuildFrame;
    G4bool fBuildStack;
    G4bool fBuildAbsorber;
    G4bool fBuildLeadWalls;
    G4double fLeadThickness;        // lead layer on the steel plate (/tof/det/leadThickness)
    G4double fSetupBottomZ;         // bottom of Al4 (the ground), set by Construct()
    G4String fWorldMaterialName;
    G4ThreeVector fWorldSize;

    // Compton camera (/tof/camera/...)
    G4bool fBuildCamera;
    G4ThreeVector fCameraPosition;  // centre of CH2, the entrance layer
    G4double fCameraRotationX;
    G4double fCameraSpacing21;      // CH2-CH1, centre to centre
    G4double fCameraSpacing10;      // CH1-CH0, centre to centre

    // Target and degrader (/tof/target/..., /tof/degrader/...)
    G4bool fBuildTarget;
    G4String fTargetMaterialName;
    G4String fTargetImpurity;               // element mixed into the target (/tof/target/impurity), none if empty
    G4double fTargetImpurityFraction = 0.;  // its atom fraction (/tof/target/impurityFraction)
    G4String fTargetComposition;            // elements and mass percent (/tof/target/composition), none if empty
    G4double fTargetDensity = 0.;           // its density (/tof/target/density)
    G4ThreeVector fTargetSize;
    G4ThreeVector fTargetPosition;
    G4bool fBuildDegrader;
    G4String fDegraderMaterialName;
    G4ThreeVector fDegraderSize;
    G4ThreeVector fDegraderPosition;

    // CZT plane (/tof/czt/...): pixels x pixels CdZnTe pixels of pixelSize x pixelSize x thickness, as the CZT layer of
    // compton_satellite_sim/compton_camera_DSSD (4 x 4 of 25 x 25 x 10 mm, Cd9 Zn1 Te10 at 5.78 g/cm3); off by default
    G4bool fBuildCZT;
    G4ThreeVector fCZTPosition;     // centre of the plane
    G4int fCZTPixels;               // per side
    G4double fCZTPixelSize;
    G4double fCZTThickness;
    G4Material* fCZTMaterial;
    // the panel as another detector (2026-11-03, e.g. a LYSO panel of cells in a reflector): its name, the pixels'
    // material, a pitch larger than the pixels (the gaps of gapMaterial, in a mother volume); the defaults give the CZT
    G4String fCZTName;
    G4String fCZTMaterialName;
    G4double fCZTPitch;
    G4String fCZTGapMaterialName;
    G4double fCZTBackThickness;     // a sheet of the gap material under the pixels (2026-11-04: the LYSO's ESR)
    G4double fCZTFrameThickness;    // a frame around it, on the sides and below (the LYSO's Al)
    G4String fCZTFrameMaterialName;
    G4bool fCZTCoverOnTop;          // the sheet and the frame's closed face on the top (+z, towards the target)

    // Free-form boxes, e.g. lead shielding bricks (/tof/blocks/...)
    struct Block {
        G4String name;
        G4String material;
        G4ThreeVector position;
        G4ThreeVector size;
    };
    std::vector<Block> fBlocks;

    std::unordered_map<const G4LogicalVolume*, DetectorKind> fKinds;
    std::vector<std::unique_ptr<G4GenericMessenger>> fMessengers;
    std::unique_ptr<G4UImessenger> fBlockMessenger;
};

}
#endif
