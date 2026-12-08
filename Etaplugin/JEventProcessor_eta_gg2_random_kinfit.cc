#include "JEventProcessor_eta_gg2_random_kinfit.h"

// JANA / GlueX includes
#include <JANA/JApplication.h>
#include <DANA/DEvent.h>

#include <PID/DChargedTrack.h>
#include <PID/DNeutralParticle.h>
#include <PID/DBeamPhoton.h>
#include <TRACKING/DTrackTimeBased.h>

#include <PID/DEventRFBunch.h>
#include "particleType.h"
#include <TLorentzVector.h>
#include <TVector3.h>
#include <TMath.h>

#include <cmath>
#include <vector>
#include <iostream>
#include <algorithm>
#include <array>
#include "TSystem.h"

#include "TDirectory.h"
#include "TDirectoryFile.h"
#include <KINFITTER/DKinFitter.h>
#include <ANALYSIS/DKinFitUtils_GlueX.h>
#include <memory>
#include <set>


// ======================
// Global counters
// ======================
static long long g_total_events      = 0;
static long long g_events_4gNtrk     = 0;
static long long g_events_no4gNtrk   = 0;

static long long g_events_ge4Gammas_all  = 0;
static long long g_events_ge4Gammas_good = 0;

static long long g_events_validCombo = 0;
static long long g_events_final_pass = 0;

// Combinatoric counters
static long long g_total_combos_all      = 0;
static long long g_total_combos_bestUpd  = 0;

// Failure counters
static long long g_fail_noRF        = 0;
static long long g_fail_noBeam      = 0;
static long long g_fail_noNeutrals  = 0;
static long long g_fail_lt4Photons_all  = 0;
static long long g_fail_lt4Photons_good = 0;
static long long g_fail_noCombo     = 0;
static long long g_fail_noProton    = 0;
static long long g_fail_badBeamDT   = 0;

static long long g_debug_printed_events = 0;

// photon-quality totals (photon-level)
static long long g_gamma_total = 0;
static long long g_gamma_pass  = 0;
static long long g_gamma_fail_E  = 0;
static long long g_gamma_fail_DT = 0;
static long long g_gamma_fail_unk = 0;

static long long g_pass_ECAL=0, g_pass_FCAL=0, g_pass_BCAL=0, g_pass_ECALFCAL=0;
static long long g_failE_ECAL=0, g_failE_FCAL=0, g_failE_BCAL=0, g_failE_ECALFCAL=0;
static long long g_failDT_ECAL=0, g_failDT_FCAL=0, g_failDT_BCAL=0, g_failDT_ECALFCAL=0;
static long long g_gamma_fail_Fid = 0;

// ======================
// Cutflow stages
// ======================
enum ECutStage {
  kStage_All = 0,
  kStage_OneTrack,
  kStage_RF,
  kStage_Beam,
  kStage_Neutrals,
  kStage_GoodProton,
  kStage_Vertex,   
  kStage_NGammasAllGE4,
  kStage_GoodPhotonQuality,
  kStage_ValidCombo,
  kStage_BeamDT,
  kStage_Final,
  kStage_N
};

static long long g_stage_pass[kStage_N] = {0};
static long long g_stage_fail[kStage_N] = {0};
static long long g_stage_pass_tracksum[kStage_N] = {0};
static long long g_stage_fail_tracksum[kStage_N] = {0};

static inline void StagePass(ECutStage s, int ntrk){
  g_stage_pass[s]++;
  g_stage_pass_tracksum[s] += ntrk;
}
static inline void StageFail(ECutStage s, int ntrk){
  g_stage_fail[s]++;
  g_stage_fail_tracksum[s] += ntrk;
}

// ------------------
// Plugin init
// ------------------
extern "C"{
  void InitPlugin(JApplication *app){
    InitJANAPlugin(app);
    app->Add(new JEventProcessor_eta_gg2_random_kinfit());
  }
}

// ------------------
// Constructor/Destructor
// ------------------
JEventProcessor_eta_gg2_random_kinfit::JEventProcessor_eta_gg2_random_kinfit()
{
  SetTypeName(NAME_OF_THIS);
}
JEventProcessor_eta_gg2_random_kinfit::~JEventProcessor_eta_gg2_random_kinfit(){}

// ======================
// Combo helper
// ======================
struct Pi0EtaCombo {
  TLorentzVector pi0;
  TLorentzVector eta;
  TLorentzVector g_pi0_1;
  TLorentzVector g_pi0_2;
  TLorentzVector g_rest_1;
  TLorentzVector g_rest_2;
  double Mpi0 = 0.0;
  double Meta = 0.0;
  bool valid = false;
};

static Pi0EtaCombo BuildPi0EtaFrom4Gammas(const TLorentzVector& g1,
					  const TLorentzVector& g2,
					  const TLorentzVector& g3,
					  const TLorentzVector& g4)
{
  const double mpi0 = 0.1349766;
  Pi0EtaCombo best;
  best.valid = false;
  double bestDiff = 1.0e9;

  auto try_option = [&](const TLorentzVector& a, const TLorentzVector& b,
			const TLorentzVector& c, const TLorentzVector& d)
  {
    TLorentzVector pi0 = a + b;
    TLorentzVector rest = c + d;
    TLorentzVector eta  = pi0 + rest;

    double Mpi0 = pi0.M();
    double diff = std::fabs(Mpi0 - mpi0);

    if (diff < bestDiff) {
      bestDiff = diff;
      best.valid = true;
      best.pi0 = pi0;
      best.eta = eta;
      best.g_pi0_1 = a;
      best.g_pi0_2 = b;
      best.g_rest_1 = c;
      best.g_rest_2 = d;
      best.Mpi0 = Mpi0;
      best.Meta = eta.M();
    }
  };

  try_option(g1, g2, g3, g4);
  try_option(g1, g3, g2, g4);
  try_option(g1, g4, g2, g3);
  return best;
}

struct GoodPhoton {
  const DNeutralParticleHypothesis* hyp = nullptr;
  const DNeutralShower* shower = nullptr;
  TLorentzVector p4;
  int det = -1;
  double E = 0.0;
  double theta_deg = 0.0;
  double dtRF = 0.0;
};
// ------------------
// Init
// ------------------
void JEventProcessor_eta_gg2_random_kinfit::Init()
{
  auto app = GetApplication();
  lockService = app->GetService<JLockService>();

  lockService->RootWriteLock();

  // Save current directory
  TDirectory* savedir = gDirectory;
  // Optional top dir
  TDirectory* top = gDirectory->mkdir("EtaPi0GG2Random");
  top->cd();
  // Stage folders (book in same sequence as fill)
  TDirectory* dirPre           = top->mkdir("00_Pre");
  TDirectory* dirTracks        = top->mkdir("01_Tracks");
  TDirectory* dirRF            = top->mkdir("02_RF");
  TDirectory* dirBeam          = top->mkdir("03_Beam");
  TDirectory* dirNeutrals      = top->mkdir("04_Neutrals");
  TDirectory* dirFidicual      = top->mkdir("04_1_Fidicual");    
  TDirectory* dirProton        = top->mkdir("05_Proton");
  TDirectory* dirPhotonQuality = top->mkdir("06_PhotonQuality");
  TDirectory* dirCombo         = top->mkdir("07_Combo");
  //   TDirectory* dirCombo         = top->mkdir("07_Combo");
  TDirectory* dirFinalW        = top->mkdir("08_FinalWeighted");

  // =========================================================
  // 00_Pre (things you fill immediately)
  // =========================================================
  dirPre->cd();
  H_NTracks = new TH1F("H_NTracks", "Number of charged tracks per event;N_{tracks};Events", 20, -0.5, 19.5);

  // neutral multiplicity (event-level monitoring)
  H_NNeutrals_AllEvt = new TH1F("H_NNeutrals_AllEvt",
				"N(neutral showers) per event (all);N_{neutrals};Events", 20, -0.5, 19.5);

  // =========================================================
  // 01_Tracks
  // =========================================================
  dirTracks->cd();
  H_NTracks_Final = new TH1F("H_NTracks_Final",
			     "Number of charged tracks (final selected events);N_{tracks};Events", 20, -0.5, 19.5);

  H_NTracks_InTime  = new TH1F("H_NTracks_InTime",
			       "Number of charged tracks (events with in-time beam);N_{tracks};Events", 20, -0.5, 19.5);

  H_NTracks_OutTime = new TH1F("H_NTracks_OutTime",
			       "Number of charged tracks (events with out-of-time beam);N_{tracks};Events", 20, -0.5, 19.5);

  // NEW: weighted track multiplicity (sideband subtraction)
  H_NTracks_WeightedEvt = new TH1F("H_NTracks_WeightedEvt",
				   "Number of charged tracks (weighted by beam sidebands);N_{tracks};Weighted counts", 20, -0.5, 19.5);
  H_NTracks_protoncand_WeightedEvt = new TH1F("H_NTracks_protoncand_WeightedEv",
					      "Number of charged tracks (proton candidate) (weighted by beam sidebands);N_{proton candidate};Weighted counts", 20, -0.5, 19.5);

  // =========================================================
  // 02_RF (you can add RF monitoring later if desired)
  // =========================================================
  dirRF->cd();

  // =========================================================
  // 03_Beam
  // =========================================================
  dirBeam->cd();
  H_Proton_BeamDT = new TH1F("H_Proton_BeamDT",
			     "t_{p}-t_{#gamma} (all beam candidates kept);#Deltat [ns];Counts", 600, -30.0, 30.0);

  // =========================================================
  // 04_Neutrals
  // =========================================================
  dirNeutrals->cd();
  H_NNeutrals_Pre   = new TH1F("H_NNeutrals_Pre",   "N(neutrals) per event (pre);N_{neutrals};Events",   20, -0.5, 19.5);
  H_NNeutrals_Pre2  = new TH1F("H_NNeutrals_Pre2",  "N(neutrals) after good proton;N_{neutrals};Events", 20, -0.5, 19.5);
  H_NNeutrals_Final = new TH1F("H_NNeutrals_Final", "N(neutrals) per event (final);N_{neutrals};Events", 20, -0.5, 19.5);

  H_NNeutrals_InTimeEvt = new TH1F("H_NNeutrals_InTimeEvt",
				   "N(neutral showers) per event (has in-time beam);N_{neutrals};Events", 20, -0.5, 19.5);

  H_NNeutrals_OutTimeEvt = new TH1F("H_NNeutrals_OutTimeEvt",
				    "N(neutral showers) per event (has out-of-time beam);N_{neutrals};Events", 20, -0.5, 19.5);

  // NEW: weighted neutral multiplicity (sideband subtraction)
  H_NNeutrals_WeightedEvt = new TH1F("H_NNeutrals_WeightedEvt",
				     "N(neutral showers) per event (weighted by beam sidebands);N_{neutrals};Weighted counts", 20, -0.5, 19.5);
  H_NNeutrals_photon_WeightedEvt = new TH1F("H_NNeutrals_photon_WeightedEvt",
					    "N(good photon candidate cut applied on neutral shower) per event (weighted by beam sidebands);N_{Good photons};Weighted counts", 20, -0.5, 19.5);
     
       
  dirFidicual->cd();    // --- Fiducial diagnostic histos ---
  H_FCAL_posrel_XY_All  = new TH2F("H_FCAL_posrel_XY_All",  "FCAL pos_{rel} XY (all);x_{rel} [cm];y_{rel} [cm]", 240, -120, 120, 240, -120, 120);
  H_FCAL_posrel_XY_Pass = new TH2F("H_FCAL_posrel_XY_Pass",  "FCAL pos_{rel} XY (pass fid);x_{rel} [cm];y_{rel} [cm]", 240, -120, 120, 240, -120, 120);
  H_FCAL_posrel_R_All   = new TH1F("H_FCAL_posrel_R_All",  "FCAL R_{rel} = #sqrt{x_{rel}^{2}+y_{rel}^{2}} (all);R_{rel} [cm];Counts", 240, 0, 120);
  H_FCAL_posrel_R_Pass  = new TH1F("H_FCAL_posrel_R_Pass",  "FCAL R_{rel} (pass fid);R_{rel} [cm];Counts", 240, 0, 120);

  // Check FCAL center stability across run (should be a delta-like peak)
  H_FCALCenter_X = new TH1F("H_FCALCenter_X","FCAL center X from geometry;X_{c} [cm];Counts", 200, -10, 10);
  H_FCALCenter_Y = new TH1F("H_FCALCenter_Y","FCAL center Y from geometry;Y_{c} [cm];Counts", 200, -10, 10);
  H_FCALCenter_Z = new TH1F("H_FCALCenter_Z","FCAL center Z from geometry;Z_{c} [cm];Counts", 400, 500, 800);

  // Optional hole-veto visual
  H_FCAL_posrel_absX_All = new TH1F("H_FCAL_posrel_absX_All","FCAL |x_{rel}| (all);|x_{rel}| [cm];Counts", 200, 0, 20);
  H_FCAL_posrel_absY_All = new TH1F("H_FCAL_posrel_absY_All","FCAL |y_{rel}| (all);|y_{rel}| [cm];Counts", 200, 0, 20);

  // BCAL z fid check (optional)
  H_BCAL_z_All  = new TH1F("H_BCAL_z_All","BCAL shower z (all);z [cm];Counts", 500, 0, 500);
  H_BCAL_z_Pass = new TH1F("H_BCAL_z_Pass","BCAL shower z (pass fid);z [cm];Counts", 500, 0, 500);

  H_BCAL_Ncell_All  = new TH1F("H_BCAL_Ncell_All",  "BCAL N_{cell} (all);N_{cell};Counts", 10, 0, 10);

  H_BCAL_Ncell_Pass = new TH1F("H_BCAL_Ncell_Pass", "BCAL N_{cell} (pass cuts);N_{cell};Counts", 10, 0, 10);
   					     
  // =========================================================
  // 05_Proton
  // =========================================================
  dirProton->cd();
  H_Proton_p = new TH1F("H_Proton_p", "Proton momentum (best candidate);p [GeV/c];Counts", 200, 0.0, 10.0);

  H_Proton_dEdxCDC_vs_p = new TH2F("H_Proton_dEdxCDC_vs_p",
				   "Proton dE/dx_{CDC} vs p;p [GeV/c];dE/dx_{CDC} [keV/cm]",
				   200, 0.0, 10.0, 200, 0.0, 100.0);

  hyproton_time    = new TH1F("proton_time",    "Proton time (t);t [ns];Counts", 600, -30., 30.);
  hyproton_time_t0 = new TH1F("proton_time_t0", "Proton vertex time (t0);t_{0} [ns];Counts", 600, -30., 30.);

  // NEW: pass/fail dE/dx
  H_Proton_dEdxCDC_vs_p_Pass = new TH2F("H_Proton_dEdxCDC_vs_p_Pass",
					"Proton CDC dE/dx vs p (PASS dE/dx cut);p [GeV/c];dE/dx [keV/cm]",
					200, 0.0, 10.0, 200, 0.0, 100.0);

  H_Proton_dEdxCDC_vs_p_Fail = new TH2F("H_Proton_dEdxCDC_vs_p_Fail",
					"Proton CDC dE/dx vs p (FAIL dE/dx cut);p [GeV/c];dE/dx [keV/cm]",
					200, 0.0, 10.0, 200, 0.0, 100.0);
   
  H_VertexZ_All = new TH1F("H_VertexZ_All",
			   "Proton vertex z (all after best proton);z_{vtx} [cm];Events",
			   400, 0.0, 200.0);

  H_VertexZ_Pass = new TH1F("H_VertexZ_Pass",
			    "Proton vertex z (pass target window);z_{vtx} [cm];Events",
			    400, 0.0, 200.0);



  // =========================================================
  // 06_PhotonQuality + occupancy + angles + dtRF
  // =========================================================
  dirPhotonQuality->cd();

  H_NPhotons_NP = new TH1F("H_NPhotons_NP",
			   "Number of #gamma (DNeutralParticle, Gamma hyp);N_{#gamma};Events",
			   17, -1, 16);

  H_Gamma_DeltaRF = new TH1F("H_Gamma_DeltaRF", "#Delta t(#gamma - RF);t_{#gamma} - t_{proton} [ns];Counts", 400, -20., 20.);
  H_Gamma_Theta = new TH1F("H_Gamma_Theta", "Photon #theta (all detectors);#theta_{#gamma} [deg];Counts", 180, 0.0, 180.0);
  H_Gamma_Phi   = new TH1F("H_Gamma_Phi",   "Photon #phi (all detectors);#phi_{#gamma} [deg];Counts",   180, -180.0, 180.0);

  H_FCAL_XY      = new TH2F("H_FCAL_XY",      "FCAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);
  H_FCAL_E       = new TH1F("H_FCAL_E",       "FCAL shower energy;E [GeV];Counts", 200, 0.0, 5.0);
  H_FCAL_DeltaT  = new TH1F("H_FCAL_DeltaTP",  "FCAL #Delta t (shower - proton);#Delta t [ns];Counts", 400, -20., 20.);
  H_FCAL_E_vs_Dt = new TH2F("H_FCAL_E_vs_Dt", "FCAL E vs #Delta t;E [GeV];#Delta t [ns]", 200, 0.0, 5.0, 400, -20., 20.);
  H_FCAL_Theta = new TH1F("H_FCAL_Theta", "FCAL photon (only ECAL position cut applied) #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 40.0);
  H_FCAL_Phi   = new TH1F("H_FCAL_Phi",   "FCAL photon #phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);

  H_BCAL_XY      = new TH2F("H_BCAL_XY",      "BCAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);
  H_BCAL_E       = new TH1F("H_BCAL_E",       "BCAL shower energy;E [GeV];Counts", 200, 0.0, 5.0);
  H_BCAL_DeltaT  = new TH1F("H_BCAL_DeltaT",  "BCAL #Delta t (shower - proton);#Delta t [ns];Counts", 400, -20., 20.);
  H_BCAL_E_vs_Dt = new TH2F("H_BCAL_E_vs_Dt", "BCAL E vs #Delta t;E [GeV];#Delta t [ns]", 200, 0.0, 5.0, 400, -20., 20.);
  H_BCAL_Theta = new TH1F("H_BCAL_Theta", "BCAL photon (only ECAL position cut applied) #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 180.0);
  H_BCAL_Phi   = new TH1F("H_BCAL_Phi",   "BCAL photon #phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);

  H_ECAL_XY      = new TH2F("H_ECAL_XY",      "ECAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);
  H_ECAL_E       = new TH1F("H_ECAL_E",       "ECAL shower energy;E [GeV];Counts", 200, 0.0, 8.0);
  H_ECAL_DeltaT  = new TH1F("H_ECAL_DeltaT",  "ECAL #Delta t (shower - proton);#Delta t [ns];Counts", 400, -20., 20.);
  H_ECAL_E_vs_Dt = new TH2F("H_ECAL_E_vs_Dt", "ECAL E vs #Delta t;E [GeV];#Delta t [ns]", 200, 0.0, 8.0, 400, -20., 20.);
  H_ECAL_Theta = new TH1F("H_ECAL_Theta", "ECAL photon (only ECAL position cut applied) #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 40.0);
  H_ECAL_Phi   = new TH1F("H_ECAL_Phi",   "ECAL photon #phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);

  H_ECALFCAL_XY      = new TH2F("H_ECALFCAL_XY",      "ECAL_FCAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);
  H_ECALFCAL_E       = new TH1F("H_ECALFCAL_E",       "ECAL_FCAL shower energy;E [GeV];Counts", 200, 0.0, 5.0);
  H_ECALFCAL_DeltaT  = new TH1F("H_ECALFCAL_DeltaT",  "ECAL_FCAL #Delta t (shower - proton);#Delta t [ns];Counts", 400, -20., 20.);
  H_ECALFCAL_E_vs_Dt = new TH2F("H_ECALFCAL_E_vs_Dt", "ECAL_FCAL E vs #Delta t;E [GeV];#Delta t [ns]", 200, 0.0, 5.0, 400, -20., 20.);
  H_ECALFCAL_Theta = new TH1F("H_ECALFCAL_Theta", "ECAL_FCAL photon #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 40.0);
  H_ECALFCAL_Phi   = new TH1F("H_ECALFCAL_Phi",   "ECAL_FCAL photon #phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);

  // timing ALL vs GOOD per detector
  H_dTRF_ECAL_All = new TH1F("H_dTRF_ECAL_All", "ECAL #Deltat (#gamma-proton), all;#Deltat [ns];Counts", 400, -20, 20);
  H_dTRF_FCAL_All = new TH1F("H_dTRF_FCAL_All", "FCAL #Deltat (#gamma-proton), all;#Deltat [ns];Counts", 400, -20, 20);
  H_dTRF_BCAL_All = new TH1F("H_dTRF_BCAL_All", "BCAL #Deltat (#gamma-proton), all;#Deltat [ns];Counts", 400, -20, 20);
  H_dTRF_ECALFCAL_All = new TH1F("H_dTRF_ECALFCAL_All", "ECALFCAL #Deltat (#gamma-proton), all;#Deltat [ns];Counts", 400, -20, 20);

  H_dTRF_ECAL_Good = new TH1F("H_dTRF_ECAL_Good", "ECAL #Deltat (#gamma-proton), good;#Deltat [ns];Counts", 400, -20, 20);
  H_dTRF_FCAL_Good = new TH1F("H_dTRF_FCAL_Good", "FCAL #Deltat (#gamma- proton), good;#Deltat [ns];Counts", 400, -20, 20);
  H_dTRF_BCAL_Good = new TH1F("H_dTRF_BCAL_Good", "BCAL #Deltat (#gamma-proton), good;#Deltat [ns];Counts", 400, -20, 20);
  H_dTRF_ECALFCAL_Good = new TH1F("H_dTRF_ECALFCAL_Good", "ECALFCAL #Deltat (#gamma-proton), good;#Deltat [ns];Counts", 400, -20, 20);

  H_ECAL_XY_Good = new TH2F("H_ECAL_XY_Good",      "ECAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);
  H_ECAL_E_Good = new TH1F("H_ECAL_E_Good",       "ECAL shower energy;E [GeV];Counts", 200, 0.0, 8.0);
  H_FCAL_E_Good = new TH1F("H_FCAL_E_Good",       "FCAL shower energy;E [GeV];Counts", 200, 0.0, 8.0);
  H_BCAL_E_Good = new TH1F("H_BCAL_E_Good",       "BCAL shower energy;E [GeV];Counts", 200, 0.0, 5.0);
  H_BCAL_XY_Good  = new TH2F("H_BCAL_XY_Good",      "BCAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);	    
  H_FCAL_XY_Good      = new TH2F("H_FCAL_XY_Good",      "FCAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);	    
  H_BCAL_E_vs_Dt_Good = new TH2F("H_BCAL_E_vs_Dt_Good", "BCAL E vs #Delta t;E [GeV];#Delta t [ns]", 200, 0.0, 5.0, 400, -20., 20.);
  H_ECALFCAL_XY_Good      = new TH2F("H_ECALFCAL_XY_Good",      "ECAL_FCAL shower XY;X [cm];Y [cm]", 200, -120., 120., 200, -120., 120.);

  H_E_vs_Rrel_Good = new TH2F("H_E_vs_Rrel_Good",  "E vs R_{rel} (good photons);R_{rel} [cm];E [GeV]",  240, 0.0, 120.0, 200, 0.0, 10.0);
  H_ECAL_E_vs_Rrel_Good = new TH2F("H_ECAL_E_vs_Rrel_Good",  "E vs R_{rel} (good photons);R_{rel} [cm];E [GeV]",  240, 0.0, 120.0, 200, 0.0, 10.0);
   
  H_FCAL_Theta_Good = new TH1F("H_FCAL_Theta_Good", "FCAL photon (good photons) #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 40.0);
  H_FCAL_Phi_Good   = new TH1F("H_FCAL_Phi_Good",   "FCAL photon (good photons) #phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);

  H_BCAL_Theta_Good = new TH1F("H_BCAL_Theta_Good", "BCAL photon (good photons) #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 180.0);
  H_BCAL_Phi_Good   = new TH1F("H_BCAL_Phi_Good",   "BCAL photon (good photons) #phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);

  H_ECAL_Theta_Good = new TH1F("H_ECAL_Theta_Good", "ECAL photon (good photons) #theta;#theta_{#gamma} [deg];Counts", 180, 0.0, 40.0);
  H_ECAL_Phi_Good   = new TH1F("H_ECAL_Phi_Good",   "ECAL photon (good photons)#phi;#phi_{#gamma} [deg];Counts",     180, -180.0, 180.0);
  ///////////////////////////////////
  H_ECAL_E_vs_Theta_Good = new TH2F("H_ECAL_E_vs_Theta_Good", "ECAL: E vs #theta (good photons);#theta [deg];E [GeV]", 180, 0.0, 10.0, 200, 0.0, 10.0);
  H_ECAL_dTRF_vs_Theta_Good = new TH2F("H_ECAL_dTRF_vs_Theta_Good", "ECAL: #Delta t vs #theta (good photons);#theta [deg];#Delta t [ns]", 180, 0.0, 10.0, 400, -10.0, 10.0);
  // Same but ONLY for events that end with Ngood >= 4:
  H_ECAL_E_vs_Theta_GoodGE4 = new TH2F("H_ECAL_E_vs_Theta_GoodGE4",  "ECAL: E vs #theta (good photons, events Ngood#geq4);#theta [deg];E [GeV]",  180, 0.0, 10.0, 200, 0.0, 10.0);
  H_ECAL_dTRF_vs_Theta_GoodGE4 = new TH2F("H_ECAL_dTRF_vs_Theta_GoodGE4",  "ECAL: #Delta t vs #theta (good photons, events Ngood#geq4);#theta [deg];#Delta t [ns]",180, 0.0, 10.0, 400, -10.0, 10.0);

  H_FCAL_E_vs_Theta_Good = new TH2F("H_FCAL_E_vs_Theta_Good",   "FCAL: E vs #theta (good photons);#theta [deg];E [GeV]",  180, 0.0, 40.0, 200, 0.0, 10.0);
  H_FCAL_dTRF_vs_Theta_Good = new TH2F("H_FCAL_dTRF_vs_Theta_Good",  "FCAL: #Delta t vs #theta (good photons);#theta [deg];#Delta t [ns]",  180, 0.0, 15.0, 400, -10.0, 10.0);

  H_FCAL_E_vs_Theta_GoodGE4 = new TH2F("H_FCAL_E_vs_Theta_GoodGE4",  "FCAL: E vs #theta (good photons, events Ngood#geq4);#theta [deg];E [GeV]",  180, 0.0, 15.0, 200, 0.0, 10.0);
  H_FCAL_dTRF_vs_Theta_GoodGE4 = new TH2F("H_FCAL_dTRF_vs_Theta_GoodGE4",  "FCAL: #Delta t vs #theta (good photons, events Ngood#geq4);#theta [deg];#Delta t [ns]",  180, 0.0, 15.0, 400, -10.0, 10.0);

  H_BCAL_E_vs_Theta_Good = new TH2F("H_BCAL_E_vs_Theta_Good",   "BCAL: E vs #theta (good photons);#theta [deg];E [GeV]",  180, 5.0, 40.0, 200, 0.0, 5.0);
  H_BCAL_dTRF_vs_Theta_Good = new TH2F("H_BCAL_dTRF_vs_Theta_Good",  "BCAL: #Delta t vs #theta (good photons);#theta [deg];#Delta t [ns]",  180, 5.0, 40.0, 400, -10.0, 10.0);

  H_BCAL_E_vs_Theta_GoodGE4 = new TH2F("H_BCAL_E_vs_Theta_GoodGE4",  "BCAL: E vs #theta (good photons, events Ngood#geq4);#theta [deg];E [GeV]",  180, 5.0, 40.0, 200, 0.0, 5.0);
  H_BCAL_dTRF_vs_Theta_GoodGE4 = new TH2F("H_BCAL_dTRF_vs_Theta_GoodGE4",  "BCAL: #Delta t vs #theta (good photons, events Ngood#geq4);#theta [deg];#Delta t [ns]",  180, 5.0, 40.0, 400, -10.0, 10.0);
  // monitoring histos (your originals)
  H_NPhotons_Final = new TH1F("H_NPhotons_Final", "Number of #gamma (final selected events);N_{#gamma};Events", 17, -0.5, 16.5);

  H_NProtonCand_Pre = new TH1F("H_NProtonCand_Pre",
			       "Number of proton candidates hypothesis per event (pre de/dx);N_{p-cand};Events", 10, -0.5, 9.5);

  H_NProtonCand_Pre2 = new TH1F("H_NProtonCand_Pre2",
				"Number of good proton candidates per event (after de/dx);N_{p-cand};Events", 10, -0.5, 9.5);

  H_NProtonCand_Final = new TH1F("H_NProtonCand_Final",
				 "Number of proton candidates per event (final selected);N_{p-cand};Events", 10, -0.5, 9.5);

  H_NGamma_All_Pre   = new TH1F("H_NGamma_All_Pre",   "N(#gamma hyp) per event (pre);N_{#gamma hyp};Events",   20, -0.5, 19.5);
  H_NGamma_All_Final = new TH1F("H_NGamma_All_Final", "N(#gamma hyp) per event (final);N_{#gamma hyp};Events", 20, -0.5, 19.5);

  H_NGamma_FCAL_Pre     = new TH1F("H_NGamma_FCAL_Pre",     "N(#gamma hyp) in FCAL (pre);N;Events",      10, -0.5, 9.5);
  H_NGamma_ECAL_Pre     = new TH1F("H_NGamma_ECAL_Pre",     "N(#gamma hyp) in ECAL (pre);N;Events",      10, -0.5, 9.5);
  H_NGamma_BCAL_Pre     = new TH1F("H_NGamma_BCAL_Pre",     "N(#gamma hyp) in BCAL (pre);N;Events",      10, -0.5, 9.5);
  H_NGamma_ECALFCAL_Pre = new TH1F("H_NGamma_ECALFCAL_Pre", "N(#gamma hyp) in ECAL_FCAL (pre);N;Events", 10, -0.5, 9.5);

  H_NGamma_FCAL_Final     = new TH1F("H_NGamma_FCAL_Final",     "N(#gamma hyp) in FCAL (final chosen-4);N;Events",      10, -0.5, 9.5);
  H_NGamma_ECAL_Final     = new TH1F("H_NGamma_ECAL_Final",     "N(#gamma hyp) in ECAL (final chosen-4);N;Events",      10, -0.5, 9.5);
  H_NGamma_BCAL_Final     = new TH1F("H_NGamma_BCAL_Final",     "N(#gamma hyp) in BCAL (final chosen-4);N;Events",      10, -0.5, 9.5);
  H_NGamma_ECALFCAL_Final = new TH1F("H_NGamma_ECALFCAL_Final", "N(#gamma hyp) in ECAL_FCAL (final chosen-4);N;Events", 10, -0.5, 9.5);

  // NEW: Good gamma multiplicity per event
  H_NGamma_Good_Final = new TH1F("H_NGamma_Good_Final",
				 "N(good #gamma) per event;N_{good #gamma};Events", 20, -0.5, 19.5);

  // =========================================================
  // 07_Combo
  // =========================================================
  dirCombo->cd();

    
  H_KinFitChi2 = new TH1F( "H_KinFitChi2", "4C kinematic-fit #chi^{2};#chi^{2};Weighted counts",  200, 0.0, 100.0);
  H_KinFitCL = new TH1F(  "H_KinFitCL",  "4C kinematic-fit confidence level;CL;Weighted counts",  1000, 0.0, 1.0);
  H_KinFitNDF = new TH1F(  "H_KinFitNDF",  "4C kinematic-fit NDF;NDF;Weighted counts",  20, -0.5, 19.5);
  /////
  H_Chi2_etaPi0_NP = new TH1F("H_Chi2_etaPi0_NP", "Chi2 of #eta#rightarrow#pi^{0}#gamma#gamma candidate;#chi^{2};Counts",  200, 0.0, 50.0);
  dirPhotonQuality->cd();
  H_FCAL_TOFmatch = new TH1F("H_FCAL_TOFmatch",   "FCAL TOF match;dTOF_{FCAL}_match;Counts", 5, -0.5, 4.5);
  H_ECAL_TOFmatch = new TH1F("H_ECAL_TOFmatch",   "ECAL TOF match;dTOF_{ECAL}_match;Counts", 5, -0.5, 4.5);
  H_ECALFCAL_TOFmatch = new TH1F("H_ECALFCAL_TOFmatch",   "ECAL_FCAL (transition) TOF match;match flag;Counts", 5, -0.5, 4.5);
  // --- TOF distance-to-shower diagnostics (dr = sqrt(dx^2 + dy^2)) ---
  H_FCAL_TOFdr_all = new TH1F("H_FCAL_TOFdr_all",  "FCAL #DeltaR(shower-TOF) (all);#DeltaR [cm];Counts",  300, 0.0, 300.0);

  H_FCAL_TOFdr_inRF = new TH1F("H_FCAL_TOFdr_inRF",  "FCAL #DeltaR(shower-TOF) (TOF RF-in-time only);#DeltaR [cm];Counts",  200, 0.0, 40.0);

  H_ECAL_TOFdr_all = new TH1F("H_ECAL_TOFdr_all",  "ECAL #DeltaR(shower-TOF) (all);#DeltaR [cm];Counts",  300, 0.0, 300.0);

  H_ECAL_TOFdr_inRF = new TH1F("H_ECAL_TOFdr_inRF",  "ECAL #DeltaR(shower-TOF) (TOF RF-in-time only);#DeltaR [cm];Counts",  200, 0.0, 40.0);

  H_Emax_AllECAL = new TH1F("H_Emax_AllECAL",  "Maximum ECAL shower energy among all good photons;E^{ECAL}_{max} [GeV];Events", 100, 0.0, 10.0);
  H_Emax_AllECAL_FinalW = new TH1F("H_Emax_AllECAL_FinalW",  "Maximum ECAL shower energy among all good photons;E^{ECAL}_{max} [GeV];Weighted counts",  100, 0.0, 10.0);
  H_Emax_AllFCAL = new TH1F("H_Emax_AllFCAL",    "Maximum FCAL shower energy among all good photons;E^{FCAL}_{max} [GeV];Events",    100, 0.0, 10.0);
  H_Emax_AllFCAL_FinalW = new TH1F("H_Emax_AllFCAL_FinalW",    "Maximum FCAL shower energy among all good photons;E^{FCAL}_{max} [GeV];Weighted counts",    100, 0.0, 10.0);
    
  // =========================================================
  // 08_FinalWeighted (physics results: these will be filled with weight)
  // =========================================================
  dirFinalW->cd();
  ///////////////////////
  H_Mpi0_afterKinFitCL = new TH1F( "H_Mpi0_afterKinFitCL", "M(#pi^{0}) after kinfit CL cut (measured);M(#gamma#gamma) [GeV];Weighted counts", 100, 0.0, 1.0);
  H_Meta_afterKinFitCL = new TH1F( "H_Meta_afterKinFitCL", "M(#eta) after kinfit CL cut(measured);M(4#gamma) [GeV];Weighted counts", 100, 0.3, 1.3);
  
  H_MggRest_afterKinFitCL = new TH1F("H_MggRest_afterKinFitCL",    " M(rest #gamma#gamma) after kinfit CL cut (measured);M(#gamma#gamma) [GeV];Weighted counts", 100, 0.0, 1.0);
  H_MM2_gpep_afterKinFitCL = new TH1F( "H_MM2_gpep_afterKinFitCL", "Missing mass^{2} after 4C kinfit CL cut;MM^{2} [(GeV/c^{2})^{2}];Weighted counts", 400, -0.5, 0.5);
  H_ME_gpep_afterKinFitCL = new TH1F( "H_ME_gpep_afterKinFitCL", "Missing energy after 4C kinfit CL cut;ME [GeV];Weighted counts", 400, -5.0, 5.0 );
  H_Coplanarity_afterKinFitCL = new TH1F( "H_Coplanarity_afterKinFitCL", "Coplanarity after 4C kinfit CL cut;|#Delta#phi(p,#eta)| [deg];Weighted counts", 200, 100.0, 300.0);

  H_Meta_KinFit = new TH1F( "H_Meta_KinFit", "Fitted M(#eta) from 4#gamma after 4C kinfit CL cut;M(4#gamma)_{fit} [GeV];Weighted counts",  100, 0.3, 1.3);
  H_Mpi0_KinFit = new TH1F(  "H_Mpi0_KinFit",   "Fitted M(#pi^{0}) after 4C kinfit CL cut;M(#gamma#gamma)_{fit} [GeV];Weighted counts",   100, 0.0, 1.0);
  H_MggRest_KinFit = new TH1F(   "H_MggRest_KinFit",  "Fitted M(rest #gamma#gamma) after 4C kinfit CL cut;M(#gamma#gamma)_{fit} [GeV];Weighted counts", 100, 0.0, 1.0);
  H_MM2_gpep_KinFit = new TH1F(  "H_MM2_gpep_KinFit",  "Fitted missing mass^{2} after 4C kinfit CL cut;MM^{2}_{fit} [(GeV/c^{2})^{2}];Weighted counts",  400, -0.5, 0.5);
  H_ME_gpep_KinFit = new TH1F(  "H_ME_gpep_KinFit",  "Fitted missing energy after 4C kinfit CL cut;ME_{fit} [GeV];Weighted counts", 400, -5.0, 5.0);
  H_Coplanarity_KinFit = new TH1F(  "H_Coplanarity_KinFit",  "Fitted coplanarity after 4C kinfit CL cut;#Delta#phi(p,#eta)_{fit} [deg];Weighted counts",  200, 100.0, 300.0);



  //////////////////////
  H_Emin_Chosen4 = new TH1F("H_Emin_Chosen4",
			    "Minimum photon energy among chosen 4#gamma;E_{min} [GeV];Weighted counts",
			    100, 0.0, 10.0);
  H2_Emin_vs_Meta = new TH2F(
			     "H2_Emin_vs_Meta",
			     "E_{min}(chosen 4#gamma) vs M(#eta);E_{min} [GeV];M_{4#gamma} [GeV]",
			     100, 0.0, 10.0,
			     200, 0.3, 1.3
			     );
  H_Emax_Chosen4 = new TH1F("H_Emax_Chosen4",
			    "Maximum photon energy among chosen 4#gamma;E_{max} [GeV];Weighted counts",
			    100, 0.0, 10.0);
  H_Mpi0_from4g_NP = new TH1F("H_Mpi0_from4g_NP", "M(#pi^{0}) from 4#gamma (DNeutralParticle);M(#gamma#gamma) [GeV];Counts", 100, 0.0, 1.0);
  H_Meta_from4g_NP = new TH1F("H_Meta_from4g_NP", "M(#eta) from 4#gamma (DNeutralParticle);M(4#gamma) [GeV];Counts",  100, 0.3, 1.3);
  H_Mgg_rest_NP = new TH1F("H_Mgg_rest_NP", "M(#gamma#gamma) (rest pair) in #eta#rightarrow#pi^{0}#gamma#gamma;M(#gamma#gamma) [GeV];Counts", 100, 0.0, 1.0);

  H_MpEta_NP = new TH1F("H_MpEta_NP", "M(p + #eta) (DNeutralParticle method);M(p#eta) [GeV];Counts", 400, 0.8, 3.0);
  H_MM2_gpep = new TH1F("H_MM2_gpep", "Missing mass^{2} for #gamma p #rightarrow #eta p;MM^{2} [(GeV/c^{2})^{2}];Counts", 400, -0.5, 0.5);
  H_ME_gpep = new TH1F("H_ME_gpep", "Missing Energy for #gamma p #rightarrow #eta p;ME GeV;Counts",  400, -5, 5);
  H_W_NP = new TH1F("H_W_NP", "W = #sqrt{s} for #gamma p #rightarrow X;W [GeV];Counts",  400, 1.0, 5.0);
  H_Coplanarity_pEta = new TH1F("H_Coplanarity_pEta", "Coplanarity: |#Delta#phi(p,#eta)|;|#Delta#phi| [deg];Weighted counts", 200, 100, 300);

  // --- Weighted FINAL detector energy spectra (good photons) ---
  H_ECAL_E_FinalW = new TH1F("H_ECAL_E_FinalW",
			     "ECAL shower energy (final selected, weighted);E [GeV];Weighted counts",
			     50, 0.0, 5.0);

  H_FCAL_E_FinalW = new TH1F("H_FCAL_E_FinalW",
			     "FCAL shower energy (final selected, weighted);E [GeV];Weighted counts",
			     50, 0.0, 5.0);

  H_BCAL_E_FinalW = new TH1F("H_BCAL_E_FinalW",
			     "BCAL shower energy (final selected, weighted);E [GeV];Weighted counts",
			     50, 0.0, 5.0);

  // --- Weighted FINAL proton dE/dx vs p (after your best-proton + cuts) ---
  H_Proton_dEdxCDC_vs_p_FinalW = new TH2F("H_Proton_dEdxCDC_vs_p_FinalW",
					  "Proton dE/dx_{CDC} vs p (final selected, weighted);p [GeV/c];dE/dx_{CDC} [keV/cm]",
					  100, 0.0, 10.0, 100, 0.0, 100.0);

  // topology1
  H_Topology4G_Final = new TH1F("H_Topology4G_Final",
				"Chosen 4#gamma topology (final);Topology;Events", 5, -0.5, 4.5);
  H_Topology4G_Final->GetXaxis()->SetBinLabel(1, "ECAL-only");
  H_Topology4G_Final->GetXaxis()->SetBinLabel(2, "FCAL-only");
  H_Topology4G_Final->GetXaxis()->SetBinLabel(3, "BCAL-only");
  H_Topology4G_Final->GetXaxis()->SetBinLabel(4, "ECALFCAL-only");
  H_Topology4G_Final->GetXaxis()->SetBinLabel(5, "Mixed");

  H_Topology4G_Detailed_Final = new TH1F("H_Topology4G_Detailed_Final",
					 "Chosen 4#gamma detailed topology (final);Category;Events", 6, -0.5, 5.5);
  H_Topology4G_Detailed_Final->GetXaxis()->SetBinLabel(1, "ECAL4");
  H_Topology4G_Detailed_Final->GetXaxis()->SetBinLabel(2, "ECAL3+Other1");
  H_Topology4G_Detailed_Final->GetXaxis()->SetBinLabel(3, "ECAL2+Other2");
  H_Topology4G_Detailed_Final->GetXaxis()->SetBinLabel(4, "ECAL1+Other3");
  H_Topology4G_Detailed_Final->GetXaxis()->SetBinLabel(5, "ECAL0 (No ECAL)");
  H_Topology4G_Detailed_Final->GetXaxis()->SetBinLabel(6, "Weird/Unknown");

  H_Topology4G_Pattern_Final = new TH1F("H_Topology4G_Pattern_Final",
					"Chosen 4#gamma pattern (final);Pattern;Events", 5, -0.5, 4.5);
  H_Topology4G_Pattern_Final->GetXaxis()->SetBinLabel(1, "4-0-0-0");
  H_Topology4G_Pattern_Final->GetXaxis()->SetBinLabel(2, "3-1-0-0");
  H_Topology4G_Pattern_Final->GetXaxis()->SetBinLabel(3, "2-2-0-0");
  H_Topology4G_Pattern_Final->GetXaxis()->SetBinLabel(4, "2-1-1-0");
  H_Topology4G_Pattern_Final->GetXaxis()->SetBinLabel(5, "1-1-1-1");

  // topo correlation 2D
  H2_Topo5_vs_Meta  = new TH2F("H2_Topo5_vs_Meta",  "Topology(5) vs M(#eta);Topology;M_{4#gamma} [GeV]", 5, -0.5, 4.5, 400, 0.3, 1.3);
  H2_Topo5_vs_Mpi0  = new TH2F("H2_Topo5_vs_Mpi0",  "Topology(5) vs M(#pi^{0});Topology;M_{#gamma#gamma} [GeV]", 5, -0.5, 4.5, 400, 0.0, 0.3);
  H2_Topo5_vs_Mrest = new TH2F("H2_Topo5_vs_Mrest", "Topology(5) vs M(rest #gamma#gamma);Topology;M_{#gamma#gamma}^{rest} [GeV]", 5, -0.5, 4.5, 400, 0.0, 1.0);

  H2_Topo5_vs_Meta->GetXaxis()->SetBinLabel(1,"ECAL-only");
  H2_Topo5_vs_Meta->GetXaxis()->SetBinLabel(2,"FCAL-only");
  H2_Topo5_vs_Meta->GetXaxis()->SetBinLabel(3,"BCAL-only");
  H2_Topo5_vs_Meta->GetXaxis()->SetBinLabel(4,"ECALFCAL-only");
  H2_Topo5_vs_Meta->GetXaxis()->SetBinLabel(5,"Mixed");
  H2_Topo5_vs_Mpi0->GetXaxis()->SetBinLabel(1,"ECAL-only");
  H2_Topo5_vs_Mpi0->GetXaxis()->SetBinLabel(2,"FCAL-only");
  H2_Topo5_vs_Mpi0->GetXaxis()->SetBinLabel(3,"BCAL-only");
  H2_Topo5_vs_Mpi0->GetXaxis()->SetBinLabel(4,"ECALFCAL-only");
  H2_Topo5_vs_Mpi0->GetXaxis()->SetBinLabel(5,"Mixed");
  H2_Topo5_vs_Mrest->GetXaxis()->SetBinLabel(1,"ECAL-only");
  H2_Topo5_vs_Mrest->GetXaxis()->SetBinLabel(2,"FCAL-only");
  H2_Topo5_vs_Mrest->GetXaxis()->SetBinLabel(3,"BCAL-only");
  H2_Topo5_vs_Mrest->GetXaxis()->SetBinLabel(4,"ECALFCAL-only");
  H2_Topo5_vs_Mrest->GetXaxis()->SetBinLabel(5,"Mixed");

  H2_Pattern_vs_Meta  = new TH2F("H2_Pattern_vs_Meta",  "Pattern vs M(#eta);Pattern;M_{4#gamma} [GeV]", 5, -0.5, 4.5, 400, 0.3, 1.3);
  H2_Pattern_vs_Mpi0  = new TH2F("H2_Pattern_vs_Mpi0",  "Pattern vs M(#pi^{0});Pattern;M_{#gamma#gamma} [GeV]", 5, -0.5, 4.5, 400, 0.0, 0.3);
  H2_Pattern_vs_Mrest = new TH2F("H2_Pattern_vs_Mrest", "Pattern vs M(rest #gamma#gamma);Pattern;M_{#gamma#gamma}^{rest} [GeV]", 5, -0.5, 4.5, 400, 0.0, 1.0);

  H2_Pattern_vs_Meta->GetXaxis()->SetBinLabel(1,"4-0-0-0");
  H2_Pattern_vs_Meta->GetXaxis()->SetBinLabel(2,"3-1-0-0");
  H2_Pattern_vs_Meta->GetXaxis()->SetBinLabel(3,"2-2-0-0");
  H2_Pattern_vs_Meta->GetXaxis()->SetBinLabel(4,"2-1-1-0");
  H2_Pattern_vs_Meta->GetXaxis()->SetBinLabel(5,"1-1-1-1");
  H2_Pattern_vs_Mpi0->GetXaxis()->SetBinLabel(1,"4-0-0-0");
  H2_Pattern_vs_Mpi0->GetXaxis()->SetBinLabel(2,"3-1-0-0");
  H2_Pattern_vs_Mpi0->GetXaxis()->SetBinLabel(3,"2-2-0-0");
  H2_Pattern_vs_Mpi0->GetXaxis()->SetBinLabel(4,"2-1-1-0");
  H2_Pattern_vs_Mpi0->GetXaxis()->SetBinLabel(5,"1-1-1-1");
  H2_Pattern_vs_Mrest->GetXaxis()->SetBinLabel(1,"4-0-0-0");
  H2_Pattern_vs_Mrest->GetXaxis()->SetBinLabel(2,"3-1-0-0");
  H2_Pattern_vs_Mrest->GetXaxis()->SetBinLabel(3,"2-2-0-0");
  H2_Pattern_vs_Mrest->GetXaxis()->SetBinLabel(4,"2-1-1-0");
  H2_Pattern_vs_Mrest->GetXaxis()->SetBinLabel(5,"1-1-1-1");

  H2_Detailed_vs_Meta  = new TH2F("H2_Detailed_vs_Meta",  "ECAL-detailed vs M(#eta);ECAL-detailed;M_{4#gamma} [GeV]", 6, -0.5, 5.5, 400, 0.3, 1.3);
  H2_Detailed_vs_Mpi0  = new TH2F("H2_Detailed_vs_Mpi0",  "ECAL-detailed vs M(#pi^{0});ECAL-detailed;M_{#gamma#gamma} [GeV]", 6, -0.5, 5.5, 400, 0.0, 0.3);
  H2_Detailed_vs_Mrest = new TH2F("H2_Detailed_vs_Mrest", "ECAL-detailed vs M(rest #gamma#gamma);ECAL-detailed;M_{#gamma#gamma}^{rest} [GeV]", 6, -0.5, 5.5, 400, 0.0, 1.0);

  H2_Detailed_vs_Meta ->GetXaxis()->SetBinLabel(1,"ECAL4");
  H2_Detailed_vs_Meta ->GetXaxis()->SetBinLabel(2,"ECAL3+Other1");
  H2_Detailed_vs_Meta ->GetXaxis()->SetBinLabel(3,"ECAL2+Other2");
  H2_Detailed_vs_Meta ->GetXaxis()->SetBinLabel(4,"ECAL1+Other3");
  H2_Detailed_vs_Meta ->GetXaxis()->SetBinLabel(5,"ECAL0 (No ECAL)");
  H2_Detailed_vs_Meta ->GetXaxis()->SetBinLabel(6,"Weird/Unknown");
  H2_Detailed_vs_Mpi0->GetXaxis()->SetBinLabel(1,"ECAL4");
  H2_Detailed_vs_Mpi0->GetXaxis()->SetBinLabel(2,"ECAL3+Other1");
  H2_Detailed_vs_Mpi0->GetXaxis()->SetBinLabel(3,"ECAL2+Other2");
  H2_Detailed_vs_Mpi0->GetXaxis()->SetBinLabel(4,"ECAL1+Other3");
  H2_Detailed_vs_Mpi0->GetXaxis()->SetBinLabel(5,"ECAL0 (No ECAL)");
  H2_Detailed_vs_Mpi0->GetXaxis()->SetBinLabel(6,"Weird/Unknown");
  H2_Detailed_vs_Mrest->GetXaxis()->SetBinLabel(1,"ECAL4");
  H2_Detailed_vs_Mrest->GetXaxis()->SetBinLabel(2,"ECAL3+Other1");
  H2_Detailed_vs_Mrest->GetXaxis()->SetBinLabel(3,"ECAL2+Other2");
  H2_Detailed_vs_Mrest->GetXaxis()->SetBinLabel(4,"ECAL1+Other3");
  H2_Detailed_vs_Mrest->GetXaxis()->SetBinLabel(5,"ECAL0 (No ECAL)");
  H2_Detailed_vs_Mrest->GetXaxis()->SetBinLabel(6,"Weird/Unknown");

  // restore directory
  savedir->cd();
  lockService->RootUnLock();
}


void JEventProcessor_eta_gg2_random_kinfit::BeginRun(const std::shared_ptr<const JEvent> &event){
  const DGeometry* geom = DEvent::GetDGeometry(event);
  double x0,y0,z0;
  geom->GetFCALPosition(x0,y0,z0);
  m_FCALCenter.SetXYZ(x0,y0,z0);
  lockService->RootFillLock(this);
  H_FCALCenter_X->Fill(m_FCALCenter.X());
  H_FCALCenter_Y->Fill(m_FCALCenter.Y());
  H_FCALCenter_Z->Fill(m_FCALCenter.Z());
  lockService->RootFillUnLock(this);
}
void JEventProcessor_eta_gg2_random_kinfit::EndRun(){}

// ------------------
// Process
// ------------------
void JEventProcessor_eta_gg2_random_kinfit::Process(const std::shared_ptr<const JEvent> &event)
{
  g_total_events++;

  std::vector<const DEventRFBunch*> rf_bunches;
  std::vector<const DBeamPhoton*> beamphotons;
  std::vector<const DChargedTrack*> tracks;
  std::vector<const DNeutralParticle*> neutrals;

  event->Get(beamphotons);
  event->Get(tracks);
  event->Get(neutrals);
  event->Get(rf_bunches);

  const int nTracks = (int)tracks.size();

  // Stage: All
  lockService->RootFillLock(this);
  H_NTracks->Fill(nTracks);
  H_NNeutrals_AllEvt->Fill((int)neutrals.size());
  lockService->RootFillUnLock(this);
  StagePass(kStage_All, nTracks);

  // Stage: exactly one track
  //    if (tracks.size() != 1) {
  //   StageFail(kStage_OneTrack, nTracks);
  //  return;
  //}
  // Stage: number of tracks < 10
  if (tracks.size() >= 5) {
    StageFail(kStage_OneTrack, nTracks);
    return;
  }

  StagePass(kStage_OneTrack, nTracks);

  // Stage: RF bunch
  if (rf_bunches.empty()){
    g_fail_noRF++;
    StageFail(kStage_RF, nTracks);
    return;
  }
  StagePass(kStage_RF, nTracks);
  const DEventRFBunch* rf = rf_bunches[0];
  //  const double t_rf = rf->dTime;

  // Stage: Beam exists
  if (beamphotons.empty()){
    g_fail_noBeam++;
    StageFail(kStage_Beam, nTracks);
    return;
  }
  StagePass(kStage_Beam, nTracks);

  // Stage: neutrals exist
  if (neutrals.empty()){
    g_fail_noNeutrals++;
    StageFail(kStage_Neutrals, nTracks);
    return;
  }
  StagePass(kStage_Neutrals, nTracks);

  lockService->RootFillLock(this);
  H_NNeutrals_Pre->Fill((int)neutrals.size());
  lockService->RootFillUnLock(this);

  // -----------------------------------------------------------
  // Stage: Find proton candidates + apply dE/dx cut
  // Keep exactly one GOOD proton after all proton-ID cuts
  // -----------------------------------------------------------
  const DChargedTrackHypothesis* best_p_hyp = nullptr;
  double best_p_prob = -1.0;

  int nProtonCand_pre  = 0;  // proton hypothesis + valid track fit + prob cut
  int nProtonCand_post = 0;  // surviving dE/dx cut

  auto PassProtonDedxCDC = [&](double p, double dedx_keVcm) -> bool {
    if (dedx_keVcm <= 0.0) return false;
    const double thr = std::exp(-4.0*p + 2.25) + 1.0;
    return (dedx_keVcm > thr);
  };

  for (const auto* trk : tracks) {
    const auto* hyp = trk->Get_Hypothesis(Proton);
    if (!hyp) continue;

    const auto* tb = hyp->Get_TrackTimeBased();
    if (!tb) continue;

    const double chi2 = tb->chisq;
    const double ndf  = tb->Ndof;
    if (ndf <= 0) continue;

    const double prob = TMath::Prob(chi2, ndf);

    if (prob < 1e-5) continue;

    nProtonCand_pre++;

    const TLorentzVector p4_tmp = hyp->lorentzMomentum();
    const double p_proton_tmp = p4_tmp.Vect().Mag();
    const double dEdx_CDC_keVcm_tmp = 1.0e6 * tb->ddEdx_CDC;

    const bool pass_dedx = PassProtonDedxCDC(p_proton_tmp, dEdx_CDC_keVcm_tmp);

    lockService->RootFillLock(this);
    if (dEdx_CDC_keVcm_tmp > 0.0) {
      H_Proton_dEdxCDC_vs_p->Fill(p_proton_tmp, dEdx_CDC_keVcm_tmp);
      if (pass_dedx)
	H_Proton_dEdxCDC_vs_p_Pass->Fill(p_proton_tmp, dEdx_CDC_keVcm_tmp);
      else
	H_Proton_dEdxCDC_vs_p_Fail->Fill(p_proton_tmp, dEdx_CDC_keVcm_tmp);
    }
    lockService->RootFillUnLock(this);

    if (!pass_dedx) continue;

    nProtonCand_post++;

    if (prob > best_p_prob) {
      best_p_prob = prob;
      best_p_hyp  = hyp;
    }
  }

  // multiplicity histograms
  lockService->RootFillLock(this);
  H_NProtonCand_Pre->Fill(nProtonCand_pre);    // before dE/dx
  H_NProtonCand_Pre2->Fill(nProtonCand_post);  // after dE/dx
  lockService->RootFillUnLock(this);

  // Require exactly one proton candidate AFTER dE/dx cut
  if (nProtonCand_post != 1 || best_p_hyp == nullptr) {
    g_fail_noProton++;
    StageFail(kStage_GoodProton, nTracks);
    return;
  }

  // proton stage passed
  StagePass(kStage_GoodProton, nTracks);

  // Best selected proton
  TLorentzVector p4_p = best_p_hyp->lorentzMomentum();
  const double p_proton = p4_p.Vect().Mag();

  double dEdx_CDC_keVcm = 0.0;
  if (const auto* tb = best_p_hyp->Get_TrackTimeBased())
    dEdx_CDC_keVcm = 1.0e6 * tb->ddEdx_CDC;

  lockService->RootFillLock(this);
  H_Proton_p->Fill(p_proton);
  hyproton_time->Fill(best_p_hyp->time());
  hyproton_time_t0->Fill(best_p_hyp->t0());
  lockService->RootFillUnLock(this);

  const DVector3 vtx = best_p_hyp->position();   // <-- best vertex from hypothesis
  const double vz = vtx.Z();
  lockService->RootFillLock(this);
  H_VertexZ_All->Fill(vz);
  lockService->RootFillUnLock(this);
  // Target window (pick your numbers; adjust as needed)
  const double VZ_MIN = 51;
  const double VZ_MAX = 79;
  //const double VZ_MIN = 52;
  //const double VZ_MAX = 78;
  const bool pass_vtx = (vz >= VZ_MIN && vz <= VZ_MAX);
  if (!pass_vtx) {
    StageFail(kStage_Vertex, nTracks);
    return;
  }

  // Fill pass vertex histo
  lockService->RootFillLock(this);
  H_VertexZ_Pass->Fill(vz);
  lockService->RootFillUnLock(this);

  StagePass(kStage_Vertex, nTracks);

 

  // -----------------------------------------------------------
  // Photon-quality cut definitions
  // -----------------------------------------------------------
  const double t_proton0 = best_p_hyp->t0();
  auto GetEmin = [&](DetectorSystem_t det){
    if (det == SYS_ECAL)      return 0.4;
    if (det == SYS_FCAL)      return 0.1;
    if (det == SYS_BCAL)      return 0.1;
    if (det == SYS_ECAL_FCAL) return 0.1;
    return 0.10;
  };

  auto GetDTmax = [&](DetectorSystem_t det){
    if (det == SYS_ECAL)      return 1.0;
    if (det == SYS_FCAL)      return 1.0;
    if (det == SYS_BCAL)      return 1.0;
    if (det == SYS_ECAL_FCAL) return 1.0;
    return 4.0;
  };

  // Build ALL photons list + GOOD photons list
  std::vector<TLorentzVector> photons_all;
  std::vector<int> photons_det_all;
  std::vector<GoodPhoton> photons_good;
  photons_all.reserve(neutrals.size());
  photons_det_all.reserve(neutrals.size());
  photons_good.reserve(neutrals.size()); 
  

  int nG_FCAL=0, nG_ECAL=0, nG_BCAL=0, nG_ECALFCAL=0;
  int nGammaHyps = 0;
  // Fiducial constants
  const double FCAL_POS_CUT    = 4.0;    // cm (center hole veto)
  const double FCAL_RADIAL_CUT = 104.0;  // cm
  const double BCAL_Z_CUT      = 384.0;  // cm

  for (const auto* np : neutrals) {
    const auto* hyp = np->Get_Hypothesis(Gamma);
    if (!hyp) continue;

    const DNeutralShower* shower = hyp->Get_NeutralShower();
    if (!shower) continue;

    const DBCALShower* bcalshower = nullptr;
	
    const auto det = shower->dDetectorSystem;
    const DVector3 pos = shower->dSpacetimeVertex.Vect();
    const double   E   = shower->dEnergy;
    //   const double dtRF  = hyp->time() - t_rf;
    const double dtRF = hyp->time() - t_proton0;
    double Rrel = -1.0;   // default so it exists in scope
    //	const int tof_match = shower->dTOF_FCAL_match;
    // Count per detector (pre)
    if (det == SYS_FCAL) nG_FCAL++;
    else if (det == SYS_ECAL) nG_ECAL++;
    else if (det == SYS_BCAL) nG_BCAL++;
    else if (det == SYS_ECAL_FCAL) nG_ECALFCAL++;

    g_gamma_total++;
    nGammaHyps++;
              
    lockService->RootFillLock(this);
  

    // All timing histos
    lockService->RootFillLock(this);
    if      (det == SYS_ECAL)      H_dTRF_ECAL_All->Fill(dtRF);
    else if (det == SYS_FCAL)      H_dTRF_FCAL_All->Fill(dtRF);
    else if (det == SYS_BCAL)      H_dTRF_BCAL_All->Fill(dtRF);
    else if (det == SYS_ECAL_FCAL) H_dTRF_ECALFCAL_All->Fill(dtRF);
    lockService->RootFillUnLock(this);

    const double Emin  = GetEmin(det);
    const double DTmax = GetDTmax(det);

    const bool passE  = (E >= Emin);
    bool passDT = (std::fabs(dtRF) <= DTmax);
    ////Test
    /*	if (det == SYS_ECAL) {
	const double DT_MIN = 2.02;
	const double DT_MAX = 3.02;
	passDT = (dtRF >= DT_MIN && dtRF <= DT_MAX);
	}
    */
    //	        const bool detOK  = (det == SYS_ECAL || det == SYS_FCAL || det == SYS_BCAL || det == SYS_ECAL_FCAL);
    //   const bool isGood = passE && passDT && detOK;
    bool fidOK = true;

    if (det == SYS_FCAL || det == SYS_ECAL || det == SYS_ECAL_FCAL) {
      DVector3 pos_rel = pos - m_FCALCenter;
      const double xrel = pos_rel.X();
      const double yrel = pos_rel.Y();
      //                const double Rrel = pos_rel.Perp();
      Rrel = pos_rel.Perp();

      lockService->RootFillLock(this);
      H_FCAL_posrel_XY_All->Fill(xrel, yrel);
      H_FCAL_posrel_R_All->Fill(Rrel);
      H_FCAL_posrel_absX_All->Fill(std::fabs(xrel));
      H_FCAL_posrel_absY_All->Fill(std::fabs(yrel));
      lockService->RootFillUnLock(this);
      // radial cut (reject far outside calorimeter face region)
      if (pos_rel.Perp() > FCAL_RADIAL_CUT)
	fidOK = false;

      // center-hole veto (remove showers near beam hole)
      if (std::fabs(pos_rel.X()) < FCAL_POS_CUT && std::fabs(pos_rel.Y()) < FCAL_POS_CUT)
	fidOK = false;
	
      // PASS
      if (fidOK) {
	H_FCAL_posrel_XY_Pass->Fill(xrel, yrel);
	H_FCAL_posrel_R_Pass->Fill(Rrel);
      }

    } else if (det == SYS_BCAL) {
      /*	   // const DBCALShower* bcalshower = dynamic_cast<const DBCALShower*>(shower->dBCALFCALShower);
		   bcalshower = dynamic_cast<const DBCALShower*>(shower->dBCALFCALShower);
		   if (bcalshower != nullptr) {
		   H_BCAL_z_All->Fill(bcalshower->z);
		   if (bcalshower->z <= BCAL_Z_CUT) {
          
		   }
		   else {
		   fidOK = false;  // reject BCAL z > 384
		   }
		   }      //// Previous i had bug now i fixed this code
		   }	 
      */

      // const DBCALShower* bcalshower = dynamic_cast<const DBCALShower*>(shower->dBCALFCALShower);
      bcalshower = dynamic_cast<const DBCALShower*>(shower->dBCALFCALShower);
      if (bcalshower != nullptr) {
        H_BCAL_z_All->Fill(bcalshower->z);
	H_BCAL_Ncell_All->Fill(bcalshower->N_cell);   // <-- BEFORE cut
        if (bcalshower->z > BCAL_Z_CUT) 
	  fidOK = false;  // reject BCAL z > 384

	if (bcalshower->N_cell < 2)
	  fidOK = false;
        
      }     
    }	 
 
    const bool detOK  = (det == SYS_ECAL || det == SYS_FCAL || det == SYS_BCAL || det == SYS_ECAL_FCAL);
    // const bool detOK  = (det == SYS_ECAL || det == SYS_FCAL || det == SYS_BCAL || det == SYS_ECAL_FCAL);
    bool hasTOF_inRF = false;
    double drTOF = 999.0;

    if (det == SYS_ECAL) {
      hasTOF_inRF = (shower->dTOF_ECAL_match > 0);
      drTOF = std::hypot(shower->dTOF_ECAL_x_min, shower->dTOF_ECAL_y_min);
    }
    else if (det == SYS_FCAL || det == SYS_ECAL_FCAL) { // transition uses FCAL fields
      hasTOF_inRF = (shower->dTOF_FCAL_match > 0);
      drTOF = std::hypot(shower->dTOF_FCAL_x_min, shower->dTOF_FCAL_y_min);
    }
    const double TOF_DR_CUT = 5.0; // tune later
    const bool pass_TOFveto = !(hasTOF_inRF && drTOF < TOF_DR_CUT);

 
    //const bool isGood = passE && passDT && detOK && fidOK && pass_TOFveto ;
    const bool isGood = passE && passDT && detOK && fidOK;
    // const bool isGood = (det != SYS_BCAL) && passE && passDT && detOK && fidOK;

    if (isGood && det ==SYS_BCAL && bcalshower !=nullptr)
      {  H_BCAL_z_Pass->Fill(bcalshower->z);
	H_BCAL_Ncell_Pass->Fill(bcalshower->N_cell);   // <-- AFTER cut
      }
    if (!detOK) {
      g_gamma_fail_unk++;
    } else if (!passE) {
      g_gamma_fail_E++;
      if (det == SYS_ECAL) g_failE_ECAL++;
      else if (det == SYS_FCAL) g_failE_FCAL++;
      else if (det == SYS_BCAL) g_failE_BCAL++;
      else if (det == SYS_ECAL_FCAL) g_failE_ECALFCAL++;
    } else if (!passDT) {
      g_gamma_fail_DT++;
      if (det == SYS_ECAL) g_failDT_ECAL++;
      else if (det == SYS_FCAL) g_failDT_FCAL++;
      else if (det == SYS_BCAL) g_failDT_BCAL++;
      else if (det == SYS_ECAL_FCAL) g_failDT_ECALFCAL++;
    } else if (!fidOK) {
      g_gamma_fail_Fid++;
    } else {
      g_gamma_pass++;
      if (det == SYS_ECAL) g_pass_ECAL++;
      else if (det == SYS_FCAL) g_pass_FCAL++;
      else if (det == SYS_BCAL) g_pass_BCAL++;
      else if (det == SYS_ECAL_FCAL) g_pass_ECALFCAL++;
    }

    // Fill occupancy/angle plots (kept)
    // angles relative to target center
    DVector3 targetPos(0.0, 0.0, 65.0);
    DVector3 r = pos - targetPos;
    double theta_deg = r.Theta() * TMath::RadToDeg();
    double phi_deg   = r.Phi()   * TMath::RadToDeg();
    if (phi_deg < -180.0) phi_deg += 360.0;
    if (phi_deg >  180.0) phi_deg -= 360.0;

    lockService->RootFillLock(this);

    H_Gamma_Theta->Fill(theta_deg);
    H_Gamma_Phi->Fill(phi_deg);
    H_Gamma_DeltaRF->Fill(dtRF);
    if (fidOK) {
      if (det == SYS_FCAL) {
	H_FCAL_XY->Fill(pos.X(), pos.Y());
	H_FCAL_E->Fill(E);
	H_FCAL_Theta->Fill(theta_deg);
	H_FCAL_Phi->Fill(phi_deg);
	H_FCAL_DeltaT->Fill(dtRF);
	H_FCAL_E_vs_Dt->Fill(E, dtRF);
      } else if (det == SYS_BCAL) {
	H_BCAL_XY->Fill(pos.X(), pos.Y());
	H_BCAL_E->Fill(E);
	H_BCAL_Theta->Fill(theta_deg);
	H_BCAL_Phi->Fill(phi_deg);
	H_BCAL_DeltaT->Fill(dtRF);
	H_BCAL_E_vs_Dt->Fill(E, dtRF);
      } else if (det == SYS_ECAL) {
	H_ECAL_XY->Fill(pos.X(), pos.Y());
	H_ECAL_E->Fill(E);
	H_ECAL_Theta->Fill(theta_deg);
	H_ECAL_Phi->Fill(phi_deg);
	H_ECAL_DeltaT->Fill(dtRF);
	H_ECAL_E_vs_Dt->Fill(E, dtRF);
      } else if (det == SYS_ECAL_FCAL) {
	H_ECALFCAL_XY->Fill(pos.X(), pos.Y());
	H_ECALFCAL_E->Fill(E);
	H_ECALFCAL_Theta->Fill(theta_deg);
	H_ECALFCAL_Phi->Fill(phi_deg);
	H_ECALFCAL_DeltaT->Fill(dtRF);
	H_ECALFCAL_E_vs_Dt->Fill(E, dtRF);
      }
    }
    // Good timing histos
    if (isGood && Rrel > -0.0) H_E_vs_Rrel_Good->Fill(Rrel, E);
    if (det == SYS_ECAL && isGood && Rrel > -0.0) H_ECAL_E_vs_Rrel_Good->Fill(Rrel, E);
    if (isGood) {
               
      if  (det == SYS_ECAL) {
	H_dTRF_ECAL_Good->Fill(dtRF);
	H_ECAL_XY_Good->Fill(pos.X(), pos.Y());
	H_ECAL_E_Good->Fill(E);
	H_ECAL_Theta_Good->Fill(theta_deg);
	H_ECAL_Phi_Good->Fill(phi_deg);
	H_ECAL_E_vs_Theta_Good->Fill(theta_deg, E);      // x=theta, y=E
	H_ECAL_dTRF_vs_Theta_Good->Fill(theta_deg, dtRF); // x=theta, y=dt
	H_ECAL_TOFmatch->Fill(shower->dTOF_ECAL_match);
	const double dr = std::hypot(shower->dTOF_ECAL_x_min, shower->dTOF_ECAL_y_min);
	H_ECAL_TOFdr_all->Fill(dr);
	if (shower->dTOF_ECAL_match > 0)
	  { H_ECAL_TOFdr_inRF->Fill(dr);
	  }
      } else if (det == SYS_FCAL) {
	H_dTRF_FCAL_Good->Fill(dtRF);
	H_FCAL_XY_Good->Fill(pos.X(), pos.Y());
	H_FCAL_E_Good->Fill(E);
	H_FCAL_Theta_Good->Fill(theta_deg);
	H_FCAL_Phi_Good->Fill(phi_deg);
	H_FCAL_E_vs_Theta_Good->Fill(theta_deg, E);
	H_FCAL_dTRF_vs_Theta_Good->Fill(theta_deg, dtRF);
	H_FCAL_TOFmatch->Fill(shower->dTOF_FCAL_match);
	const double dr = std::hypot(shower->dTOF_FCAL_x_min,shower->dTOF_FCAL_y_min);
	H_FCAL_TOFdr_all->Fill(dr);
	if (shower->dTOF_FCAL_match > 0)
	  { H_FCAL_TOFdr_inRF->Fill(dr);
	  }
      }  else if (det == SYS_BCAL){
	H_dTRF_BCAL_Good->Fill(dtRF);
	H_BCAL_XY_Good->Fill(pos.X(), pos.Y());
	H_BCAL_E_vs_Dt_Good->Fill(E, dtRF);
	H_BCAL_E_Good->Fill(E);
	H_BCAL_Theta_Good->Fill(theta_deg);
	H_BCAL_Phi_Good->Fill(phi_deg);
	H_BCAL_E_vs_Theta_Good->Fill(theta_deg, E);
	H_BCAL_dTRF_vs_Theta_Good->Fill(theta_deg, dtRF);
      }  else if (det == SYS_ECAL_FCAL)
	{  H_dTRF_ECALFCAL_Good->Fill(dtRF);
	  H_ECALFCAL_XY_Good->Fill(pos.X(), pos.Y());
	  H_ECALFCAL_TOFmatch->Fill(shower->dTOF_ECAL_match); 
	}
    }

    lockService->RootFillUnLock(this);

    photons_all.push_back(hyp->lorentzMomentum());
    photons_det_all.push_back((int)det);

    //   if (isGood) {
    //     photons_good.push_back(hyp->lorentzMomentum());
    //     photons_det_good.push_back((int)det);
    //	    photons_E_good.push_back(E);   // store shower energy for final weighted plots
    //    photons_theta_good.push_back(theta_deg);
    //    photons_dtRF_good.push_back(dtRF);
    //  }
    if (isGood) {
      GoodPhoton gp;
      gp.hyp       = hyp;
      gp.shower    = shower;
      gp.p4        = hyp->lorentzMomentum();
      gp.det       = (int)det;
      gp.E         = E;
      gp.theta_deg = theta_deg;
      gp.dtRF      = dtRF;
      photons_good.push_back(gp);
    }
  }

  // PRE detector breakdown histos
  lockService->RootFillLock(this);
  H_NGamma_All_Pre->Fill(nGammaHyps);
  H_NGamma_FCAL_Pre->Fill(nG_FCAL);
  H_NGamma_ECAL_Pre->Fill(nG_ECAL);
  H_NGamma_BCAL_Pre->Fill(nG_BCAL);
  H_NGamma_ECALFCAL_Pre->Fill(nG_ECALFCAL);
  lockService->RootFillUnLock(this);

  const size_t Nall  = photons_all.size();
  const size_t Ngood = photons_good.size();

  lockService->RootFillLock(this);
  H_NNeutrals_Pre2->Fill((int)neutrals.size());
  H_NPhotons_NP->Fill((int)Nall);
  H_NGamma_Good_Final->Fill((int)Ngood);
  lockService->RootFillUnLock(this);
  ////

  double Emax_all_ECAL = -1.0;
  bool hasECAL_all = false;

  double Emax_all_FCAL = -1.0;
  bool hasFCAL_all = false;

  for (size_t i = 0; i < photons_good.size(); ++i) {
    //   const int det   = photons_det_good[i];
    //  const double Eg = photons_E_good[i];
    const int det   = photons_good[i].det;
    const double Eg = photons_good[i].E;

    if (det == SYS_ECAL) {
      hasECAL_all = true;
      if (Eg > Emax_all_ECAL)
	Emax_all_ECAL = Eg;
    }

    if (det == SYS_FCAL) {
      hasFCAL_all = true;
      if (Eg > Emax_all_FCAL)
	Emax_all_FCAL = Eg;
    }
  }

  lockService->RootFillLock(this);
  if (hasECAL_all) H_Emax_AllECAL->Fill(Emax_all_ECAL);
  if (hasFCAL_all) H_Emax_AllFCAL->Fill(Emax_all_FCAL);
  lockService->RootFillUnLock(this);
  ///////
  if (Ngood >= 4) {
    lockService->RootFillLock(this);
    for (size_t i = 0; i < Ngood; ++i) {
      // const int det = photons_det_good[i];
      //  const double th = photons_theta_good[i];
      //  const double Eg = photons_E_good[i];
      //  const double dt = photons_dtRF_good[i];
      const int det = photons_good[i].det;
      const double th = photons_good[i].theta_deg;
      const double Eg = photons_good[i].E;
      const double dt = photons_good[i].dtRF;

      if (det == (int)SYS_ECAL) {
	H_ECAL_E_vs_Theta_GoodGE4->Fill(th, Eg);
	H_ECAL_dTRF_vs_Theta_GoodGE4->Fill(th, dt);
      } else if (det == (int)SYS_FCAL) {
	H_FCAL_E_vs_Theta_GoodGE4->Fill(th, Eg);
	H_FCAL_dTRF_vs_Theta_GoodGE4->Fill(th, dt);
      }
      // else if (det == (int)SYS_ECAL_FCAL) { ... }
      else if (det == (int)SYS_BCAL) {
	H_BCAL_E_vs_Theta_GoodGE4->Fill(th, Eg);
	H_BCAL_dTRF_vs_Theta_GoodGE4->Fill(th, dt);
      }
    }
    lockService->RootFillUnLock(this);
  }
  if (Nall == 4 && tracks.size() >= 1) g_events_4gNtrk++;
  else g_events_no4gNtrk++;

  // Stage: ALL gammas >= 4
  if (Nall < 1) {
    g_fail_lt4Photons_all++;
    StageFail(kStage_NGammasAllGE4, nTracks);
    return;
  }
  StagePass(kStage_NGammasAllGE4, nTracks);
  g_events_ge4Gammas_all++;

  // Stage: GOOD gammas >= 4
  //  if (Ngood < 4) {
  // if (Nall != 4){
  if (Ngood != 4){
    g_fail_lt4Photons_good++;
    StageFail(kStage_GoodPhotonQuality, nTracks);
    return;
  }
  StagePass(kStage_GoodPhotonQuality, nTracks);
  g_events_ge4Gammas_good++;

  // -----------------------------------------------------------
  // Choose best 4γ combo from GOOD photons
  // -----------------------------------------------------------
  const double mpi0_true = 0.1349766;
  const double meta_true = 0.547862;
  const double sigma_pi0 = 0.010;
  const double sigma_eta = 0.030;

  double best_chi2 = 1e12;
  Pi0EtaCombo best_combo;
  best_combo.valid = false;

  int best_i=-1, best_j=-1, best_k=-1, best_l=-1;

  long long combos_this_event = 0;
  long long best_updates_this_event = 0;

  for (size_t i = 0; i < Ngood; ++i) {
    for (size_t j = i + 1; j < Ngood; ++j) {
      for (size_t k = j + 1; k < Ngood; ++k) {
	for (size_t l = k + 1; l < Ngood; ++l) {
	  g_total_combos_all++;
	  combos_this_event++;

	  //  const auto& g1 = photons_good[i];
	  // const auto& g2 = photons_good[j];
	  // const auto& g3 = photons_good[k];
	  //const auto& g4 = photons_good[l];
	  const auto& g1 = photons_good[i].p4;
	  const auto& g2 = photons_good[j].p4;
	  const auto& g3 = photons_good[k].p4;
	  const auto& g4 = photons_good[l].p4;

	  auto combo = BuildPi0EtaFrom4Gammas(g1, g2, g3, g4);
	  if (!combo.valid) continue;

	  const double Mpi0 = combo.Mpi0;
	  const double Meta = combo.Meta;

	  const double chi2_pi0 = (Mpi0 - mpi0_true) / sigma_pi0;
	  const double chi2_eta = (Meta - meta_true) / sigma_eta;
	  const double chi2 = chi2_pi0*chi2_pi0 + chi2_eta*chi2_eta;

	  if (chi2 < best_chi2) {
	    best_chi2 = chi2;
	    best_combo = combo;
	    best_i = (int)i; best_j = (int)j; best_k = (int)k; best_l = (int)l;
	    g_total_combos_bestUpd++;
	    best_updates_this_event++;
	  }
	}
      }
    }
  }

  if (!best_combo.valid) {
    g_fail_noCombo++;
    StageFail(kStage_ValidCombo, nTracks);
    return;
  }
  StagePass(kStage_ValidCombo, nTracks);
  g_events_validCombo++;
  /*
  // ------------------------------------
  // π0 mass window cut (after best combo)
  // ------------------------------------
  const double mpi0_true2  = 0.1349766;
  const double PI0_WINDOW2 = 0.055; // 50 MeV

  if (std::fabs(best_combo.Mpi0 - mpi0_true2) > PI0_WINDOW2) {
  // optional: count failures or add a cutflow stage
  return;
  }
  */

  if (g_debug_printed_events < 50) {
    std::cout << "[DBG] Event " << g_total_events
	      << " : Nall=" << Nall
	      << " Ngood=" << Ngood
	      << " combos=" << combos_this_event
	      << " best_updates=" << best_updates_this_event
	      << std::endl;
    g_debug_printed_events++;
  }


  // -----------------------------------------------------------
  // Beam timing match with proton: build weighted beam list
  //   in-time: |dt| < 2.004  -> w=+1
  //   sideband: 6.012 < |dt| < 18.036 -> w=-1/6
  // -----------------------------------------------------------
  std::vector<std::pair<const DBeamPhoton*, double>> weightedBeams;
  weightedBeams.reserve(beamphotons.size());

  bool hasInTime  = false;
  bool hasOutTime = false;

  const double t_proton = best_p_hyp->t0();

  for (const auto* bp : beamphotons) {
    const double dt = t_proton - bp->time();
    double w = 0.0;
    bool keep = false;

    if (std::fabs(dt) < 2.004) {
      w = 1.0;
      keep = true;
      hasInTime = true;
    } else if (std::fabs(dt) > 6.012 && std::fabs(dt) < 18.036) {
      w = -1.0/6.0;
      keep = true;
      hasOutTime = true;
    }

    if (keep) {
      weightedBeams.push_back({bp, w});
      lockService->RootFillLock(this);
      H_Proton_BeamDT->Fill(dt);
      lockService->RootFillUnLock(this);
    }
  }

  if (weightedBeams.empty()) {
    g_fail_badBeamDT++;
    StageFail(kStage_BeamDT, nTracks);
    return;
  }
  StagePass(kStage_BeamDT, nTracks);
  // -----------------------------------------------------------
  // Setup kinematic fitter for this event
  // -----------------------------------------------------------
  DKinFitUtils_GlueX* dKinFitUtils = new DKinFitUtils_GlueX(event);
  DKinFitter* dKinFitter = new DKinFitter(dKinFitUtils);
  dKinFitUtils->Reset_NewEvent();
  dKinFitter->Reset_NewEvent();

  // Four selected photons for kinematic fit
  std::array<const DNeutralParticleHypothesis*, 4> gammaHypsForFit = {
    photons_good[best_i].hyp,
    photons_good[best_j].hyp,
    photons_good[best_k].hyp,
    photons_good[best_l].hyp
  };

  // Safety check
  for (int ig = 0; ig < 4; ++ig) {
    if (gammaHypsForFit[ig] == nullptr) {
      delete dKinFitter;
      delete dKinFitUtils;
      return;
    }
  }
    
  //Now keeping only the average of random peak
  // -----------------------------------------------------------
  // Accidentals-only mode: REMOVE in-time peak completely
  // Keep ONLY sidebands (6 bunches) and AVERAGE them with +1/6
  // -----------------------------------------------------------
  /*std::vector<std::pair<const DBeamPhoton*, double>> weightedBeams;
    weightedBeams.reserve(beamphotons.size());

    bool hasOutTime = false;

    const double t_proton = best_p_hyp->t0();

    for (const auto* bp : beamphotons) {
    const double dt = t_proton - bp->time();

    double w = 0.0;
    bool keep = false;

    // keep ONLY sidebands
    //  if (dt > 14.028 && dt < 16.032) {
    //     w = 1.0;     // average of 6 bunches

    if (dt > -2.004 && dt < 2.004) {
    w = 1.0;     // average of 6 bunches

    //     if (std::fabs(dt) > 6.012 && std::fabs(dt) < 18.036) {
    //      w = 1.0/6.0;     // average of 6 bunches
    keep = true;
    hasOutTime = true;
    }

    if (keep) {
    weightedBeams.push_back({bp, w});

    lockService->RootFillLock(this);
    H_Proton_BeamDT->Fill(dt);
    lockService->RootFillUnLock(this);
    }
    }

    if (weightedBeams.empty()) {
    g_fail_badBeamDT++;
    StageFail(kStage_BeamDT, nTracks);
    return;
    }
    StagePass(kStage_BeamDT, nTracks);

  */
  // Track + neutral multiplicity by timing class (event-level)
  lockService->RootFillLock(this);
  //   if (hasInTime)  H_NTracks_InTime->Fill((int)tracks.size());
  H_NTracks_InTime->Fill((int)tracks.size());
  if (hasOutTime) H_NTracks_OutTime->Fill((int)tracks.size());

  // if (hasInTime)  H_NNeutrals_InTimeEvt->Fill((int)neutrals.size());
  H_NNeutrals_InTimeEvt->Fill((int)neutrals.size());
  if (hasOutTime) H_NNeutrals_OutTimeEvt->Fill((int)neutrals.size());  //For test purpose
    
  // if (hasInTime)  H_NNeutrals_InTimeEvt->Fill((int)neutrals.size());
  //if (hasInTime) H_NNeutrals_OutTimeEvt->Fill((int)photons_good.size());  


  // Weighted multiplicity: sum weights across kept beams
  // (If multiple beams per event: Accidental sideband subtraction)
  for (const auto& bw : weightedBeams) {
    const double w = bw.second;
    H_NTracks_WeightedEvt->Fill((int)tracks.size(), w);
    H_NNeutrals_WeightedEvt->Fill((int)neutrals.size(), w);
    H_NTracks_protoncand_WeightedEvt->Fill((int)nProtonCand_pre, w);
    H_NNeutrals_photon_WeightedEvt->Fill((int)photons_good.size(), w);
  }

  lockService->RootFillUnLock(this);

  // -----------------------------------------------------------
  // FINAL EVENT-LEVEL quantities (fill ONCE per event)
  // -----------------------------------------------------------
  // g_events_final_pass++;
  //StagePass(kStage_Final, nTracks);

  const double mp = ParticleMass(Proton);
  TLorentzVector p4_tgt(0.0, 0.0, 0.0, mp);
  TLorentzVector p4_eta  = best_combo.eta;

  TLorentzVector rest_pair = best_combo.g_rest_1 + best_combo.g_rest_2;
  const double Mrest = rest_pair.M();


  double Coplaniraty = (p4_eta.Phi()*180/TMath::Pi()) - (p4_p.Phi()*180/TMath::Pi());
  if (Coplaniraty > 360.0) Coplaniraty -= 360.0;
  if (Coplaniraty < 0.0) Coplaniraty += 360.0;
	
  // Keep only back-to-back events: 170°–190°
  //if ( Coplaniraty < 170.0 || Coplaniraty > 190.0) {
  //   return;   // reject event
  //}


  // detector breakdown for chosen 4 photons
  int f_FCAL=0, f_ECAL=0, f_BCAL=0, f_ECALFCAL=0;

  auto countDet = [&](int idx){
    int det = photons_good[idx].det;
    if      (det == SYS_FCAL) f_FCAL++;
    else if (det == SYS_ECAL) f_ECAL++;
    else if (det == SYS_BCAL) f_BCAL++;
    else if (det == SYS_ECAL_FCAL) f_ECALFCAL++;
  };

  countDet(best_i); countDet(best_j); countDet(best_k); countDet(best_l);

  int topo = 4;
  if (f_ECAL == 4) topo = 0;
  else if (f_FCAL == 4) topo = 1;
  else if (f_BCAL == 4) topo = 2;
  else if (f_ECALFCAL == 4) topo = 3;

  int detailed = 5;
  int nECAL = f_ECAL;
  int nOther = f_FCAL + f_BCAL + f_ECALFCAL;

  if (nECAL + nOther == 4) {
    if      (nECAL == 4) detailed = 0;
    else if (nECAL == 3) detailed = 1;
    else if (nECAL == 2) detailed = 2;
    else if (nECAL == 1) detailed = 3;
    else if (nECAL == 0) detailed = 4;
    else detailed = 5;
  }

  std::array<int,4> c = {f_ECAL, f_FCAL, f_BCAL, f_ECALFCAL};
  std::sort(c.begin(), c.end(), std::greater<int>());

  int pattern = -1;
  if (c[0]+c[1]+c[2]+c[3] == 4) {
    if      (c[0]==4)                                   pattern = 0;
    else if (c[0]==3 && c[1]==1)                        pattern = 1;
    else if (c[0]==2 && c[1]==2)                        pattern = 2;
    else if (c[0]==2 && c[1]==1 && c[2]==1)             pattern = 3;
    else if (c[0]==1 && c[1]==1 && c[2]==1 && c[3]==1)  pattern = 4;
  }

  // Fill event-level FINAL histos ONCE
  g_events_final_pass++;
  StagePass(kStage_Final, nTracks);
  // -----------------------------------------------------------
  // Fill UNWEIGHTED event-monitor histos ONCE per event
  // (track counts, neutral counts, topology category, etc.)
  // -----------------------------------------------------------
  const double MPI0_TRUE = 0.1349766;
  const double PI0_WIN   = 0.02;      // 20 MeV (tune)
  const bool pass_pi0 = (std::fabs(best_combo.Mpi0 - MPI0_TRUE) <= PI0_WIN);
 
  const double ME_MIN  = -1.0;
  const double ME_MAX  =  1.0;
  const double MM2_MIN = -0.05;  // example: tune
  const double MM2_MAX =  0.05;
  const double COPL_MIN = 170.0;
  const double COPL_MAX = 190.0;

  // Now fill physics histos inside beam loop with w
  for (const auto& bw : weightedBeams) {
    const DBeamPhoton* bp = bw.first;
    const double w = bw.second;
    TLorentzVector p4_beam = bp->lorentzMomentum();  // IMPORTANT FIX

    TLorentzVector p4_initial = p4_beam + p4_tgt;
    const double W = p4_initial.M();

    TLorentzVector p4_missing = p4_beam + p4_tgt - p4_p - p4_eta;
    const double MM2 = p4_missing.M2();
    const double ME = p4_missing.E();
	 
    const bool pass_ME  = (ME  >= ME_MIN  && ME  <= ME_MAX);
    const bool pass_MM2 = (MM2 >= MM2_MIN && MM2 <= MM2_MAX);
    const bool pass_COP = (Coplaniraty >= COPL_MIN && Coplaniraty <= COPL_MAX);

    //	if (!(pass_ME && pass_MM2 && pass_COP))
    //	 continue;   // skip all final fills for this beam weight
 
    // -----------------------------------------------------------
    // Run 4C kinematic fit for this weighted beam photon
    // -----------------------------------------------------------
    bool fitOK = DoKinematicFit_4C(
				   t_proton0,
				   vtx,
				   bp,
				   best_p_hyp,
				   gammaHypsForFit,
				   dKinFitUtils,
				   dKinFitter
				   );

    double kinfit_chi2 = -999.0;
    double kinfit_cl   = -999.0;
    int    kinfit_ndf  = -1;

    if (fitOK) {
      kinfit_chi2 = dKinFitter->Get_ChiSq();
      kinfit_cl   = dKinFitter->Get_ConfidenceLevel();
      kinfit_ndf  = dKinFitter->Get_NDF();
    }

    lockService->RootFillLock(this);
    if (fitOK) {
      H_KinFitChi2->Fill(kinfit_chi2, w);
      H_KinFitCL->Fill(kinfit_cl, w);
      H_KinFitNDF->Fill(kinfit_ndf, w);

      if (kinfit_cl > 0.001) {
        H_Mpi0_afterKinFitCL->Fill(best_combo.Mpi0, w);
        H_Meta_afterKinFitCL->Fill(best_combo.Meta, w);
	H_MggRest_afterKinFitCL->Fill(Mrest, w);
        H_MM2_gpep_afterKinFitCL->Fill(MM2, w);
        H_ME_gpep_afterKinFitCL->Fill(ME, w);
        H_Coplanarity_afterKinFitCL->Fill(Coplaniraty, w);
	// -------------------------------------------------------
	// True fitted four-vectors from the kinematic fitter
	// -------------------------------------------------------
	DLorentzVector beam_kf;
	std::map<Particle_t, std::vector<DLorentzVector>> final_kf;
	GetKF4vectors(dKinFitter, beam_kf, final_kf);
	if (final_kf[Gamma].size() == 4 && final_kf[Proton].size() == 1) {
	  const DLorentzVector& p_kf  = final_kf[Proton][0];
	  const DLorentzVector& g1_kf = final_kf[Gamma][0];
	  const DLorentzVector& g2_kf = final_kf[Gamma][1];
	  const DLorentzVector& g3_kf = final_kf[Gamma][2];
	  const DLorentzVector& g4_kf = final_kf[Gamma][3];
	
	  const double mpi0_true = 0.1349766;

	  DLorentzVector pi0_kf;
	  DLorentzVector rest_kf;
	  DLorentzVector eta_kf;

	  double bestDiff_kf = 1.0e9;

	  auto TryPairKF = [&](const DLorentzVector& a, const DLorentzVector& b,
			       const DLorentzVector& c, const DLorentzVector& d)
	  {
	    DLorentzVector pi0_tmp = a + b;
	    DLorentzVector rest_tmp = c + d;
	    DLorentzVector eta_tmp = pi0_tmp + rest_tmp;

	    double diff = std::fabs(pi0_tmp.M() - mpi0_true);

	    if (diff < bestDiff_kf) {
	      bestDiff_kf = diff;
	      pi0_kf = pi0_tmp;
	      rest_kf = rest_tmp;
	      eta_kf = eta_tmp;
	    }
	  };

	  TryPairKF(g1_kf, g2_kf, g3_kf, g4_kf);
	  TryPairKF(g1_kf, g3_kf, g2_kf, g4_kf);
	  TryPairKF(g1_kf, g4_kf, g2_kf, g3_kf);

	
	  DLorentzVector p4_tgt_kf(0.0, 0.0, 0.0, ParticleMass(Proton));

	  DLorentzVector missing_kf = beam_kf + p4_tgt_kf - p_kf - eta_kf;
	  const double Mpi0_fit  = pi0_kf.M();
	  const double Meta_fit  = eta_kf.M();
	  const double Mrest_fit = rest_kf.M();
	  const double MM2_fit   = missing_kf.M2();
	  const double ME_fit    = missing_kf.E();
	  const double W_fit     = (beam_kf + p4_tgt_kf).M();
	  double Coplanarity_fit =
            eta_kf.Phi()*180.0/TMath::Pi() - p_kf.Phi()*180.0/TMath::Pi();

	  if (Coplanarity_fit > 360.0) Coplanarity_fit -= 360.0;
	  if (Coplanarity_fit < 0.0)   Coplanarity_fit += 360.0;

	  H_Mpi0_KinFit->Fill(Mpi0_fit, w);
	  H_Meta_KinFit->Fill(Meta_fit, w);
	  H_MggRest_KinFit->Fill(Mrest_fit, w);

	  H_MM2_gpep_KinFit->Fill(MM2_fit, w);
	  H_ME_gpep_KinFit->Fill(ME_fit, w);
	  H_Coplanarity_KinFit->Fill(Coplanarity_fit, w);
       

	}
      }
    }   //if (pass_pi0) {
    H_Mpi0_from4g_NP->Fill(best_combo.Mpi0, w);

    H_Meta_from4g_NP->Fill(best_combo.Meta, w);
    H_Chi2_etaPi0_NP->Fill(best_chi2, w);
    H_Mgg_rest_NP->Fill(Mrest, w);
    H_MpEta_NP->Fill((p4_p + p4_eta).M(), w);
    H_MM2_gpep->Fill(MM2, w);
    H_ME_gpep->Fill(ME,w);
    H_W_NP->Fill(W, w);
    H_Coplanarity_pEta->Fill(Coplaniraty, w);
    H_Proton_p->Fill(p_proton,w);
    // ---- Weighted final proton dE/dx vs p ----
    if (dEdx_CDC_keVcm > 0.0)
      H_Proton_dEdxCDC_vs_p_FinalW->Fill(p_proton, dEdx_CDC_keVcm, w);
    // ---- Weighted final proton dE/dx vs p ----
    //if (dEdx_CDC_keVcm > 0.0)
    //    H_Proton_dEdxCDC_vs_p_FinalW->Fill(p_proton, dEdx_CDC_keVcm, w);
    //}
    // ---- Weighted final photon energy spectra for the chosen 4 photons ----
    auto FillChosenPhotonE = [&](int idx){
      const int det = photons_good[idx].det;
      const double Eg = photons_good[idx].E;

      if      (det == SYS_ECAL)      H_ECAL_E_FinalW->Fill(Eg, w);
      else if (det == SYS_FCAL)      H_FCAL_E_FinalW->Fill(Eg, w);
      else if (det == SYS_BCAL)      H_BCAL_E_FinalW->Fill(Eg, w);
      // you can add ECAL_FCAL too if you want
    };

    FillChosenPhotonE(best_i);
    FillChosenPhotonE(best_j);
    FillChosenPhotonE(best_k);
    FillChosenPhotonE(best_l);
    /////////////////Diagonistic code delete later //////
    double Emin_chosen = 1e9;
    double Emax_chosen = -1.0;
    bool hasECAL = false;
    auto UpdateChosenE = [&](int idx){
      const double Eg = photons_good[idx].E;
      const int det    = photons_good[idx].det;
      if(det == SYS_ECAL){
        hasECAL = true;
	if (Eg < Emin_chosen) Emin_chosen = Eg;
	if (Eg > Emax_chosen) Emax_chosen = Eg;
      }
    };

    UpdateChosenE(best_i);
    UpdateChosenE(best_j);
    UpdateChosenE(best_k);
    UpdateChosenE(best_l);

    H_Emin_Chosen4->Fill(Emin_chosen, w);
    H_Emax_Chosen4->Fill(Emax_chosen, w);
    H2_Emin_vs_Meta->Fill(Emin_chosen, best_combo.Meta, w);
    ///////////////////////////////// end diagonistic
    hyproton_time->Fill(best_p_hyp->time(), w);
    hyproton_time_t0->Fill(best_p_hyp->t0(), w);
    if (hasECAL_all) H_Emax_AllECAL_FinalW->Fill(Emax_all_ECAL, w);
    if (hasFCAL_all) H_Emax_AllFCAL_FinalW->Fill(Emax_all_FCAL, w);
    // Final monitors (optional to weight; usually yes if you want subtracted yields)
    H_NTracks_Final->Fill((int)tracks.size(),w);
    H_NPhotons_Final->Fill((int)Nall,w);
    H_NProtonCand_Final->Fill(nProtonCand_post,w);

    H_NNeutrals_Final->Fill((int)neutrals.size(),w);
    H_NGamma_All_Final->Fill((int)Ngood,w);

    H_NGamma_FCAL_Final->Fill(f_FCAL,w);
    H_NGamma_ECAL_Final->Fill(f_ECAL,w);
    H_NGamma_BCAL_Final->Fill(f_BCAL,w);
    H_NGamma_ECALFCAL_Final->Fill(f_ECALFCAL,w);
     
    H_Topology4G_Final->Fill(topo,w);
    H_Topology4G_Detailed_Final->Fill(detailed,w);
    if (pattern >= 0) H_Topology4G_Pattern_Final->Fill(pattern,w);

    H2_Topo5_vs_Meta ->Fill(topo, best_combo.Meta,w);
    H2_Topo5_vs_Mpi0 ->Fill(topo, best_combo.Mpi0,w);
    H2_Topo5_vs_Mrest->Fill(topo, Mrest,w);

    if (pattern >= 0) {
      H2_Pattern_vs_Meta ->Fill(pattern, best_combo.Meta,w);
      H2_Pattern_vs_Mpi0 ->Fill(pattern, best_combo.Mpi0,w);
      H2_Pattern_vs_Mrest->Fill(pattern, Mrest,w);
    }

    H2_Detailed_vs_Meta ->Fill(detailed, best_combo.Meta,w);
    H2_Detailed_vs_Mpi0 ->Fill(detailed, best_combo.Mpi0,w);
    H2_Detailed_vs_Mrest->Fill(detailed, Mrest,w);

    lockService->RootFillUnLock(this);
  }// end weightbeamloop
  delete dKinFitter;
  delete dKinFitUtils;
}// end process
    
void JEventProcessor_eta_gg2_random_kinfit::GetKF4vectors(
							  DKinFitter* dKinFitter,
							  DLorentzVector& beam_kf,
							  std::map<Particle_t, std::vector<DLorentzVector>>& final_kf
							  ) const
{
  final_kf.clear();

  if (dKinFitter == nullptr)
    return;

  std::set<std::shared_ptr<DKinFitParticle>> myParticles =
    dKinFitter->Get_KinFitParticles();

  for (const auto& particle : myParticles) {
    if (particle == nullptr)
      continue;

    if (particle->Get_KinFitParticleType() == d_BeamParticle) {
      beam_kf = particle->Get_P4();
    }
    else if (particle->Get_KinFitParticleType() == d_DetectedParticle) {
      Particle_t pid = PDGtoPType(particle->Get_PID());
      final_kf[pid].push_back(particle->Get_P4());
    }
  }
}

bool JEventProcessor_eta_gg2_random_kinfit::DoKinematicFit_4C(
							      double t0_rf,
							      const DVector3& vertex,
							      const DBeamPhoton* beamphoton,
							      const DChargedTrackHypothesis* proton_hyp,
							      const std::array<const DNeutralParticleHypothesis*, 4>& gammaHyps,
							      DKinFitUtils_GlueX* dKinFitUtils,
							      DKinFitter* dKinFitter
							      ) const
{
  if (beamphoton == nullptr) return false;
  if (proton_hyp == nullptr) return false;
  if (dKinFitUtils == nullptr) return false;
  if (dKinFitter == nullptr) return false;

  std::set<std::shared_ptr<DKinFitParticle>> InitialParticles;
  std::set<std::shared_ptr<DKinFitParticle>> FinalParticles;

  dKinFitter->Reset_NewFit();

  // Initial state: beam photon + target proton
  std::shared_ptr<DKinFitParticle> myBeam = dKinFitUtils->Make_BeamParticle(beamphoton);
  std::shared_ptr<DKinFitParticle> myTarget = dKinFitUtils->Make_TargetParticle(Proton);

  InitialParticles.insert(myBeam);
  InitialParticles.insert(myTarget);

  // Final-state recoil proton
  const DTrackTimeBased* proton_tb = proton_hyp->Get_TrackTimeBased();
  if (proton_tb == nullptr) return false;

  std::shared_ptr<DKinFitParticle> myProton = dKinFitUtils->Make_DetectedParticle(proton_tb);
  FinalParticles.insert(myProton);

  // Vertex 4-vector for photons
  DLorentzVector vert4;
  vert4.SetVect(vertex);
  vert4.SetT(t0_rf);

  // Final-state 4 photons
  for (int i = 0; i < 4; ++i) {
    const DNeutralParticleHypothesis* gammaHyp = gammaHyps[i];
    if (gammaHyp == nullptr) return false;

    std::shared_ptr<DKinFitParticle> myGamma =
      dKinFitUtils->Make_DetectedParticle(
					  22,                         // PDG code for gamma
					  0,                          // charge
					  0.0,                        // photon mass
					  vert4,                      // vertex and time
					  gammaHyp->momentum(),       // measured photon momentum
					  0.0,                        // path length, 
					  gammaHyp->errorMatrix()     // photon covariance
					  );

    FinalParticles.insert(myGamma);
  }

  // 4-momentum conservation constraint
  std::shared_ptr<DKinFitConstraint_P4> p4Constraint = dKinFitUtils->Make_P4Constraint(InitialParticles, FinalParticles);
  dKinFitter->Add_Constraint(p4Constraint);
  return dKinFitter->Fit_Reaction();
}
// ------------------
// Finish
// ------------------
void JEventProcessor_eta_gg2_random_kinfit::Finish()
{
  std::cout << "================ FINAL SUMMARY ================\n";
  std::cout << " Total events processed                 : " << g_total_events      << "\n";
  std::cout << " Events with (Nall==4 && >=1 track)     : " << g_events_4gNtrk     << "\n";
  std::cout << " Events NOT (Nall==4 && >=1 track)      : " << g_events_no4gNtrk   << "\n";
  std::cout << " Events with N(all #gamma hyp) >= 4     : " << g_events_ge4Gammas_all  << "\n";
  std::cout << " Events with N(good #gamma) >= 4        : " << g_events_ge4Gammas_good << "\n";
  std::cout << " Events with valid π0/η combo           : " << g_events_validCombo << "\n";
  std::cout << " Events that passed ALL cuts            : " << g_events_final_pass << "\n";
  std::cout << "-----------------------------------------------\n";
  std::cout << " 4-γ combinations tried (sum C(Ngood,4)) : " << g_total_combos_all     << "\n";
  std::cout << " Total best combo update                 : " << g_total_combos_bestUpd << "\n";
  std::cout << "-----------------------------------------------\n";
  std::cout << " Fail at RF missing                     : " << g_fail_noRF        << "\n";
  std::cout << " Fail at no beam photon                 : " << g_fail_noBeam      << "\n";
  std::cout << " Fail at no neutrals                    : " << g_fail_noNeutrals  << "\n";
  std::cout << " Fail at N(all gamma) < 4               : " << g_fail_lt4Photons_all  << "\n";
  std::cout << " Fail at N(good gamma) < 4              : " << g_fail_lt4Photons_good << "\n";
  std::cout << " Fail at no valid π0/η combo            : " << g_fail_noCombo     << "\n";
  std::cout << " Fail at no good proton                 : " << g_fail_noProton    << "\n";
  std::cout << " Fail at bad beam–proton Δt             : " << g_fail_badBeamDT   << "\n";
  std::cout << "-----------------------------------------------\n";
  std::cout << " Photon-quality totals (photon-level)   :\n";
  std::cout << "   Total gamma hypotheses               : " << g_gamma_total << "\n";
  std::cout << "   Pass quality                         : " << g_gamma_pass  << "\n";
  std::cout << "   Fail energy                          : " << g_gamma_fail_E  << "\n";
  std::cout << "   Fail timing                          : " << g_gamma_fail_DT << "\n";
  std::cout << "   Fail unknown det                     : " << g_gamma_fail_unk << "\n";
  std::cout << "   Pass by detector: ECAL=" << g_pass_ECAL
	    << " FCAL=" << g_pass_FCAL
	    << " BCAL=" << g_pass_BCAL
	    << " ECALFCAL=" << g_pass_ECALFCAL << "\n";
  std::cout << "   Fail(E) by detector: ECAL=" << g_failE_ECAL
	    << " FCAL=" << g_failE_FCAL
	    << " BCAL=" << g_failE_BCAL
	    << " ECALFCAL=" << g_failE_ECALFCAL << "\n";
  std::cout << "   Fail(DT) by detector: ECAL=" << g_failDT_ECAL
	    << " FCAL=" << g_failDT_FCAL
	    << " BCAL=" << g_failDT_BCAL
	    << " ECALFCAL=" << g_failDT_ECALFCAL 
	    << " Hole, Veto=" << g_gamma_fail_Fid << "\n";
  std::cout << "===============================================\n";

  const char* stageName[kStage_N] = {
    "All","OneTrack","RF","Beam","Neutrals","GoodProton","Vertex","N(all)>=4","GoodPhotonQuality","ValidCombo","BeamDT","Final"
  };

  std::cout << "================ CUTFLOW (single cut at a time) ================\n";
  for(int s=0; s<kStage_N; s++){
    double avgPassTrk = (g_stage_pass[s] > 0) ? (double)g_stage_pass_tracksum[s]/(double)g_stage_pass[s] : 0.0;
    double avgFailTrk = (g_stage_fail[s] > 0) ? (double)g_stage_fail_tracksum[s]/(double)g_stage_fail[s] : 0.0;

    std::cout << " Stage " << stageName[s]
	      << " : pass=" << g_stage_pass[s]
	      << " (avg Ntrk=" << avgPassTrk << ")"
	      << " | fail=" << g_stage_fail[s]
	      << " (avg Ntrk=" << avgFailTrk << ")\n";
  }
  std::cout << "=================================================================\n";
}
