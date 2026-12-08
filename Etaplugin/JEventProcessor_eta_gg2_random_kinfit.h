// JEventProcessor_eta_gg2_random_kinfit.h
#ifndef _JEventProcessor_eta_gg2_random_kinfit_
#define _JEventProcessor_eta_gg2_random_kinfit_

// JANA2
#include <JANA/JEventProcessor.h>
#include <JANA/Services/JLockService.h>

// ROOT
#include <TH1F.h>
#include <TH2F.h>
#include <DVector3.h>

#include <array>

#include <PID/DBeamPhoton.h>
#include <PID/DChargedTrackHypothesis.h>
#include <PID/DNeutralParticle.h>

#include <KINFITTER/DKinFitter.h>
#include <ANALYSIS/DKinFitUtils_GlueX.h>
#include <map>
#include <vector>
#include <DLorentzVector.h>

class JEventProcessor_eta_gg2_random_kinfit : public JEventProcessor {

public:
    JEventProcessor_eta_gg2_random_kinfit();
    ~JEventProcessor_eta_gg2_random_kinfit();

    const char* className(void){ return "JEventProcessor_eta_gg2_random_kinfit"; }

private:
    void Init() override;
    void BeginRun(const std::shared_ptr<const JEvent>& event) override;
    void Process(const std::shared_ptr<const JEvent>& event) override;
    void EndRun() override;
    void Finish() override;
  
  bool DoKinematicFit_4C(
        double t0_rf,
        const DVector3& vertex,
        const DBeamPhoton* beamphoton,
        const DChargedTrackHypothesis* proton_hyp,
        const std::array<const DNeutralParticleHypothesis*, 4>& gammaHyps,
        DKinFitUtils_GlueX* dKinFitUtils,
        DKinFitter* dKinFitter
    ) const;

  void GetKF4vectors(
    DKinFitter* dKinFitter,
    DLorentzVector& beam_kf,
    std::map<Particle_t, std::vector<DLorentzVector>>& final_kf
) const;
  

    std::shared_ptr<JLockService> lockService;

    // ---------------- existing histos you already had ----------------
    TH1F* H_NPhotons_NP = nullptr;

    TH1F* H_Mpi0_from4g_NP = nullptr;
    TH1F* H_Meta_from4g_NP = nullptr;
    TH1F* H_Mgg_rest_NP = nullptr;
    TH1F* H_Chi2_etaPi0_NP = nullptr;
    TH1F* H_MpEta_NP = nullptr;
    TH1F* H_MM2_gpep = nullptr;
    TH1F* H_W_NP = nullptr;

    TH1F* H_Proton_p = nullptr;
    TH2F* H_Proton_dEdxCDC_vs_p = nullptr;
    TH1F* hyproton_time = nullptr;
    TH1F* hyproton_time_t0 = nullptr;

    // occupancy
    TH2F* H_FCAL_XY = nullptr;
    TH1F* H_FCAL_E = nullptr;
    TH1F* H_FCAL_DeltaT = nullptr;
    TH2F* H_FCAL_E_vs_Dt = nullptr;

    TH2F* H_BCAL_XY = nullptr;
    TH1F* H_BCAL_E = nullptr;
    TH1F* H_BCAL_DeltaT = nullptr;
    TH2F* H_BCAL_E_vs_Dt = nullptr;

    TH2F* H_ECAL_XY = nullptr;
    TH1F* H_ECAL_E = nullptr;
    TH1F* H_ECAL_DeltaT = nullptr;
    TH2F* H_ECAL_E_vs_Dt = nullptr;

    TH2F* H_ECALFCAL_XY = nullptr;
    TH1F* H_ECALFCAL_E = nullptr;
    TH1F* H_ECALFCAL_DeltaT = nullptr;
    TH2F* H_ECALFCAL_E_vs_Dt = nullptr;

    TH1F* H_Gamma_DeltaRF = nullptr;
    TH1F* H_Gamma_Theta = nullptr;
    TH1F* H_Gamma_Phi = nullptr;

    TH1F* H_FCAL_Theta = nullptr;
    TH1F* H_FCAL_Phi = nullptr;

    TH1F* H_BCAL_Theta = nullptr;
    TH1F* H_BCAL_Phi = nullptr;

    TH1F* H_ECAL_Theta = nullptr;
    TH1F* H_ECAL_Phi = nullptr;

    TH1F* H_ECALFCAL_Theta = nullptr;
    TH1F* H_ECALFCAL_Phi = nullptr;

   TH1F* H_FCAL_Theta_Good = nullptr;
    TH1F* H_FCAL_Phi_Good = nullptr;

    TH1F* H_BCAL_Theta_Good = nullptr;
    TH1F* H_BCAL_Phi_Good = nullptr;

    TH1F* H_ECAL_Theta_Good = nullptr;
    TH1F* H_ECAL_Phi_Good = nullptr;

    // monitoring
    TH1F* H_NTracks = nullptr;
    TH1F* H_NTracks_Final = nullptr;

    TH1F* H_NPhotons_Final = nullptr;

    TH1F* H_NProtonCand_Pre = nullptr;
    TH1F* H_NProtonCand_Pre2 = nullptr;
    TH1F* H_NProtonCand_Final = nullptr;

    TH1F* H_NNeutrals_Pre = nullptr;
    TH1F* H_NNeutrals_Pre2 = nullptr;
    TH1F* H_NNeutrals_Final = nullptr;

    TH1F* H_NGamma_All_Pre = nullptr;
    TH1F* H_NGamma_All_Final = nullptr;

    TH1F* H_NGamma_FCAL_Pre = nullptr;
    TH1F* H_NGamma_ECAL_Pre = nullptr;
    TH1F* H_NGamma_BCAL_Pre = nullptr;
    TH1F* H_NGamma_ECALFCAL_Pre = nullptr;

    TH1F* H_NGamma_FCAL_Final = nullptr;
    TH1F* H_NGamma_ECAL_Final = nullptr;
    TH1F* H_NGamma_BCAL_Final = nullptr;
    TH1F* H_NGamma_ECALFCAL_Final = nullptr;

    // topology
    TH1F* H_Topology4G_Final = nullptr;
    TH1F* H_Topology4G_Detailed_Final = nullptr;
    TH1F* H_Topology4G_Pattern_Final = nullptr;

    // timing ALL vs GOOD per detector
    TH1F* H_dTRF_ECAL_All = nullptr;
    TH1F* H_dTRF_FCAL_All = nullptr;
    TH1F* H_dTRF_BCAL_All = nullptr;
    TH1F* H_dTRF_ECALFCAL_All = nullptr;

    TH1F* H_dTRF_ECAL_Good = nullptr;
    TH1F* H_dTRF_FCAL_Good = nullptr;
    TH1F* H_dTRF_BCAL_Good = nullptr;
    TH1F* H_dTRF_ECALFCAL_Good = nullptr;

    // photon-quality bookkeeping
    TH1F* H_NGamma_Good_Final = nullptr;

    // 2D topology correlations
    TH2F* H2_Pattern_vs_Meta = nullptr;
    TH2F* H2_Pattern_vs_Mpi0 = nullptr;
    TH2F* H2_Pattern_vs_Mrest = nullptr;

    TH2F* H2_Topo5_vs_Meta = nullptr;
    TH2F* H2_Topo5_vs_Mpi0 = nullptr;
    TH2F* H2_Topo5_vs_Mrest = nullptr;

    TH2F* H2_Detailed_vs_Meta = nullptr;
    TH2F* H2_Detailed_vs_Mpi0 = nullptr;
    TH2F* H2_Detailed_vs_Mrest = nullptr;

    // NEW: dE/dx diagnostics
    TH2F* H_Proton_dEdxCDC_vs_p_Pass = nullptr;
    TH2F* H_Proton_dEdxCDC_vs_p_Fail = nullptr;

    // NEW: event classification by beam timing presence
    TH1F* H_NTracks_InTime = nullptr;
    TH1F* H_NTracks_OutTime = nullptr;
    TH1F* H_NTracks_WeightedEvt = nullptr;
    TH1F* H_NTracks_protoncand_WeightedEvt = nullptr;
    TH1F* H_NNeutrals_photon_WeightedEvt = nullptr;

    TH1F* H_NNeutrals_AllEvt = nullptr;
    TH1F* H_NNeutrals_InTimeEvt = nullptr;
    TH1F* H_NNeutrals_OutTimeEvt = nullptr;
    TH1F* H_NNeutrals_WeightedEvt = nullptr;

    // Beam Δt monitor
    TH1F* H_Proton_BeamDT = nullptr;
    TH2F*  H_FCAL_posrel_XY_All  = nullptr;
    TH2F*   H_FCAL_posrel_XY_Pass = nullptr;
    TH1F*  H_FCAL_posrel_R_All   = nullptr;
    TH1F*  H_FCAL_posrel_R_Pass  = nullptr;

// Check FCAL center stability across run (should be a delta-like peak)
TH1F*  H_FCALCenter_X = nullptr;
TH1F*  H_FCALCenter_Y = nullptr;
TH1F*  H_FCALCenter_Z = nullptr;

// Optional hole-veto visual
TH1F* H_FCAL_posrel_absX_All = nullptr;
TH1F* H_FCAL_posrel_absY_All = nullptr;

// BCAL z fid check (optional)
TH1F*  H_BCAL_z_All  = nullptr;
TH1F*  H_BCAL_z_Pass = nullptr;

  
  TH2F*  H_ECAL_XY_Good =  nullptr;     
  TH1F*  H_ECAL_E_Good = nullptr;
  TH1F*  H_BCAL_E_Good = nullptr;
  TH1F*  H_FCAL_E_Good = nullptr;    
  TH2F*  H_BCAL_XY_Good  =  nullptr;    
  TH2F*  H_FCAL_XY_Good  = nullptr;     
  TH2F*  H_BCAL_E_vs_Dt_Good =  nullptr;    
  TH2F* H_ECALFCAL_XY_Good      = nullptr;      
  TH1F* H_VertexZ_All = nullptr;
TH1F* H_VertexZ_Pass =nullptr;
  TH1F* H_Coplanarity_pEta =nullptr;
   TH1F* H_ME_gpep =nullptr;

  TH1F* H_ECAL_E_FinalW = nullptr;
TH1F* H_FCAL_E_FinalW = nullptr;
TH1F* H_BCAL_E_FinalW = nullptr;

TH2F* H_Proton_dEdxCDC_vs_p_FinalW = nullptr;
  TH1F* H_FCAL_TOFmatch = nullptr;
    TH1F* H_ECAL_TOFmatch = nullptr;
    TH1F* H_ECALFCAL_TOFmatch = nullptr;
 TH1F* H_FCAL_TOFdr_all   = nullptr;
TH1F* H_FCAL_TOFdr_inRF  = nullptr;

TH1F* H_ECAL_TOFdr_all   = nullptr;
TH1F* H_ECAL_TOFdr_inRF  = nullptr;

    ///////////////////////////////////
  TH2F*  H_ECAL_E_vs_Theta_Good =  nullptr;
  TH2F*  H_ECAL_dTRF_vs_Theta_Good = nullptr;
  TH2F*  H_ECAL_E_vs_Theta_GoodGE4 = nullptr;
  TH2F* H_ECAL_dTRF_vs_Theta_GoodGE4 = nullptr;

 TH2F*  H_FCAL_E_vs_Theta_Good =  nullptr;
  TH2F*  H_FCAL_dTRF_vs_Theta_Good = nullptr;
  TH2F*  H_FCAL_E_vs_Theta_GoodGE4 = nullptr;
  TH2F* H_FCAL_dTRF_vs_Theta_GoodGE4 = nullptr;

   TH2F*  H_BCAL_E_vs_Theta_Good =  nullptr;
  TH2F*  H_BCAL_dTRF_vs_Theta_Good = nullptr;
  TH2F*  H_BCAL_E_vs_Theta_GoodGE4 = nullptr;
  TH2F* H_BCAL_dTRF_vs_Theta_GoodGE4 = nullptr;

  TH2F* H_E_vs_Rrel_Good = nullptr;
  TH2F* H_ECAL_E_vs_Rrel_Good =nullptr; 
 
  TH1F* H_Emin_Chosen4 = nullptr;
  TH1F* H_Emax_Chosen4 = nullptr;
  TH2F* H2_Emin_vs_Meta;
  TH1F *H_BCAL_Ncell_All;
TH1F *H_BCAL_Ncell_Pass;
  TH1F *   H_Emax_AllECAL; 
  TH1F *  H_Emax_AllECAL_FinalW; 
  TH1F *  H_Emax_AllFCAL; 
  TH1F *  H_Emax_AllFCAL_FinalW;

   DVector3 m_FCALCenter;

  TH1F* H_KinFitChi2 = nullptr;
TH1F* H_KinFitCL   = nullptr;
TH1F* H_KinFitNDF  = nullptr;

TH1F* H_Mpi0_afterKinFitCL = nullptr;
TH1F* H_Meta_afterKinFitCL = nullptr;
  TH1F* H_MM2_gpep_afterKinFitCL = nullptr;
TH1F* H_ME_gpep_afterKinFitCL = nullptr;
  //TH1F* H_W_afterKinFitCL = nullptr;
TH1F* H_Coplanarity_afterKinFitCL = nullptr;
  //TH1F* H_MpEta_afterKinFitCL = nullptr;

TH1F* H_Meta_KinFit = nullptr;
TH1F* H_Mpi0_KinFit = nullptr;
TH1F* H_MggRest_KinFit = nullptr;

TH1F* H_MM2_gpep_KinFit = nullptr;
TH1F* H_ME_gpep_KinFit = nullptr;
TH1F* H_Coplanarity_KinFit = nullptr;
TH1F*  H_MggRest_afterKinFitCL = nullptr;
};

#endif
