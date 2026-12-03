"""Custom NanoAOD: H -> Ds(*) W, Ds -> phi pi -> KK pi candidate table.

phipimuCand (HDsPhiPiMuProducer) rebuilds the Ds(*) candidate with the kinematic vertex fit
and emits every passing (Ds, gamma) combination as a pat::CompositeCandidate. bestPhiPiMuCand
keeps the highest-Ds_pt one (one row per event) and drops candidate-less events.
phipimuCandTable flattens that single candidate into bare NanoAOD branches (name="",
singleton=True -> no nX counter, leaf names verbatim).

All 298 branches of the old H_phipimu_Tree map 1:1 to a same-named userFloat/userInt. The
_phipimu_vars block is generated from src/H_phipimu_Tree.cc::CreateBranches() (Float_t/Double_t
-> userFloat, Int_t/Bool_t -> userInt). Dropped vs the old tree: event_id/run_id/lumi_id/
gen_weight (NanoAOD-native run/luminosityBlock/event/genWeight) and jet_vetomap_pass (jet veto
map is a post-NanoAOD correction). NO precision= on any Var -- the default precision=10 would
truncate mantissas and break the S5 bit-for-bit validation against the old tuplizer.
"""
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var
from PhysicsTools.NanoAOD.simpleSingletonCandidateFlatTableProducer_cfi import simpleSingletonCandidateFlatTableProducer

phipimuCand = cms.EDProducer(
    "HDsPhiPiMuProducer",
    doTruth    = cms.bool(True),
    channel    = cms.string("DsW"),
    sameSignPi = cms.bool(False),
    # 2024 (NanoAODv15) tight jet ID: JME jetid.json, md5-identical to jsonpog JME/2024_Summer24
    # (unchanged 2025-05-08 .. 2026-07-16). This release only processes 2024.
    jetIdFile  = cms.FileInPath("EDAnalyzers/Reconstruction/data/jetid_2024_Summer24.json"),
    jetIdName  = cms.string("AK4PUPPI_Tight"),
)

bestPhiPiMuCand = cms.EDFilter(
    "BestPhiPiMuCandFilter",
    src = cms.InputTag("phipimuCand"),
)

# --- full candidate variable map (generated, see module docstring) ---
_phipimu_vars = {}
_phipimu_vars['cand_id'] = Var("userInt('cand_id')", int)
_phipimu_vars['Gen_W_lep_pdgId'] = Var("userInt('Gen_W_lep_pdgId')", int)
_phipimu_vars['Gen_tau_decay_mode'] = Var("userInt('Gen_tau_decay_mode')", int)
_phipimu_vars['Gen_Dsst_mode'] = Var("userInt('Gen_Dsst_mode')", int)
_phipimu_vars['Gen_pi0gamma1_match'] = Var("userInt('Gen_pi0gamma1_match')", int)
_phipimu_vars['Gen_pi0gamma2_match'] = Var("userInt('Gen_pi0gamma2_match')", int)
_phipimu_vars['trig_HLT_IsoMu24'] = Var("userInt('trig_HLT_IsoMu24')", int)
_phipimu_vars['trig_HLT_Mu50'] = Var("userInt('trig_HLT_Mu50')", int)
_phipimu_vars['primvtx_isValid'] = Var("userInt('primvtx_isValid')", int)
_phipimu_vars['primvtx_isFake'] = Var("userInt('primvtx_isFake')", int)
_phipimu_vars['primvtx_chi2'] = Var("userFloat('primvtx_chi2')", float)
_phipimu_vars['primvtx_ndof'] = Var("userInt('primvtx_ndof')", int)
_phipimu_vars['primvtx_chi2ndof'] = Var("userFloat('primvtx_chi2ndof')", float)
_phipimu_vars['primvtx_vx'] = Var("userFloat('primvtx_vx')", float)
_phipimu_vars['primvtx_vy'] = Var("userFloat('primvtx_vy')", float)
_phipimu_vars['primvtx_vz'] = Var("userFloat('primvtx_vz')", float)
_phipimu_vars['primvtx_vxerr'] = Var("userFloat('primvtx_vxerr')", float)
_phipimu_vars['primvtx_vyerr'] = Var("userFloat('primvtx_vyerr')", float)
_phipimu_vars['primvtx_vzerr'] = Var("userFloat('primvtx_vzerr')", float)
_phipimu_vars['met_sig'] = Var("userFloat('met_sig')", float)
_phipimu_vars['met_phi'] = Var("userFloat('met_phi')", float)
_phipimu_vars['met_px'] = Var("userFloat('met_px')", float)
_phipimu_vars['met_py'] = Var("userFloat('met_py')", float)
_phipimu_vars['met_pt'] = Var("userFloat('met_pt')", float)
_phipimu_vars['met_sumEt'] = Var("userFloat('met_sumEt')", float)
_phipimu_vars['W_tmass'] = Var("userFloat('W_tmass')", float)
_phipimu_vars['num_jets'] = Var("userInt('num_jets')", int)
_phipimu_vars['num_jets_pt20'] = Var("userInt('num_jets_pt20')", int)
_phipimu_vars['num_jets_pt30'] = Var("userInt('num_jets_pt30')", int)
_phipimu_vars['num_jets_pt40'] = Var("userInt('num_jets_pt40')", int)
_phipimu_vars['num_jets_pt50'] = Var("userInt('num_jets_pt50')", int)
_phipimu_vars['num_jets_pt60'] = Var("userInt('num_jets_pt60')", int)
_phipimu_vars['num_jets_pt70'] = Var("userInt('num_jets_pt70')", int)
_phipimu_vars['num_jets_pt80'] = Var("userInt('num_jets_pt80')", int)
_phipimu_vars['num_jets_pt90'] = Var("userInt('num_jets_pt90')", int)
_phipimu_vars['num_jets_pt100'] = Var("userInt('num_jets_pt100')", int)
_phipimu_vars['jet_ht'] = Var("userFloat('jet_ht')", float)
_phipimu_vars['jet_ht_pt20'] = Var("userFloat('jet_ht_pt20')", float)
_phipimu_vars['jet_leadpt'] = Var("userFloat('jet_leadpt')", float)
_phipimu_vars['jet_maxbscore'] = Var("userFloat('jet_maxbscore')", float)
_phipimu_vars['nTrueInt'] = Var("userFloat('nTrueInt')", float)
_phipimu_vars['nPUInt'] = Var("userInt('nPUInt')", int)
_phipimu_vars['num_os_mu_loose'] = Var("userInt('num_os_mu_loose')", int)
_phipimu_vars['num_ss_mu_loose'] = Var("userInt('num_ss_mu_loose')", int)
_phipimu_vars['num_os_mu_medium'] = Var("userInt('num_os_mu_medium')", int)
_phipimu_vars['num_ss_mu_medium'] = Var("userInt('num_ss_mu_medium')", int)
_phipimu_vars['num_os_mu_tight'] = Var("userInt('num_os_mu_tight')", int)
_phipimu_vars['num_ss_mu_tight'] = Var("userInt('num_ss_mu_tight')", int)
_phipimu_vars['num_os_e_cutloose'] = Var("userInt('num_os_e_cutloose')", int)
_phipimu_vars['num_ss_e_cutloose'] = Var("userInt('num_ss_e_cutloose')", int)
_phipimu_vars['num_os_e_cutmedium'] = Var("userInt('num_os_e_cutmedium')", int)
_phipimu_vars['num_ss_e_cutmedium'] = Var("userInt('num_ss_e_cutmedium')", int)
_phipimu_vars['num_os_e_cuttight'] = Var("userInt('num_os_e_cuttight')", int)
_phipimu_vars['num_ss_e_cuttight'] = Var("userInt('num_ss_e_cuttight')", int)
_phipimu_vars['num_os_e_mvawp80'] = Var("userInt('num_os_e_mvawp80')", int)
_phipimu_vars['num_ss_e_mvawp80'] = Var("userInt('num_ss_e_mvawp80')", int)
_phipimu_vars['num_os_e_mvawp90'] = Var("userInt('num_os_e_mvawp90')", int)
_phipimu_vars['num_ss_e_mvawp90'] = Var("userInt('num_ss_e_mvawp90')", int)
_phipimu_vars['mu_charge'] = Var("userInt('mu_charge')", int)
_phipimu_vars['mu_eta'] = Var("userFloat('mu_eta')", float)
_phipimu_vars['mu_phi'] = Var("userFloat('mu_phi')", float)
_phipimu_vars['mu_px'] = Var("userFloat('mu_px')", float)
_phipimu_vars['mu_py'] = Var("userFloat('mu_py')", float)
_phipimu_vars['mu_pz'] = Var("userFloat('mu_pz')", float)
_phipimu_vars['mu_pt'] = Var("userFloat('mu_pt')", float)
_phipimu_vars['mu_p'] = Var("userFloat('mu_p')", float)
_phipimu_vars['mu_isHighPt'] = Var("userInt('mu_isHighPt')", int)
_phipimu_vars['mu_isLoose'] = Var("userInt('mu_isLoose')", int)
_phipimu_vars['mu_isMedium'] = Var("userInt('mu_isMedium')", int)
_phipimu_vars['mu_isSoft'] = Var("userInt('mu_isSoft')", int)
_phipimu_vars['mu_isTight'] = Var("userInt('mu_isTight')", int)
_phipimu_vars['mu_isPF'] = Var("userInt('mu_isPF')", int)
_phipimu_vars['mu_isTracker'] = Var("userInt('mu_isTracker')", int)
_phipimu_vars['mu_isGlobal'] = Var("userInt('mu_isGlobal')", int)
_phipimu_vars['mu_ip'] = Var("userFloat('mu_ip')", float)
_phipimu_vars['mu_iperr'] = Var("userFloat('mu_iperr')", float)
_phipimu_vars['mu_ipsig'] = Var("userFloat('mu_ipsig')", float)
_phipimu_vars['mu_ipxy'] = Var("userFloat('mu_ipxy')", float)
_phipimu_vars['mu_ipxyerr'] = Var("userFloat('mu_ipxyerr')", float)
_phipimu_vars['mu_ipxysig'] = Var("userFloat('mu_ipxysig')", float)
_phipimu_vars['mu_IsoR03_sumChargedHadronPt'] = Var("userFloat('mu_IsoR03_sumChargedHadronPt')", float)
_phipimu_vars['mu_IsoR03_sumNeutralHadronEt'] = Var("userFloat('mu_IsoR03_sumNeutralHadronEt')", float)
_phipimu_vars['mu_IsoR03_sumPhotonEt'] = Var("userFloat('mu_IsoR03_sumPhotonEt')", float)
_phipimu_vars['mu_IsoR03_sumPUPt'] = Var("userFloat('mu_IsoR03_sumPUPt')", float)
_phipimu_vars['mu_IsoR03_PFIso'] = Var("userFloat('mu_IsoR03_PFIso')", float)
_phipimu_vars['mu_IsoR03_RelIso'] = Var("userFloat('mu_IsoR03_RelIso')", float)
_phipimu_vars['mu_IsoR04_sumChargedHadronPt'] = Var("userFloat('mu_IsoR04_sumChargedHadronPt')", float)
_phipimu_vars['mu_IsoR04_sumNeutralHadronEt'] = Var("userFloat('mu_IsoR04_sumNeutralHadronEt')", float)
_phipimu_vars['mu_IsoR04_sumPhotonEt'] = Var("userFloat('mu_IsoR04_sumPhotonEt')", float)
_phipimu_vars['mu_IsoR04_sumPUPt'] = Var("userFloat('mu_IsoR04_sumPUPt')", float)
_phipimu_vars['mu_IsoR04_PFIso'] = Var("userFloat('mu_IsoR04_PFIso')", float)
_phipimu_vars['mu_IsoR04_RelIso'] = Var("userFloat('mu_IsoR04_RelIso')", float)
_phipimu_vars['mu_match'] = Var("userInt('mu_match')", int)
_phipimu_vars['Kp_charge'] = Var("userInt('Kp_charge')", int)
_phipimu_vars['Kp_eta'] = Var("userFloat('Kp_eta')", float)
_phipimu_vars['Kp_phi'] = Var("userFloat('Kp_phi')", float)
_phipimu_vars['Kp_px'] = Var("userFloat('Kp_px')", float)
_phipimu_vars['Kp_py'] = Var("userFloat('Kp_py')", float)
_phipimu_vars['Kp_pz'] = Var("userFloat('Kp_pz')", float)
_phipimu_vars['Kp_pt'] = Var("userFloat('Kp_pt')", float)
_phipimu_vars['Kp_p'] = Var("userFloat('Kp_p')", float)
_phipimu_vars['Kp_mass'] = Var("userFloat('Kp_mass')", float)
_phipimu_vars['Kp_PVassoc'] = Var("userInt('Kp_PVassoc')", int)
_phipimu_vars['Km_charge'] = Var("userInt('Km_charge')", int)
_phipimu_vars['Km_eta'] = Var("userFloat('Km_eta')", float)
_phipimu_vars['Km_phi'] = Var("userFloat('Km_phi')", float)
_phipimu_vars['Km_px'] = Var("userFloat('Km_px')", float)
_phipimu_vars['Km_py'] = Var("userFloat('Km_py')", float)
_phipimu_vars['Km_pz'] = Var("userFloat('Km_pz')", float)
_phipimu_vars['Km_pt'] = Var("userFloat('Km_pt')", float)
_phipimu_vars['Km_p'] = Var("userFloat('Km_p')", float)
_phipimu_vars['Km_mass'] = Var("userFloat('Km_mass')", float)
_phipimu_vars['Km_PVassoc'] = Var("userInt('Km_PVassoc')", int)
_phipimu_vars['pi_charge'] = Var("userInt('pi_charge')", int)
_phipimu_vars['pi_eta'] = Var("userFloat('pi_eta')", float)
_phipimu_vars['pi_phi'] = Var("userFloat('pi_phi')", float)
_phipimu_vars['pi_px'] = Var("userFloat('pi_px')", float)
_phipimu_vars['pi_py'] = Var("userFloat('pi_py')", float)
_phipimu_vars['pi_pz'] = Var("userFloat('pi_pz')", float)
_phipimu_vars['pi_pt'] = Var("userFloat('pi_pt')", float)
_phipimu_vars['pi_p'] = Var("userFloat('pi_p')", float)
_phipimu_vars['pi_mass'] = Var("userFloat('pi_mass')", float)
_phipimu_vars['pi_PVassoc'] = Var("userInt('pi_PVassoc')", int)
_phipimu_vars['phi_charge'] = Var("userInt('phi_charge')", int)
_phipimu_vars['phi_eta'] = Var("userFloat('phi_eta')", float)
_phipimu_vars['phi_phi'] = Var("userFloat('phi_phi')", float)
_phipimu_vars['phi_px'] = Var("userFloat('phi_px')", float)
_phipimu_vars['phi_py'] = Var("userFloat('phi_py')", float)
_phipimu_vars['phi_pz'] = Var("userFloat('phi_pz')", float)
_phipimu_vars['phi_pt'] = Var("userFloat('phi_pt')", float)
_phipimu_vars['phi_p'] = Var("userFloat('phi_p')", float)
_phipimu_vars['phi_mass'] = Var("userFloat('phi_mass')", float)
_phipimu_vars['Ds_charge'] = Var("userInt('Ds_charge')", int)
_phipimu_vars['Ds_eta'] = Var("userFloat('Ds_eta')", float)
_phipimu_vars['Ds_phi'] = Var("userFloat('Ds_phi')", float)
_phipimu_vars['Ds_px'] = Var("userFloat('Ds_px')", float)
_phipimu_vars['Ds_py'] = Var("userFloat('Ds_py')", float)
_phipimu_vars['Ds_pz'] = Var("userFloat('Ds_pz')", float)
_phipimu_vars['Ds_pt'] = Var("userFloat('Ds_pt')", float)
_phipimu_vars['Ds_p'] = Var("userFloat('Ds_p')", float)
_phipimu_vars['Ds_mass'] = Var("userFloat('Ds_mass')", float)
_phipimu_vars['Dsmu_charge'] = Var("userInt('Dsmu_charge')", int)
_phipimu_vars['Dsmu_eta'] = Var("userFloat('Dsmu_eta')", float)
_phipimu_vars['Dsmu_phi'] = Var("userFloat('Dsmu_phi')", float)
_phipimu_vars['Dsmu_px'] = Var("userFloat('Dsmu_px')", float)
_phipimu_vars['Dsmu_py'] = Var("userFloat('Dsmu_py')", float)
_phipimu_vars['Dsmu_pz'] = Var("userFloat('Dsmu_pz')", float)
_phipimu_vars['Dsmu_pt'] = Var("userFloat('Dsmu_pt')", float)
_phipimu_vars['Dsmu_p'] = Var("userFloat('Dsmu_p')", float)
_phipimu_vars['Dsmu_mass'] = Var("userFloat('Dsmu_mass')", float)
_phipimu_vars['Dsmu_Ht'] = Var("userFloat('Dsmu_Ht')", float)
_phipimu_vars['n_gamma_window'] = Var("userInt('n_gamma_window')", int)
_phipimu_vars['gamma_uc_dM'] = Var("userFloat('gamma_uc_dM')", float)
_phipimu_vars['gamma_uc_pt'] = Var("userFloat('gamma_uc_pt')", float)
_phipimu_vars['gamma_uc_dR_Ds'] = Var("userFloat('gamma_uc_dR_Ds')", float)
_phipimu_vars['has_gamma'] = Var("userInt('has_gamma')", int)
_phipimu_vars['gamma_charge'] = Var("userInt('gamma_charge')", int)
_phipimu_vars['gamma_eta'] = Var("userFloat('gamma_eta')", float)
_phipimu_vars['gamma_phi'] = Var("userFloat('gamma_phi')", float)
_phipimu_vars['gamma_px'] = Var("userFloat('gamma_px')", float)
_phipimu_vars['gamma_py'] = Var("userFloat('gamma_py')", float)
_phipimu_vars['gamma_pz'] = Var("userFloat('gamma_pz')", float)
_phipimu_vars['gamma_pt'] = Var("userFloat('gamma_pt')", float)
_phipimu_vars['gamma_p'] = Var("userFloat('gamma_p')", float)
_phipimu_vars['gamma_mass'] = Var("userFloat('gamma_mass')", float)
_phipimu_vars['gamma_PVassoc'] = Var("userInt('gamma_PVassoc')", int)
_phipimu_vars['Dsst_charge'] = Var("userInt('Dsst_charge')", int)
_phipimu_vars['Dsst_eta'] = Var("userFloat('Dsst_eta')", float)
_phipimu_vars['Dsst_phi'] = Var("userFloat('Dsst_phi')", float)
_phipimu_vars['Dsst_px'] = Var("userFloat('Dsst_px')", float)
_phipimu_vars['Dsst_py'] = Var("userFloat('Dsst_py')", float)
_phipimu_vars['Dsst_pz'] = Var("userFloat('Dsst_pz')", float)
_phipimu_vars['Dsst_pt'] = Var("userFloat('Dsst_pt')", float)
_phipimu_vars['Dsst_p'] = Var("userFloat('Dsst_p')", float)
_phipimu_vars['Dsst_mass'] = Var("userFloat('Dsst_mass')", float)
_phipimu_vars['Dsstmu_charge'] = Var("userInt('Dsstmu_charge')", int)
_phipimu_vars['Dsstmu_eta'] = Var("userFloat('Dsstmu_eta')", float)
_phipimu_vars['Dsstmu_phi'] = Var("userFloat('Dsstmu_phi')", float)
_phipimu_vars['Dsstmu_px'] = Var("userFloat('Dsstmu_px')", float)
_phipimu_vars['Dsstmu_py'] = Var("userFloat('Dsstmu_py')", float)
_phipimu_vars['Dsstmu_pz'] = Var("userFloat('Dsstmu_pz')", float)
_phipimu_vars['Dsstmu_pt'] = Var("userFloat('Dsstmu_pt')", float)
_phipimu_vars['Dsstmu_p'] = Var("userFloat('Dsstmu_p')", float)
_phipimu_vars['Dsstmu_mass'] = Var("userFloat('Dsstmu_mass')", float)
_phipimu_vars['Dsstmu_Ht'] = Var("userFloat('Dsstmu_Ht')", float)
_phipimu_vars['Ds_vx'] = Var("userFloat('Ds_vx')", float)
_phipimu_vars['Ds_vy'] = Var("userFloat('Ds_vy')", float)
_phipimu_vars['Ds_vz'] = Var("userFloat('Ds_vz')", float)
_phipimu_vars['Ds_vxerr'] = Var("userFloat('Ds_vxerr')", float)
_phipimu_vars['Ds_vyerr'] = Var("userFloat('Ds_vyerr')", float)
_phipimu_vars['Ds_vzerr'] = Var("userFloat('Ds_vzerr')", float)
_phipimu_vars['Ds_chi2'] = Var("userFloat('Ds_chi2')", float)
_phipimu_vars['Ds_ndf'] = Var("userInt('Ds_ndf')", int)
_phipimu_vars['Ds_chi2ndf'] = Var("userFloat('Ds_chi2ndf')", float)
_phipimu_vars['Ds_prob'] = Var("userFloat('Ds_prob')", float)
_phipimu_vars['dR_Kp_Km'] = Var("userFloat('dR_Kp_Km')", float)
_phipimu_vars['dR_Kp_pi'] = Var("userFloat('dR_Kp_pi')", float)
_phipimu_vars['dR_Kp_Ds'] = Var("userFloat('dR_Kp_Ds')", float)
_phipimu_vars['dR_Km_pi'] = Var("userFloat('dR_Km_pi')", float)
_phipimu_vars['dR_Km_Ds'] = Var("userFloat('dR_Km_Ds')", float)
_phipimu_vars['dR_pi_Ds'] = Var("userFloat('dR_pi_Ds')", float)
_phipimu_vars['dR_phi_pi'] = Var("userFloat('dR_phi_pi')", float)
_phipimu_vars['dR_phi_Ds'] = Var("userFloat('dR_phi_Ds')", float)
_phipimu_vars['dR_Kp_mu'] = Var("userFloat('dR_Kp_mu')", float)
_phipimu_vars['dR_Km_mu'] = Var("userFloat('dR_Km_mu')", float)
_phipimu_vars['dR_pi_mu'] = Var("userFloat('dR_pi_mu')", float)
_phipimu_vars['dR_phi_mu'] = Var("userFloat('dR_phi_mu')", float)
_phipimu_vars['dR_Ds_mu'] = Var("userFloat('dR_Ds_mu')", float)
_phipimu_vars['dR_Kp_gamma'] = Var("userFloat('dR_Kp_gamma')", float)
_phipimu_vars['dR_Kp_Dsst'] = Var("userFloat('dR_Kp_Dsst')", float)
_phipimu_vars['dR_Km_gamma'] = Var("userFloat('dR_Km_gamma')", float)
_phipimu_vars['dR_Km_Dsst'] = Var("userFloat('dR_Km_Dsst')", float)
_phipimu_vars['dR_pi_gamma'] = Var("userFloat('dR_pi_gamma')", float)
_phipimu_vars['dR_pi_Dsst'] = Var("userFloat('dR_pi_Dsst')", float)
_phipimu_vars['dR_phi_gamma'] = Var("userFloat('dR_phi_gamma')", float)
_phipimu_vars['dR_phi_Dsst'] = Var("userFloat('dR_phi_Dsst')", float)
_phipimu_vars['dR_Ds_gamma'] = Var("userFloat('dR_Ds_gamma')", float)
_phipimu_vars['dR_Ds_Dsst'] = Var("userFloat('dR_Ds_Dsst')", float)
_phipimu_vars['dR_gamma_Dsst'] = Var("userFloat('dR_gamma_Dsst')", float)
_phipimu_vars['dR_gamma_mu'] = Var("userFloat('dR_gamma_mu')", float)
_phipimu_vars['dR_Dsst_mu'] = Var("userFloat('dR_Dsst_mu')", float)
_phipimu_vars['Kp_ip'] = Var("userFloat('Kp_ip')", float)
_phipimu_vars['Kp_iperr'] = Var("userFloat('Kp_iperr')", float)
_phipimu_vars['Kp_ipsig'] = Var("userFloat('Kp_ipsig')", float)
_phipimu_vars['Kp_ipxy'] = Var("userFloat('Kp_ipxy')", float)
_phipimu_vars['Kp_ipxyerr'] = Var("userFloat('Kp_ipxyerr')", float)
_phipimu_vars['Kp_ipxysig'] = Var("userFloat('Kp_ipxysig')", float)
_phipimu_vars['Km_ip'] = Var("userFloat('Km_ip')", float)
_phipimu_vars['Km_iperr'] = Var("userFloat('Km_iperr')", float)
_phipimu_vars['Km_ipsig'] = Var("userFloat('Km_ipsig')", float)
_phipimu_vars['Km_ipxy'] = Var("userFloat('Km_ipxy')", float)
_phipimu_vars['Km_ipxyerr'] = Var("userFloat('Km_ipxyerr')", float)
_phipimu_vars['Km_ipxysig'] = Var("userFloat('Km_ipxysig')", float)
_phipimu_vars['pi_ip'] = Var("userFloat('pi_ip')", float)
_phipimu_vars['pi_iperr'] = Var("userFloat('pi_iperr')", float)
_phipimu_vars['pi_ipsig'] = Var("userFloat('pi_ipsig')", float)
_phipimu_vars['pi_ipxy'] = Var("userFloat('pi_ipxy')", float)
_phipimu_vars['pi_ipxyerr'] = Var("userFloat('pi_ipxyerr')", float)
_phipimu_vars['pi_ipxysig'] = Var("userFloat('pi_ipxysig')", float)
_phipimu_vars['Ds_ip'] = Var("userFloat('Ds_ip')", float)
_phipimu_vars['Ds_iperr'] = Var("userFloat('Ds_iperr')", float)
_phipimu_vars['Ds_ipsig'] = Var("userFloat('Ds_ipsig')", float)
_phipimu_vars['Ds_ipxy'] = Var("userFloat('Ds_ipxy')", float)
_phipimu_vars['Ds_ipxyerr'] = Var("userFloat('Ds_ipxyerr')", float)
_phipimu_vars['Ds_ipxysig'] = Var("userFloat('Ds_ipxysig')", float)
_phipimu_vars['dira'] = Var("userFloat('dira')", float)
_phipimu_vars['Ds_FDxy'] = Var("userFloat('Ds_FDxy')", float)
_phipimu_vars['Ds_FDxyerr'] = Var("userFloat('Ds_FDxyerr')", float)
_phipimu_vars['Ds_FDxysig'] = Var("userFloat('Ds_FDxysig')", float)
_phipimu_vars['Ds_FD'] = Var("userFloat('Ds_FD')", float)
_phipimu_vars['Ds_FDerr'] = Var("userFloat('Ds_FDerr')", float)
_phipimu_vars['Ds_FDsig'] = Var("userFloat('Ds_FDsig')", float)
_phipimu_vars['Ds_IsoR03_sumChargedHadronPt'] = Var("userFloat('Ds_IsoR03_sumChargedHadronPt')", float)
_phipimu_vars['Ds_IsoR03_sumNeutralHadronEt'] = Var("userFloat('Ds_IsoR03_sumNeutralHadronEt')", float)
_phipimu_vars['Ds_IsoR03_sumPhotonEt'] = Var("userFloat('Ds_IsoR03_sumPhotonEt')", float)
_phipimu_vars['Ds_IsoR03_sumPUPt'] = Var("userFloat('Ds_IsoR03_sumPUPt')", float)
_phipimu_vars['Ds_IsoR03_PFIso'] = Var("userFloat('Ds_IsoR03_PFIso')", float)
_phipimu_vars['Ds_IsoR03_RelIso'] = Var("userFloat('Ds_IsoR03_RelIso')", float)
_phipimu_vars['Ds_IsoR04_sumChargedHadronPt'] = Var("userFloat('Ds_IsoR04_sumChargedHadronPt')", float)
_phipimu_vars['Ds_IsoR04_sumNeutralHadronEt'] = Var("userFloat('Ds_IsoR04_sumNeutralHadronEt')", float)
_phipimu_vars['Ds_IsoR04_sumPhotonEt'] = Var("userFloat('Ds_IsoR04_sumPhotonEt')", float)
_phipimu_vars['Ds_IsoR04_sumPUPt'] = Var("userFloat('Ds_IsoR04_sumPUPt')", float)
_phipimu_vars['Ds_IsoR04_PFIso'] = Var("userFloat('Ds_IsoR04_PFIso')", float)
_phipimu_vars['Ds_IsoR04_RelIso'] = Var("userFloat('Ds_IsoR04_RelIso')", float)
_phipimu_vars['Ds_nearestjet_dR'] = Var("userFloat('Ds_nearestjet_dR')", float)
_phipimu_vars['Ds_nearestjet_bscore'] = Var("userFloat('Ds_nearestjet_bscore')", float)
_phipimu_vars['n_b_jets_loose_dR03'] = Var("userInt('n_b_jets_loose_dR03')", int)
_phipimu_vars['n_b_jets_loose_dR04'] = Var("userInt('n_b_jets_loose_dR04')", int)
_phipimu_vars['n_b_jets_medium_dR03'] = Var("userInt('n_b_jets_medium_dR03')", int)
_phipimu_vars['n_b_jets_medium_dR04'] = Var("userInt('n_b_jets_medium_dR04')", int)
_phipimu_vars['n_b_jets_tight_dR03'] = Var("userInt('n_b_jets_tight_dR03')", int)
_phipimu_vars['n_b_jets_tight_dR04'] = Var("userInt('n_b_jets_tight_dR04')", int)
_phipimu_vars['n_b_jets_loose_pt20_dR03'] = Var("userInt('n_b_jets_loose_pt20_dR03')", int)
_phipimu_vars['n_b_jets_loose_pt20_dR04'] = Var("userInt('n_b_jets_loose_pt20_dR04')", int)
_phipimu_vars['n_b_jets_medium_pt20_dR03'] = Var("userInt('n_b_jets_medium_pt20_dR03')", int)
_phipimu_vars['n_b_jets_medium_pt20_dR04'] = Var("userInt('n_b_jets_medium_pt20_dR04')", int)
_phipimu_vars['n_b_jets_tight_pt20_dR03'] = Var("userInt('n_b_jets_tight_pt20_dR03')", int)
_phipimu_vars['n_b_jets_tight_pt20_dR04'] = Var("userInt('n_b_jets_tight_pt20_dR04')", int)
_phipimu_vars['Dsst_IsoR03_sumChargedHadronPt'] = Var("userFloat('Dsst_IsoR03_sumChargedHadronPt')", float)
_phipimu_vars['Dsst_IsoR03_sumNeutralHadronEt'] = Var("userFloat('Dsst_IsoR03_sumNeutralHadronEt')", float)
_phipimu_vars['Dsst_IsoR03_sumPhotonEt'] = Var("userFloat('Dsst_IsoR03_sumPhotonEt')", float)
_phipimu_vars['Dsst_IsoR03_sumPUPt'] = Var("userFloat('Dsst_IsoR03_sumPUPt')", float)
_phipimu_vars['Dsst_IsoR03_PFIso'] = Var("userFloat('Dsst_IsoR03_PFIso')", float)
_phipimu_vars['Dsst_IsoR03_RelIso'] = Var("userFloat('Dsst_IsoR03_RelIso')", float)
_phipimu_vars['Dsst_IsoR04_sumChargedHadronPt'] = Var("userFloat('Dsst_IsoR04_sumChargedHadronPt')", float)
_phipimu_vars['Dsst_IsoR04_sumNeutralHadronEt'] = Var("userFloat('Dsst_IsoR04_sumNeutralHadronEt')", float)
_phipimu_vars['Dsst_IsoR04_sumPhotonEt'] = Var("userFloat('Dsst_IsoR04_sumPhotonEt')", float)
_phipimu_vars['Dsst_IsoR04_sumPUPt'] = Var("userFloat('Dsst_IsoR04_sumPUPt')", float)
_phipimu_vars['Dsst_IsoR04_PFIso'] = Var("userFloat('Dsst_IsoR04_PFIso')", float)
_phipimu_vars['Dsst_IsoR04_RelIso'] = Var("userFloat('Dsst_IsoR04_RelIso')", float)
_phipimu_vars['Kp_match'] = Var("userInt('Kp_match')", int)
_phipimu_vars['Km_match'] = Var("userInt('Km_match')", int)
_phipimu_vars['phi_match'] = Var("userInt('phi_match')", int)
_phipimu_vars['pi_match'] = Var("userInt('pi_match')", int)
_phipimu_vars['Ds_match'] = Var("userInt('Ds_match')", int)
_phipimu_vars['gamma_match'] = Var("userInt('gamma_match')", int)
_phipimu_vars['Dsst_match'] = Var("userInt('Dsst_match')", int)
_phipimu_vars['event_match'] = Var("userInt('event_match')", int)
_phipimu_vars["nCandidates"] = Var("userInt('nCandidates')", int, doc="Ds(*) candidates passing all cuts in the event")
# 15_0_X: SimpleFlatTableProducer<reco::Candidate> parses expressions at construction unless
# lazyEval=True (13_0_X hard-coded lazy=true), and reco::Candidate has no userFloat/userInt ->
# "no method or data member named userFloat". Lazy = resolved on the concrete
# pat::CompositeCandidate at runtime, as in 13_0_13.
for _v in _phipimu_vars.values():
    _v.lazyEval = cms.untracked.bool(True)

phipimuCandTable = simpleSingletonCandidateFlatTableProducer.clone(
    src       = cms.InputTag("bestPhiPiMuCand"),
    name      = cms.string(""),   # bare leaf branch names, no collection prefix / nX counter
    doc       = cms.string("H -> Ds(*) W, Ds -> phi pi candidate (highest-Ds_pt per event)"),
    variables = cms.PSet(**_phipimu_vars),
)


# ============================================================================
# GenTag variant: background gen-Ds truth tagging (W+jets etc.). Standalone
# table, NOT a NanoAOD extension -- the GenTag tree is not a superset of the
# nominal one (it drops the 14 signal *_match / Gen_* branches and adds 30
# *_gen_* / cand_gen_* branches), so it gets its own full table.
# ============================================================================
phipimuCandGenTag = cms.EDProducer(
    "HDsPhiPiMuGenTagProducer",
    sameSignPi = cms.bool(False),
    # same 2024 jetid.json as phipimuCand
    jetIdFile  = cms.FileInPath("EDAnalyzers/Reconstruction/data/jetid_2024_Summer24.json"),
    jetIdName  = cms.string("AK4PUPPI_Tight"),
)

_phipimu_gentag_vars = {}
_phipimu_gentag_vars['cand_id'] = Var("userInt('cand_id')", int)
_phipimu_gentag_vars['n_gen_Ds'] = Var("userInt('n_gen_Ds')", int)
_phipimu_gentag_vars['n_gen_D'] = Var("userInt('n_gen_D')", int)
_phipimu_gentag_vars['n_gen_Ds_phipi'] = Var("userInt('n_gen_Ds_phipi')", int)
_phipimu_gentag_vars['trig_HLT_IsoMu24'] = Var("userInt('trig_HLT_IsoMu24')", int)
_phipimu_gentag_vars['trig_HLT_Mu50'] = Var("userInt('trig_HLT_Mu50')", int)
_phipimu_gentag_vars['primvtx_isValid'] = Var("userInt('primvtx_isValid')", int)
_phipimu_gentag_vars['primvtx_isFake'] = Var("userInt('primvtx_isFake')", int)
_phipimu_gentag_vars['primvtx_chi2'] = Var("userFloat('primvtx_chi2')", float)
_phipimu_gentag_vars['primvtx_ndof'] = Var("userInt('primvtx_ndof')", int)
_phipimu_gentag_vars['primvtx_chi2ndof'] = Var("userFloat('primvtx_chi2ndof')", float)
_phipimu_gentag_vars['primvtx_vx'] = Var("userFloat('primvtx_vx')", float)
_phipimu_gentag_vars['primvtx_vy'] = Var("userFloat('primvtx_vy')", float)
_phipimu_gentag_vars['primvtx_vz'] = Var("userFloat('primvtx_vz')", float)
_phipimu_gentag_vars['primvtx_vxerr'] = Var("userFloat('primvtx_vxerr')", float)
_phipimu_gentag_vars['primvtx_vyerr'] = Var("userFloat('primvtx_vyerr')", float)
_phipimu_gentag_vars['primvtx_vzerr'] = Var("userFloat('primvtx_vzerr')", float)
_phipimu_gentag_vars['met_sig'] = Var("userFloat('met_sig')", float)
_phipimu_gentag_vars['met_phi'] = Var("userFloat('met_phi')", float)
_phipimu_gentag_vars['met_px'] = Var("userFloat('met_px')", float)
_phipimu_gentag_vars['met_py'] = Var("userFloat('met_py')", float)
_phipimu_gentag_vars['met_pt'] = Var("userFloat('met_pt')", float)
_phipimu_gentag_vars['met_sumEt'] = Var("userFloat('met_sumEt')", float)
_phipimu_gentag_vars['W_tmass'] = Var("userFloat('W_tmass')", float)
_phipimu_gentag_vars['num_jets'] = Var("userInt('num_jets')", int)
_phipimu_gentag_vars['num_jets_pt20'] = Var("userInt('num_jets_pt20')", int)
_phipimu_gentag_vars['num_jets_pt30'] = Var("userInt('num_jets_pt30')", int)
_phipimu_gentag_vars['num_jets_pt40'] = Var("userInt('num_jets_pt40')", int)
_phipimu_gentag_vars['num_jets_pt50'] = Var("userInt('num_jets_pt50')", int)
_phipimu_gentag_vars['num_jets_pt60'] = Var("userInt('num_jets_pt60')", int)
_phipimu_gentag_vars['num_jets_pt70'] = Var("userInt('num_jets_pt70')", int)
_phipimu_gentag_vars['num_jets_pt80'] = Var("userInt('num_jets_pt80')", int)
_phipimu_gentag_vars['num_jets_pt90'] = Var("userInt('num_jets_pt90')", int)
_phipimu_gentag_vars['num_jets_pt100'] = Var("userInt('num_jets_pt100')", int)
_phipimu_gentag_vars['jet_ht'] = Var("userFloat('jet_ht')", float)
_phipimu_gentag_vars['jet_ht_pt20'] = Var("userFloat('jet_ht_pt20')", float)
_phipimu_gentag_vars['jet_leadpt'] = Var("userFloat('jet_leadpt')", float)
_phipimu_gentag_vars['jet_maxbscore'] = Var("userFloat('jet_maxbscore')", float)
_phipimu_gentag_vars['nTrueInt'] = Var("userFloat('nTrueInt')", float)
_phipimu_gentag_vars['nPUInt'] = Var("userInt('nPUInt')", int)
_phipimu_gentag_vars['num_os_mu_loose'] = Var("userInt('num_os_mu_loose')", int)
_phipimu_gentag_vars['num_ss_mu_loose'] = Var("userInt('num_ss_mu_loose')", int)
_phipimu_gentag_vars['num_os_mu_medium'] = Var("userInt('num_os_mu_medium')", int)
_phipimu_gentag_vars['num_ss_mu_medium'] = Var("userInt('num_ss_mu_medium')", int)
_phipimu_gentag_vars['num_os_mu_tight'] = Var("userInt('num_os_mu_tight')", int)
_phipimu_gentag_vars['num_ss_mu_tight'] = Var("userInt('num_ss_mu_tight')", int)
_phipimu_gentag_vars['num_os_e_cutloose'] = Var("userInt('num_os_e_cutloose')", int)
_phipimu_gentag_vars['num_ss_e_cutloose'] = Var("userInt('num_ss_e_cutloose')", int)
_phipimu_gentag_vars['num_os_e_cutmedium'] = Var("userInt('num_os_e_cutmedium')", int)
_phipimu_gentag_vars['num_ss_e_cutmedium'] = Var("userInt('num_ss_e_cutmedium')", int)
_phipimu_gentag_vars['num_os_e_cuttight'] = Var("userInt('num_os_e_cuttight')", int)
_phipimu_gentag_vars['num_ss_e_cuttight'] = Var("userInt('num_ss_e_cuttight')", int)
_phipimu_gentag_vars['num_os_e_mvawp80'] = Var("userInt('num_os_e_mvawp80')", int)
_phipimu_gentag_vars['num_ss_e_mvawp80'] = Var("userInt('num_ss_e_mvawp80')", int)
_phipimu_gentag_vars['num_os_e_mvawp90'] = Var("userInt('num_os_e_mvawp90')", int)
_phipimu_gentag_vars['num_ss_e_mvawp90'] = Var("userInt('num_ss_e_mvawp90')", int)
_phipimu_gentag_vars['mu_charge'] = Var("userInt('mu_charge')", int)
_phipimu_gentag_vars['mu_eta'] = Var("userFloat('mu_eta')", float)
_phipimu_gentag_vars['mu_phi'] = Var("userFloat('mu_phi')", float)
_phipimu_gentag_vars['mu_px'] = Var("userFloat('mu_px')", float)
_phipimu_gentag_vars['mu_py'] = Var("userFloat('mu_py')", float)
_phipimu_gentag_vars['mu_pz'] = Var("userFloat('mu_pz')", float)
_phipimu_gentag_vars['mu_pt'] = Var("userFloat('mu_pt')", float)
_phipimu_gentag_vars['mu_p'] = Var("userFloat('mu_p')", float)
_phipimu_gentag_vars['mu_isHighPt'] = Var("userInt('mu_isHighPt')", int)
_phipimu_gentag_vars['mu_isLoose'] = Var("userInt('mu_isLoose')", int)
_phipimu_gentag_vars['mu_isMedium'] = Var("userInt('mu_isMedium')", int)
_phipimu_gentag_vars['mu_isSoft'] = Var("userInt('mu_isSoft')", int)
_phipimu_gentag_vars['mu_isTight'] = Var("userInt('mu_isTight')", int)
_phipimu_gentag_vars['mu_isPF'] = Var("userInt('mu_isPF')", int)
_phipimu_gentag_vars['mu_isTracker'] = Var("userInt('mu_isTracker')", int)
_phipimu_gentag_vars['mu_isGlobal'] = Var("userInt('mu_isGlobal')", int)
_phipimu_gentag_vars['mu_ip'] = Var("userFloat('mu_ip')", float)
_phipimu_gentag_vars['mu_iperr'] = Var("userFloat('mu_iperr')", float)
_phipimu_gentag_vars['mu_ipsig'] = Var("userFloat('mu_ipsig')", float)
_phipimu_gentag_vars['mu_ipxy'] = Var("userFloat('mu_ipxy')", float)
_phipimu_gentag_vars['mu_ipxyerr'] = Var("userFloat('mu_ipxyerr')", float)
_phipimu_gentag_vars['mu_ipxysig'] = Var("userFloat('mu_ipxysig')", float)
_phipimu_gentag_vars['mu_IsoR03_sumChargedHadronPt'] = Var("userFloat('mu_IsoR03_sumChargedHadronPt')", float)
_phipimu_gentag_vars['mu_IsoR03_sumNeutralHadronEt'] = Var("userFloat('mu_IsoR03_sumNeutralHadronEt')", float)
_phipimu_gentag_vars['mu_IsoR03_sumPhotonEt'] = Var("userFloat('mu_IsoR03_sumPhotonEt')", float)
_phipimu_gentag_vars['mu_IsoR03_sumPUPt'] = Var("userFloat('mu_IsoR03_sumPUPt')", float)
_phipimu_gentag_vars['mu_IsoR03_PFIso'] = Var("userFloat('mu_IsoR03_PFIso')", float)
_phipimu_gentag_vars['mu_IsoR03_RelIso'] = Var("userFloat('mu_IsoR03_RelIso')", float)
_phipimu_gentag_vars['mu_IsoR04_sumChargedHadronPt'] = Var("userFloat('mu_IsoR04_sumChargedHadronPt')", float)
_phipimu_gentag_vars['mu_IsoR04_sumNeutralHadronEt'] = Var("userFloat('mu_IsoR04_sumNeutralHadronEt')", float)
_phipimu_gentag_vars['mu_IsoR04_sumPhotonEt'] = Var("userFloat('mu_IsoR04_sumPhotonEt')", float)
_phipimu_gentag_vars['mu_IsoR04_sumPUPt'] = Var("userFloat('mu_IsoR04_sumPUPt')", float)
_phipimu_gentag_vars['mu_IsoR04_PFIso'] = Var("userFloat('mu_IsoR04_PFIso')", float)
_phipimu_gentag_vars['mu_IsoR04_RelIso'] = Var("userFloat('mu_IsoR04_RelIso')", float)
_phipimu_gentag_vars['Kp_charge'] = Var("userInt('Kp_charge')", int)
_phipimu_gentag_vars['Kp_eta'] = Var("userFloat('Kp_eta')", float)
_phipimu_gentag_vars['Kp_phi'] = Var("userFloat('Kp_phi')", float)
_phipimu_gentag_vars['Kp_px'] = Var("userFloat('Kp_px')", float)
_phipimu_gentag_vars['Kp_py'] = Var("userFloat('Kp_py')", float)
_phipimu_gentag_vars['Kp_pz'] = Var("userFloat('Kp_pz')", float)
_phipimu_gentag_vars['Kp_pt'] = Var("userFloat('Kp_pt')", float)
_phipimu_gentag_vars['Kp_p'] = Var("userFloat('Kp_p')", float)
_phipimu_gentag_vars['Kp_mass'] = Var("userFloat('Kp_mass')", float)
_phipimu_gentag_vars['Kp_PVassoc'] = Var("userInt('Kp_PVassoc')", int)
_phipimu_gentag_vars['Km_charge'] = Var("userInt('Km_charge')", int)
_phipimu_gentag_vars['Km_eta'] = Var("userFloat('Km_eta')", float)
_phipimu_gentag_vars['Km_phi'] = Var("userFloat('Km_phi')", float)
_phipimu_gentag_vars['Km_px'] = Var("userFloat('Km_px')", float)
_phipimu_gentag_vars['Km_py'] = Var("userFloat('Km_py')", float)
_phipimu_gentag_vars['Km_pz'] = Var("userFloat('Km_pz')", float)
_phipimu_gentag_vars['Km_pt'] = Var("userFloat('Km_pt')", float)
_phipimu_gentag_vars['Km_p'] = Var("userFloat('Km_p')", float)
_phipimu_gentag_vars['Km_mass'] = Var("userFloat('Km_mass')", float)
_phipimu_gentag_vars['Km_PVassoc'] = Var("userInt('Km_PVassoc')", int)
_phipimu_gentag_vars['pi_charge'] = Var("userInt('pi_charge')", int)
_phipimu_gentag_vars['pi_eta'] = Var("userFloat('pi_eta')", float)
_phipimu_gentag_vars['pi_phi'] = Var("userFloat('pi_phi')", float)
_phipimu_gentag_vars['pi_px'] = Var("userFloat('pi_px')", float)
_phipimu_gentag_vars['pi_py'] = Var("userFloat('pi_py')", float)
_phipimu_gentag_vars['pi_pz'] = Var("userFloat('pi_pz')", float)
_phipimu_gentag_vars['pi_pt'] = Var("userFloat('pi_pt')", float)
_phipimu_gentag_vars['pi_p'] = Var("userFloat('pi_p')", float)
_phipimu_gentag_vars['pi_mass'] = Var("userFloat('pi_mass')", float)
_phipimu_gentag_vars['pi_PVassoc'] = Var("userInt('pi_PVassoc')", int)
_phipimu_gentag_vars['phi_charge'] = Var("userInt('phi_charge')", int)
_phipimu_gentag_vars['phi_eta'] = Var("userFloat('phi_eta')", float)
_phipimu_gentag_vars['phi_phi'] = Var("userFloat('phi_phi')", float)
_phipimu_gentag_vars['phi_px'] = Var("userFloat('phi_px')", float)
_phipimu_gentag_vars['phi_py'] = Var("userFloat('phi_py')", float)
_phipimu_gentag_vars['phi_pz'] = Var("userFloat('phi_pz')", float)
_phipimu_gentag_vars['phi_pt'] = Var("userFloat('phi_pt')", float)
_phipimu_gentag_vars['phi_p'] = Var("userFloat('phi_p')", float)
_phipimu_gentag_vars['phi_mass'] = Var("userFloat('phi_mass')", float)
_phipimu_gentag_vars['Ds_charge'] = Var("userInt('Ds_charge')", int)
_phipimu_gentag_vars['Ds_eta'] = Var("userFloat('Ds_eta')", float)
_phipimu_gentag_vars['Ds_phi'] = Var("userFloat('Ds_phi')", float)
_phipimu_gentag_vars['Ds_px'] = Var("userFloat('Ds_px')", float)
_phipimu_gentag_vars['Ds_py'] = Var("userFloat('Ds_py')", float)
_phipimu_gentag_vars['Ds_pz'] = Var("userFloat('Ds_pz')", float)
_phipimu_gentag_vars['Ds_pt'] = Var("userFloat('Ds_pt')", float)
_phipimu_gentag_vars['Ds_p'] = Var("userFloat('Ds_p')", float)
_phipimu_gentag_vars['Ds_mass'] = Var("userFloat('Ds_mass')", float)
_phipimu_gentag_vars['Dsmu_charge'] = Var("userInt('Dsmu_charge')", int)
_phipimu_gentag_vars['Dsmu_eta'] = Var("userFloat('Dsmu_eta')", float)
_phipimu_gentag_vars['Dsmu_phi'] = Var("userFloat('Dsmu_phi')", float)
_phipimu_gentag_vars['Dsmu_px'] = Var("userFloat('Dsmu_px')", float)
_phipimu_gentag_vars['Dsmu_py'] = Var("userFloat('Dsmu_py')", float)
_phipimu_gentag_vars['Dsmu_pz'] = Var("userFloat('Dsmu_pz')", float)
_phipimu_gentag_vars['Dsmu_pt'] = Var("userFloat('Dsmu_pt')", float)
_phipimu_gentag_vars['Dsmu_p'] = Var("userFloat('Dsmu_p')", float)
_phipimu_gentag_vars['Dsmu_mass'] = Var("userFloat('Dsmu_mass')", float)
_phipimu_gentag_vars['Dsmu_Ht'] = Var("userFloat('Dsmu_Ht')", float)
_phipimu_gentag_vars['n_gamma_window'] = Var("userInt('n_gamma_window')", int)
_phipimu_gentag_vars['gamma_uc_dM'] = Var("userFloat('gamma_uc_dM')", float)
_phipimu_gentag_vars['gamma_uc_pt'] = Var("userFloat('gamma_uc_pt')", float)
_phipimu_gentag_vars['gamma_uc_dR_Ds'] = Var("userFloat('gamma_uc_dR_Ds')", float)
_phipimu_gentag_vars['has_gamma'] = Var("userInt('has_gamma')", int)
_phipimu_gentag_vars['gamma_charge'] = Var("userInt('gamma_charge')", int)
_phipimu_gentag_vars['gamma_eta'] = Var("userFloat('gamma_eta')", float)
_phipimu_gentag_vars['gamma_phi'] = Var("userFloat('gamma_phi')", float)
_phipimu_gentag_vars['gamma_px'] = Var("userFloat('gamma_px')", float)
_phipimu_gentag_vars['gamma_py'] = Var("userFloat('gamma_py')", float)
_phipimu_gentag_vars['gamma_pz'] = Var("userFloat('gamma_pz')", float)
_phipimu_gentag_vars['gamma_pt'] = Var("userFloat('gamma_pt')", float)
_phipimu_gentag_vars['gamma_p'] = Var("userFloat('gamma_p')", float)
_phipimu_gentag_vars['gamma_mass'] = Var("userFloat('gamma_mass')", float)
_phipimu_gentag_vars['gamma_PVassoc'] = Var("userInt('gamma_PVassoc')", int)
_phipimu_gentag_vars['Dsst_charge'] = Var("userInt('Dsst_charge')", int)
_phipimu_gentag_vars['Dsst_eta'] = Var("userFloat('Dsst_eta')", float)
_phipimu_gentag_vars['Dsst_phi'] = Var("userFloat('Dsst_phi')", float)
_phipimu_gentag_vars['Dsst_px'] = Var("userFloat('Dsst_px')", float)
_phipimu_gentag_vars['Dsst_py'] = Var("userFloat('Dsst_py')", float)
_phipimu_gentag_vars['Dsst_pz'] = Var("userFloat('Dsst_pz')", float)
_phipimu_gentag_vars['Dsst_pt'] = Var("userFloat('Dsst_pt')", float)
_phipimu_gentag_vars['Dsst_p'] = Var("userFloat('Dsst_p')", float)
_phipimu_gentag_vars['Dsst_mass'] = Var("userFloat('Dsst_mass')", float)
_phipimu_gentag_vars['Dsstmu_charge'] = Var("userInt('Dsstmu_charge')", int)
_phipimu_gentag_vars['Dsstmu_eta'] = Var("userFloat('Dsstmu_eta')", float)
_phipimu_gentag_vars['Dsstmu_phi'] = Var("userFloat('Dsstmu_phi')", float)
_phipimu_gentag_vars['Dsstmu_px'] = Var("userFloat('Dsstmu_px')", float)
_phipimu_gentag_vars['Dsstmu_py'] = Var("userFloat('Dsstmu_py')", float)
_phipimu_gentag_vars['Dsstmu_pz'] = Var("userFloat('Dsstmu_pz')", float)
_phipimu_gentag_vars['Dsstmu_pt'] = Var("userFloat('Dsstmu_pt')", float)
_phipimu_gentag_vars['Dsstmu_p'] = Var("userFloat('Dsstmu_p')", float)
_phipimu_gentag_vars['Dsstmu_mass'] = Var("userFloat('Dsstmu_mass')", float)
_phipimu_gentag_vars['Dsstmu_Ht'] = Var("userFloat('Dsstmu_Ht')", float)
_phipimu_gentag_vars['Ds_vx'] = Var("userFloat('Ds_vx')", float)
_phipimu_gentag_vars['Ds_vy'] = Var("userFloat('Ds_vy')", float)
_phipimu_gentag_vars['Ds_vz'] = Var("userFloat('Ds_vz')", float)
_phipimu_gentag_vars['Ds_vxerr'] = Var("userFloat('Ds_vxerr')", float)
_phipimu_gentag_vars['Ds_vyerr'] = Var("userFloat('Ds_vyerr')", float)
_phipimu_gentag_vars['Ds_vzerr'] = Var("userFloat('Ds_vzerr')", float)
_phipimu_gentag_vars['Ds_chi2'] = Var("userFloat('Ds_chi2')", float)
_phipimu_gentag_vars['Ds_ndf'] = Var("userInt('Ds_ndf')", int)
_phipimu_gentag_vars['Ds_chi2ndf'] = Var("userFloat('Ds_chi2ndf')", float)
_phipimu_gentag_vars['Ds_prob'] = Var("userFloat('Ds_prob')", float)
_phipimu_gentag_vars['dR_Kp_Km'] = Var("userFloat('dR_Kp_Km')", float)
_phipimu_gentag_vars['dR_Kp_pi'] = Var("userFloat('dR_Kp_pi')", float)
_phipimu_gentag_vars['dR_Kp_Ds'] = Var("userFloat('dR_Kp_Ds')", float)
_phipimu_gentag_vars['dR_Km_pi'] = Var("userFloat('dR_Km_pi')", float)
_phipimu_gentag_vars['dR_Km_Ds'] = Var("userFloat('dR_Km_Ds')", float)
_phipimu_gentag_vars['dR_pi_Ds'] = Var("userFloat('dR_pi_Ds')", float)
_phipimu_gentag_vars['dR_phi_pi'] = Var("userFloat('dR_phi_pi')", float)
_phipimu_gentag_vars['dR_phi_Ds'] = Var("userFloat('dR_phi_Ds')", float)
_phipimu_gentag_vars['dR_Kp_mu'] = Var("userFloat('dR_Kp_mu')", float)
_phipimu_gentag_vars['dR_Km_mu'] = Var("userFloat('dR_Km_mu')", float)
_phipimu_gentag_vars['dR_pi_mu'] = Var("userFloat('dR_pi_mu')", float)
_phipimu_gentag_vars['dR_phi_mu'] = Var("userFloat('dR_phi_mu')", float)
_phipimu_gentag_vars['dR_Ds_mu'] = Var("userFloat('dR_Ds_mu')", float)
_phipimu_gentag_vars['dR_Kp_gamma'] = Var("userFloat('dR_Kp_gamma')", float)
_phipimu_gentag_vars['dR_Kp_Dsst'] = Var("userFloat('dR_Kp_Dsst')", float)
_phipimu_gentag_vars['dR_Km_gamma'] = Var("userFloat('dR_Km_gamma')", float)
_phipimu_gentag_vars['dR_Km_Dsst'] = Var("userFloat('dR_Km_Dsst')", float)
_phipimu_gentag_vars['dR_pi_gamma'] = Var("userFloat('dR_pi_gamma')", float)
_phipimu_gentag_vars['dR_pi_Dsst'] = Var("userFloat('dR_pi_Dsst')", float)
_phipimu_gentag_vars['dR_phi_gamma'] = Var("userFloat('dR_phi_gamma')", float)
_phipimu_gentag_vars['dR_phi_Dsst'] = Var("userFloat('dR_phi_Dsst')", float)
_phipimu_gentag_vars['dR_Ds_gamma'] = Var("userFloat('dR_Ds_gamma')", float)
_phipimu_gentag_vars['dR_Ds_Dsst'] = Var("userFloat('dR_Ds_Dsst')", float)
_phipimu_gentag_vars['dR_gamma_Dsst'] = Var("userFloat('dR_gamma_Dsst')", float)
_phipimu_gentag_vars['dR_gamma_mu'] = Var("userFloat('dR_gamma_mu')", float)
_phipimu_gentag_vars['dR_Dsst_mu'] = Var("userFloat('dR_Dsst_mu')", float)
_phipimu_gentag_vars['Kp_ip'] = Var("userFloat('Kp_ip')", float)
_phipimu_gentag_vars['Kp_iperr'] = Var("userFloat('Kp_iperr')", float)
_phipimu_gentag_vars['Kp_ipsig'] = Var("userFloat('Kp_ipsig')", float)
_phipimu_gentag_vars['Kp_ipxy'] = Var("userFloat('Kp_ipxy')", float)
_phipimu_gentag_vars['Kp_ipxyerr'] = Var("userFloat('Kp_ipxyerr')", float)
_phipimu_gentag_vars['Kp_ipxysig'] = Var("userFloat('Kp_ipxysig')", float)
_phipimu_gentag_vars['Km_ip'] = Var("userFloat('Km_ip')", float)
_phipimu_gentag_vars['Km_iperr'] = Var("userFloat('Km_iperr')", float)
_phipimu_gentag_vars['Km_ipsig'] = Var("userFloat('Km_ipsig')", float)
_phipimu_gentag_vars['Km_ipxy'] = Var("userFloat('Km_ipxy')", float)
_phipimu_gentag_vars['Km_ipxyerr'] = Var("userFloat('Km_ipxyerr')", float)
_phipimu_gentag_vars['Km_ipxysig'] = Var("userFloat('Km_ipxysig')", float)
_phipimu_gentag_vars['pi_ip'] = Var("userFloat('pi_ip')", float)
_phipimu_gentag_vars['pi_iperr'] = Var("userFloat('pi_iperr')", float)
_phipimu_gentag_vars['pi_ipsig'] = Var("userFloat('pi_ipsig')", float)
_phipimu_gentag_vars['pi_ipxy'] = Var("userFloat('pi_ipxy')", float)
_phipimu_gentag_vars['pi_ipxyerr'] = Var("userFloat('pi_ipxyerr')", float)
_phipimu_gentag_vars['pi_ipxysig'] = Var("userFloat('pi_ipxysig')", float)
_phipimu_gentag_vars['Ds_ip'] = Var("userFloat('Ds_ip')", float)
_phipimu_gentag_vars['Ds_iperr'] = Var("userFloat('Ds_iperr')", float)
_phipimu_gentag_vars['Ds_ipsig'] = Var("userFloat('Ds_ipsig')", float)
_phipimu_gentag_vars['Ds_ipxy'] = Var("userFloat('Ds_ipxy')", float)
_phipimu_gentag_vars['Ds_ipxyerr'] = Var("userFloat('Ds_ipxyerr')", float)
_phipimu_gentag_vars['Ds_ipxysig'] = Var("userFloat('Ds_ipxysig')", float)
_phipimu_gentag_vars['dira'] = Var("userFloat('dira')", float)
_phipimu_gentag_vars['Ds_FDxy'] = Var("userFloat('Ds_FDxy')", float)
_phipimu_gentag_vars['Ds_FDxyerr'] = Var("userFloat('Ds_FDxyerr')", float)
_phipimu_gentag_vars['Ds_FDxysig'] = Var("userFloat('Ds_FDxysig')", float)
_phipimu_gentag_vars['Ds_FD'] = Var("userFloat('Ds_FD')", float)
_phipimu_gentag_vars['Ds_FDerr'] = Var("userFloat('Ds_FDerr')", float)
_phipimu_gentag_vars['Ds_FDsig'] = Var("userFloat('Ds_FDsig')", float)
_phipimu_gentag_vars['Ds_IsoR03_sumChargedHadronPt'] = Var("userFloat('Ds_IsoR03_sumChargedHadronPt')", float)
_phipimu_gentag_vars['Ds_IsoR03_sumNeutralHadronEt'] = Var("userFloat('Ds_IsoR03_sumNeutralHadronEt')", float)
_phipimu_gentag_vars['Ds_IsoR03_sumPhotonEt'] = Var("userFloat('Ds_IsoR03_sumPhotonEt')", float)
_phipimu_gentag_vars['Ds_IsoR03_sumPUPt'] = Var("userFloat('Ds_IsoR03_sumPUPt')", float)
_phipimu_gentag_vars['Ds_IsoR03_PFIso'] = Var("userFloat('Ds_IsoR03_PFIso')", float)
_phipimu_gentag_vars['Ds_IsoR03_RelIso'] = Var("userFloat('Ds_IsoR03_RelIso')", float)
_phipimu_gentag_vars['Ds_IsoR04_sumChargedHadronPt'] = Var("userFloat('Ds_IsoR04_sumChargedHadronPt')", float)
_phipimu_gentag_vars['Ds_IsoR04_sumNeutralHadronEt'] = Var("userFloat('Ds_IsoR04_sumNeutralHadronEt')", float)
_phipimu_gentag_vars['Ds_IsoR04_sumPhotonEt'] = Var("userFloat('Ds_IsoR04_sumPhotonEt')", float)
_phipimu_gentag_vars['Ds_IsoR04_sumPUPt'] = Var("userFloat('Ds_IsoR04_sumPUPt')", float)
_phipimu_gentag_vars['Ds_IsoR04_PFIso'] = Var("userFloat('Ds_IsoR04_PFIso')", float)
_phipimu_gentag_vars['Ds_IsoR04_RelIso'] = Var("userFloat('Ds_IsoR04_RelIso')", float)
_phipimu_gentag_vars['Ds_nearestjet_dR'] = Var("userFloat('Ds_nearestjet_dR')", float)
_phipimu_gentag_vars['Ds_nearestjet_bscore'] = Var("userFloat('Ds_nearestjet_bscore')", float)
_phipimu_gentag_vars['n_b_jets_loose_dR03'] = Var("userInt('n_b_jets_loose_dR03')", int)
_phipimu_gentag_vars['n_b_jets_loose_dR04'] = Var("userInt('n_b_jets_loose_dR04')", int)
_phipimu_gentag_vars['n_b_jets_medium_dR03'] = Var("userInt('n_b_jets_medium_dR03')", int)
_phipimu_gentag_vars['n_b_jets_medium_dR04'] = Var("userInt('n_b_jets_medium_dR04')", int)
_phipimu_gentag_vars['n_b_jets_tight_dR03'] = Var("userInt('n_b_jets_tight_dR03')", int)
_phipimu_gentag_vars['n_b_jets_tight_dR04'] = Var("userInt('n_b_jets_tight_dR04')", int)
_phipimu_gentag_vars['n_b_jets_loose_pt20_dR03'] = Var("userInt('n_b_jets_loose_pt20_dR03')", int)
_phipimu_gentag_vars['n_b_jets_loose_pt20_dR04'] = Var("userInt('n_b_jets_loose_pt20_dR04')", int)
_phipimu_gentag_vars['n_b_jets_medium_pt20_dR03'] = Var("userInt('n_b_jets_medium_pt20_dR03')", int)
_phipimu_gentag_vars['n_b_jets_medium_pt20_dR04'] = Var("userInt('n_b_jets_medium_pt20_dR04')", int)
_phipimu_gentag_vars['n_b_jets_tight_pt20_dR03'] = Var("userInt('n_b_jets_tight_pt20_dR03')", int)
_phipimu_gentag_vars['n_b_jets_tight_pt20_dR04'] = Var("userInt('n_b_jets_tight_pt20_dR04')", int)
_phipimu_gentag_vars['Dsst_IsoR03_sumChargedHadronPt'] = Var("userFloat('Dsst_IsoR03_sumChargedHadronPt')", float)
_phipimu_gentag_vars['Dsst_IsoR03_sumNeutralHadronEt'] = Var("userFloat('Dsst_IsoR03_sumNeutralHadronEt')", float)
_phipimu_gentag_vars['Dsst_IsoR03_sumPhotonEt'] = Var("userFloat('Dsst_IsoR03_sumPhotonEt')", float)
_phipimu_gentag_vars['Dsst_IsoR03_sumPUPt'] = Var("userFloat('Dsst_IsoR03_sumPUPt')", float)
_phipimu_gentag_vars['Dsst_IsoR03_PFIso'] = Var("userFloat('Dsst_IsoR03_PFIso')", float)
_phipimu_gentag_vars['Dsst_IsoR03_RelIso'] = Var("userFloat('Dsst_IsoR03_RelIso')", float)
_phipimu_gentag_vars['Dsst_IsoR04_sumChargedHadronPt'] = Var("userFloat('Dsst_IsoR04_sumChargedHadronPt')", float)
_phipimu_gentag_vars['Dsst_IsoR04_sumNeutralHadronEt'] = Var("userFloat('Dsst_IsoR04_sumNeutralHadronEt')", float)
_phipimu_gentag_vars['Dsst_IsoR04_sumPhotonEt'] = Var("userFloat('Dsst_IsoR04_sumPhotonEt')", float)
_phipimu_gentag_vars['Dsst_IsoR04_sumPUPt'] = Var("userFloat('Dsst_IsoR04_sumPUPt')", float)
_phipimu_gentag_vars['Dsst_IsoR04_PFIso'] = Var("userFloat('Dsst_IsoR04_PFIso')", float)
_phipimu_gentag_vars['Dsst_IsoR04_RelIso'] = Var("userFloat('Dsst_IsoR04_RelIso')", float)
_phipimu_gentag_vars['Kp_gen_pdgId'] = Var("userInt('Kp_gen_pdgId')", int)
_phipimu_gentag_vars['Km_gen_pdgId'] = Var("userInt('Km_gen_pdgId')", int)
_phipimu_gentag_vars['pi_gen_pdgId'] = Var("userInt('pi_gen_pdgId')", int)
_phipimu_gentag_vars['Kp_gen_mom_pdgId'] = Var("userInt('Kp_gen_mom_pdgId')", int)
_phipimu_gentag_vars['Km_gen_mom_pdgId'] = Var("userInt('Km_gen_mom_pdgId')", int)
_phipimu_gentag_vars['pi_gen_mom_pdgId'] = Var("userInt('pi_gen_mom_pdgId')", int)
_phipimu_gentag_vars['Kp_gen_mom_key'] = Var("userInt('Kp_gen_mom_key')", int)
_phipimu_gentag_vars['Km_gen_mom_key'] = Var("userInt('Km_gen_mom_key')", int)
_phipimu_gentag_vars['pi_gen_mom_key'] = Var("userInt('pi_gen_mom_key')", int)
_phipimu_gentag_vars['Kp_gen_hf_pdgId'] = Var("userInt('Kp_gen_hf_pdgId')", int)
_phipimu_gentag_vars['Km_gen_hf_pdgId'] = Var("userInt('Km_gen_hf_pdgId')", int)
_phipimu_gentag_vars['pi_gen_hf_pdgId'] = Var("userInt('pi_gen_hf_pdgId')", int)
_phipimu_gentag_vars['Kp_gen_hf_key'] = Var("userInt('Kp_gen_hf_key')", int)
_phipimu_gentag_vars['Km_gen_hf_key'] = Var("userInt('Km_gen_hf_key')", int)
_phipimu_gentag_vars['pi_gen_hf_key'] = Var("userInt('pi_gen_hf_key')", int)
_phipimu_gentag_vars['Kp_gen_hf_isMom'] = Var("userInt('Kp_gen_hf_isMom')", int)
_phipimu_gentag_vars['Km_gen_hf_isMom'] = Var("userInt('Km_gen_hf_isMom')", int)
_phipimu_gentag_vars['pi_gen_hf_isMom'] = Var("userInt('pi_gen_hf_isMom')", int)
_phipimu_gentag_vars['cand_gen_nmatched'] = Var("userInt('cand_gen_nmatched')", int)
_phipimu_gentag_vars['cand_gen_n_distinct_hf'] = Var("userInt('cand_gen_n_distinct_hf')", int)
_phipimu_gentag_vars['cand_gen_KK_same_mom'] = Var("userInt('cand_gen_KK_same_mom')", int)
_phipimu_gentag_vars['cand_gen_KK_mom_pdgId'] = Var("userInt('cand_gen_KK_mom_pdgId')", int)
_phipimu_gentag_vars['cand_gen_common_hf_pdgId'] = Var("userInt('cand_gen_common_hf_pdgId')", int)
_phipimu_gentag_vars['cand_gen_all_direct'] = Var("userInt('cand_gen_all_direct')", int)
_phipimu_gentag_vars['cand_gen_ntrue_K'] = Var("userInt('cand_gen_ntrue_K')", int)
_phipimu_gentag_vars['cand_gen_ntrue_pi'] = Var("userInt('cand_gen_ntrue_pi')", int)
_phipimu_gentag_vars['cand_gen_mode'] = Var("userInt('cand_gen_mode')", int)
_phipimu_gentag_vars["nCandidates"] = Var("userInt('nCandidates')", int, doc="Ds(*) candidates passing all cuts in the event")

# 15_0_X lazy evaluation, same reason as _phipimu_vars above.
for _v in _phipimu_gentag_vars.values():
    _v.lazyEval = cms.untracked.bool(True)

phipimuCandGenTagTable = simpleSingletonCandidateFlatTableProducer.clone(
    src       = cms.InputTag("bestPhiPiMuCand"),
    name      = cms.string(""),
    doc       = cms.string("H -> Ds(*) W GenTag candidate (highest-Ds_pt per event, background gen-Ds tagging)"),
    variables = cms.PSet(**_phipimu_gentag_vars),
)


# Pre-selection pileup reweighting denominator: genWeight-weighted nTrueInt over ALL
# processed MC events, written to the Runs tree (see plugins/NTrueIntCounterTableProducer.cc).
# The label must end in "Table" to be kept by NANOAODSIMEventContent.
nTrueIntTable = cms.EDProducer("NTrueIntCounterTableProducer",
    genEvent   = cms.InputTag("generator"),
    pileupInfo = cms.InputTag("slimmedAddPileupInfo"),
)


# ParticleNet (pfParticleNetFromMiniAODAK4PuppiCentralDiscriminatorsJetTags:BvsAll) L/M/T
# working points per era, used by both producers to count n_b_jets_{loose,medium,tight}.
# Source: BTV btagging.json particleNet_wp_values (2025-08-20), campaigns
#   2022   -> Run3-22CDSep23-Summer22-NanoAODv12
#   2022EE -> Run3-22EFGSep23-Summer22EE-NanoAODv12
# The producers declare these parameters REQUIRED with no default, so a config that never
# calls set_btag_wp() fails at construction instead of silently using another era's WPs.
PNET_WP = {
    "2022":   (0.0470, 0.2450, 0.6734),
    "2022EE": (0.0499, 0.2605, 0.6915),
}

# 2023 uses RobustParT instead of ParticleNet (decided 2026-10-30). b-score = probb+probbb+problepb,
# the same sum as nano's Jet_btagRobustParTAK4B. WPs: BTV btagging.json
# robustParticleTransformer_wp_values (latest), campaigns
#   2023     -> Run3-23CSep23-Summer23-NanoAODv12
#   2023BPix -> Run3-23DSep23-Summer23BPix-NanoAODv12
# pat::Jet::bDiscriminator returns -1000 for a missing label (no exception), so after changing
# these names check on a test file that the b-score lands in [0,1].
PART_DISC_NAMES = [
    "pfParticleTransformerAK4JetTags:probb",
    "pfParticleTransformerAK4JetTags:probbb",
    "pfParticleTransformerAK4JetTags:problepb",
]
PART_WP = {
    "2023":     (0.0681, 0.3487, 0.7969),
    "2023BPix": (0.0683, 0.3494, 0.7994),
}

# 2024 uses UnifiedParT (decided 2026-11-12). b-score = the single BvsAll discriminator, the same
# label as nano's Jet_btagUParTAK4B (NOT a probb+probbb+problepb sum). WPs: BTV btagging.json
# UParTAK4_wp_values, campaign Run3-24CDEReprocessingFGHIPrompt-Summer24-NanoAODv15 (unchanged
# 2025-06-22 .. 2026-10-20). Analysis uses tight only; L/M stored as for 2022/2023.
UPART_DISC_NAMES = [
    "pfUnifiedParticleTransformerAK4DiscriminatorsJetTags:BvsAll",
]
UPART_WP = {
    "2024": (0.0246, 0.1272, 0.4648),
}


def set_btag_wp(process, year):
    """Set the era's b-tagger L/M/T WPs on every candidate producer in the process.
    2022/2022EE: ParticleNet, the producers' default bDiscNames (not touched here).
    2023/2023BPix: RobustParT (bDiscNames overridden).
    2024: UnifiedParT (bDiscNames overridden)."""
    if year in PNET_WP:
        disc_names, (loose, medium, tight) = None, PNET_WP[year]
    elif year in PART_WP:
        disc_names, (loose, medium, tight) = PART_DISC_NAMES, PART_WP[year]
    elif year in UPART_WP:
        disc_names, (loose, medium, tight) = UPART_DISC_NAMES, UPART_WP[year]
    else:
        raise ValueError("no b-tag WPs for year %r (have %s)" % (year, sorted(PNET_WP) + sorted(PART_WP) + sorted(UPART_WP)))
    for name in ("phipimuCand", "phipimuCandGenTag"):
        if hasattr(process, name):
            mod = getattr(process, name)
            if disc_names is not None:
                mod.bDiscNames = cms.vstring(*disc_names)
            mod.bScoreWPLoose = cms.double(loose)
            mod.bScoreWPMedium = cms.double(medium)
            mod.bScoreWPTight = cms.double(tight)
    return process

def customise(process, tuplizer="nominal", is_data=False):
    """Wire the custom candidate path into an already-loaded standard-NANO process.

    tuplizer = "nominal" -> phipimuCand (HDsPhiPiMuProducer) + phipimuCandTable
    tuplizer = "gentag"  -> phipimuCandGenTag (HDsPhiPiMuGenTagProducer) + phipimuCandGenTagTable
    is_data  = True      -> skip sumw_step entirely: data has no gen weight / genWeightsTable
               (built on process.nanoSequence, not nanoSequenceMC, which never loads it).

    - phipimu_step: <producer> -> bestPhiPiMuCand (filter, highest Ds_pt) -> <table>.
      NanoAODOutputModule writes only events that pass this path.
    - sumw_step (MC only): genWeightsTable alone, SCHEDULED and unfiltered, so its produce()
      runs for every event and Runs-tree genEventSumw/genEventCount is the luminosity
      denominator over ALL generated events (stock nanoSequenceMC runs it as an unscheduled
      Task module, which would only fire for events whose output is kept -> undercounts the
      denominator).
      nTrueIntTable rides in the same path for the same reason: the Runs-tree nTrueIntSumw
      is the pileup reweighting denominator and must see every event, not just the kept ones.
    - the standard per-event nano tables stay unscheduled: they run only for the events the
      output keeps, saving the table CPU on the ~90% of events the filter drops.
    """
    if tuplizer == "gentag":
        prod_name, table = "phipimuCandGenTag", process.phipimuCandGenTagTable
    elif tuplizer == "nominal":
        prod_name, table = "phipimuCand", process.phipimuCandTable
    else:
        raise ValueError("tuplizer must be 'nominal' or 'gentag', got %r" % tuplizer)
    if is_data and tuplizer == "gentag":
        raise ValueError("GenTag producer reads prunedGenParticles -- meaningless on data")
    prod = getattr(process, prod_name)

    process.bestPhiPiMuCand.src = cms.InputTag(prod_name)
    process.phipimu_step = cms.Path(prod + process.bestPhiPiMuCand + table)
    if not is_data:
        process.sumw_step = cms.Path(process.genWeightsTable + process.nTrueIntTable)

    for outName in ("NANOAODSIMoutput", "NANOAODoutput"):
        if hasattr(process, outName):
            getattr(process, outName).SelectEvents = cms.untracked.PSet(
                SelectEvents=cms.vstring("phipimu_step")
            )

    if hasattr(process, "schedule") and process.schedule is not None:
        idx = len(process.schedule)
        for i, pth in enumerate(process.schedule):
            if pth is getattr(process, "nanoAOD_step", None):
                idx = i + 1
                break
        process.schedule.insert(idx, process.phipimu_step)
        if not is_data:
            process.schedule.insert(idx, process.sumw_step)

    return process
