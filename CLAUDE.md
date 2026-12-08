# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Working Convention

At the end of each session, update the "Last Session" section below. Keep only the two most
recent sessions here; move older ones verbatim to the top of `SESSION_LOG.md` (not auto-loaded).

## Environment Setup / Repository Layout

As of 2026-11-03 this checkout holds **only Python analysis code** (`analysis/`); there is no
C++ package to build here any more (the old private tuplizer `EDAnalyzers/`, `Tuples/`,
`GenCount/` were deleted, recover from git history if needed).

- **NanoAOD production** (C++ producers, cmsRun psets, condor/CRAB submission) lives in
  `/afs/cern.ch/work/k/kakang/H2DW/CMSSW_13_0_13/src/EDAnalyzers/Reconstruction/`
  (el8 release): `plugins/HDsPhiPiMu{,GenTag}Producer.cc` + `BestPhiPiMuCandFilter.cc`,
  `python/nano_phipimu_cff.py`, `test/NANO_{,DATA_}H_phipimu.py`, `condor/condor_submit.py`
  (MC), `crab/submitData.sh` (data).
  Data from 2024 on uses copies of the data path only: 2024 in `CMSSW_15_0_2`, 2025 in
  `CMSSW_15_0_10` (same `EDAnalyzers/Reconstruction/` layout, git branches of the same names;
  2025 output is on T2_BE_IIHE, `/store/user/kakang/H2DW/Analysis/NanoMVA/Data/2025/`).
- **Corrections** (friend trees, b-tag efficiency maps, normalization, signal gencount) live in
  `/afs/cern.ch/work/k/kakang/H2DW/Corrections/`. It uses this CMSSW_15_0_5 release only as the
  el9 Python stack (correctionlib/uproot), inside `cmssw-el9`:

```bash
cmssw-el9   # on an el8 node
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /afs/cern.ch/work/k/kakang/H2DW/CMSSW_15_0_5/src/ && cmsenv
```

- **`analysis/`** here: `macros/make_samples_nano.py` (merged skims -> `NanoMVA/Samples/<year>/`, `--year=2022|2023`),
  `DNN/` + `BDT/` (training/scoring, single source of truth `DNN/common.py`; run under conda
  `ds_dnn`, submit with `condor_submit.py`), and the plotting/fit macros in `analysis/macros/`
  (matplotlib + mplhep, figures via `common.fig_path`).

## Architecture

### Physics Goal
Search for H→DsW, with **Ds± → φπ±, φ → K+K−** only. The non-resonant Ds→KKπ mode
was dropped on 2026-07-16 and its code deleted; recover it from git history if ever
needed. Also studies the Ds* variant. The decay chains are:
- H(125) → Ds±(→φπ± → K+K−π±) + W∓(→ℓ∓ν, ℓ=e/μ/τ)
- H(125) → Ds*±(→Ds±γ or Ds±π0(→γγ)) + W∓(→ℓ∓ν, ℓ=e/μ/τ)

Note the final state is the same K+K−π± either way; what makes this the φπ mode is
the φ requirement — the gen filter demands the φ ancestry and the candidate loop
applies a ±30 MeV window on M(KK).

**Reco/selection is μ-only regardless of the gen-level W flavor**: the analyzer always
requires a reco tight muon with pT>26 GeV before filling the tree (see Data Flow below).
So on disk, only prompt W→μ and W→τ→μ events ever produce rows; W→e and W→τ→(e/hadronic)
pass the gen filter (and increment `nEventsGen_`/`nEventsLepton_`) but never reach `Fill()`.
This was a deliberate 2026-07-22 decision — gen truth generalized, reco untouched.

### Candidate Producer Data Flow (13_0_13 `HDsPhiPiMuProducer`, copied from the old `H_phipimu`)

Differences from the old tuplizer described below: jets come from the standard-NANO
`updatedJetsPuppiWithUserData` (no JMEcorr chain, no pT threshold in the producer loop); the
muon pre-cut is 24 GeV on the uncorrected pT (the analysis cut, corrected pT>26, is applied
offline); the post-fit φ cut is `|M(KK)−Mφ|<20 MeV` (since 2026-10-26); `BestPhiPiMuCandFilter`
keeps only the highest-Ds_pt candidate, so the nano has one row per event. GenTag variant:
`HDsPhiPiMuGenTagProducer` (background truth tags `cand_gen_*`).


1. **Gen filter** (`doTruth` only): require exactly 1H + 1Ds(*) + 1W + 1 hard-process W-daughter lepton (e/μ/τ, any flavor — `Gen_W_lep_pdgId`), then find the status-1 gen K+, K−, π with the full φ ancestry chain (`TwoBodyDecay(gp, 333, 321, -321)` etc.). Returns early if not found. DsstW additionally requires the Ds* to go via γ **or** π0(→γγ) (`Gen_Dsst_mode`: 0=γ, 1=π0), both ancestry-checked the same way. If the W-lepton is a τ, a second pass over `isDirectHardProcessTauDecayProductFinalState()` particles classifies `Gen_tau_decay_mode` (0=hadronic, 1=e, 2=μ) and — only for τ→μ — supplies the muon used below. **The tree stores no gen-level kinematics** (no Gen_H/Ds/Dsst/W/Kp/Km/pi/mu/gamma/pi0/tau 4-vectors, no PV/SV, no Gen MET, no gen dR family) — only the categorical tags (`Gen_W_lep_pdgId`, `Gen_tau_decay_mode`, `Gen_Dsst_mode`) and the match booleans below. This was a deliberate 2026-07-22 simplification; the local `reco::GenParticle` objects needed for matching still exist in `analyze()`, just aren't written out.
2. **Gen matching**: match PF candidates via `packedPFCandidateToGenAssociation` + ΔR<0.05 + Δpt/pt<0.3 (ancestry checks accept either Ds* submode). The γ (DsstW, γ-mode) is matched geometrically instead — ΔR<0.02, Δpt/pt<0.5 — because it has no association; in π0-mode the two π0 daughter photons are matched the same way, producing `Gen_pi0gamma1_match`/`Gen_pi0gamma2_match`. Muon via `muon.genParticle()`; for a τ→μ event the ancestry check uses `isDirectHardProcessTauDecayProductFinalState()` instead of the direct W→μν chain.
3. **Trigger**: require `HLT_IsoMu24_v` or `HLT_Mu50_v`. Returns early if not fired.
4. **Primary vertex**: take `offlineSlimmedPrimaryVertices.front()`.
5. **Best muon**: highest-pT tight muon with pT>26 GeV (raised from 24 on 2026-07-22 — above the `HLT_IsoMu24` turn-on so the offline selection sits on the trigger efficiency plateau).
6. **Ds candidate loop**: triple nested loop over the charged-hadron pool (`hasTrackDetails`, `trackHighPurity`, pT>1, |pdgId|=211). Per-track: K± pT>2, K+ and π opposite in charge to the muon, K− same as the muon. Pre-fit: (KKπ) pT>5, |M−MDs|<0.5; **φ pre-fit** M(KK)<Mφ+0.08 (loose, pre-vertex-fit speed cut on raw KK mass). Kinematic vertex fit via `KinematicParticleVertexFitter`. Post-fit: vertex prob>0.001, |M−MDs|<0.3, pT>7, dira>0.99, (Ds+μ) mass<125, **φ: pT(KK)>3 and M(KK)<Mφ+0.05** (upper-cut only — the KK threshold, Mφ−32 MeV, physically bounds the lower side, so no lower cut is applied). Ds/φ windows widened 2026-07-22 (post-fit Ds ±0.15→±0.3, pre-fit KKπ ±0.3→±0.5) to give the Ds-mass sideband more lever arm for an SR/CR split; the pre-fit window is intentionally wider than post-fit so it never truncates the sideband.
7. **Ds* (DsstW only)**: photon pool is |pdgId|=22, pT>0.5; (Ds*+μ) mass<125. Mass window unchanged (±0.15) — not yet revisited pending a DsstW rerun to look at its resolution.
8. **Output**: the tree is row-per-candidate (flat ntuple), not one row per event — `tree->Fill()` is called once per Ds×gamma combination (or once per Ds if no gamma passes), so an event with N candidates writes N rows. Event-level fields (gen info, PV, MET, `jet_ht`/`jet_leadpt`/`jet_maxbscore`, triggers, muon, electron/muon os/ss lepton counts) are set once before the candidate loop and repeat identically across that event's rows. `Ds_nearestjet_dR`/`bscore` and `n_b_jets_{loose,medium,tight}{,_pt20}_dR{03,04}` (b-tagged central jets excluding jets within dR03/dR04 of the Ds, added 2026-07-23) are genuinely per-candidate: recomputed inside the loop from each row's own `Ds_mtm`. `nCandidates` = number of rows passing all cuts.

### Key Constants
- GlobalTag (2022 MC): `130X_mcRun3_2022_realistic_v5`
- Ds mass: 1.96835 GeV, φ mass: 1.019460 GeV, K: 0.493677 GeV, π: 0.13957039 GeV, μ: 0.1056583755 GeV
- Input MiniAOD on XRootD: `root://maite.iihe.ac.be//store/user//kakang/Analysis/ggHtoDsW_phipi/` (DsstW: `ggHtoDsstW_phipi/`; `output_188` there is bad and is skipped in the config)
- Nano outputs: `/eos/home-k/kakang/H2DW/Analysis/NanoMVA/{MC,Data}/`; merged skims: `NanoMVA/Samples/<year>/` (since 2026-11-12: `2022/` = 2022+2022EE, all groups; `2023/` = 2023+2023BPix, data only; group/file names identical, `common.SAMPLES_DIR` = `Samples/2022`)

## Last Session (2026-12-08)

### φ/W 螺旋度角研究 → 新 stage-1 DNN `ssdata_f46_3y`（f45 + |cosθ'_K|，三年 SS data）

- 新宏 `macros/draw_phi_helicity_signal.py`（默认 = 信号 matched；`--bkg` = 本底/data 形状；`--sculpt` = |cosθ'_K| 切的 sculpting 检验；`--years=`）
  和 `macros/draw_w_helicity.py`（`--gen` = 信号 nano GenPart；默认 = reco，ν pz 用 W 质量约束）。图在 `MVA/figures/features/phi_helicity_*`、`w_helicity_*`。
- **φ 螺旋度**（K 在 φ 静止系 vs φ 在 Ds 静止系的方向）：信号符合 P→VP 的 (3/2)cos²（f_L≈0.99）；非 Ds 本底近似平。ε90 下 |cos|>0.5 保留：
  信号 0.87、W+jets 真 Ds 0.85、非共振 0.49、misID 0.52、DY 0.52、tt̄ 0.73、OS data sideband 0.55；sideband data/MC 平。
- **W 螺旋度**：信号 MC 的 gen W **不是纵向**（⟨cos²θ*⟩=0.314，SM 标量 H 应为 0.2；⟨cos⟩=+0.10），reco 上信号与 W+jets 一样 ⇒ **用户定：这条线没用，放弃**。
- **sculpting 检验**（2022+2023，单一成分内比 SR 与相邻 sideband 的通过率）：非共振 no cut |cos|>0.5 D=0.989±0.004（SR 少 1%，非堆峰），>0.7 D=1.001±0.007；
  ε90 都在 1σ 内。mode 5 no cut 时 SR 富集 9–21%（ε90 无）。结论：不在 SR 造峰。**DNN 分数本身还没做 sculpting**。
- **`DNN/common.py`**（新增，未改旧的）：`abs_cos_theta_k` + `FEATURE_SETS["f46"]`（f45 前 45 列逐位同）；`load()` 支持样本名 `"<年>/<文件>"` 读 `Samples/<年>/`；
  `TRAININGS["ssdata_f46_3y"]`：本底 = 2022/2023/2024 `Data_SS_merged` 偶数事例、每行权重 1（3.50M 行，2024 占 65%），信号仍只有 2022 MC。ssdata_f45 保留供对比。
- 训练 cluster 20760533：3.4 h，epoch 115 early stop，test AUC 0.9986（f45 0.9970，测试集本底不同不能直接比）。
- 打分 19 个 job（20784001–20784032）：`Prediction/2022|2023/` data OS+SS、W/TT/DY OS+SS；`Prediction/2024/` data OS+SS；平铺 `Prediction/Signal_merged`。
  **2025 data OS 没打：`Samples/2025/` 不存在**。zmumu CR 没打。
- **待办**：打分验收 → 与 f45 对比（ε90 下 sideband 剩余、各年奇数 SS 分数分布——信号只有 2022、可能学到年份差异）→ 对 DNN 分数重做 sculpting。
  详见 memory `project_angular_distribution_idea`。

## 上一 Session (2026-12-04)

### 2024 WtoMuNu OS 正式提交（15_0_2 condor）

- 12-03 的 condor smoke（cluster 20376784，WMu0 OS GenTag JOBID 0）**通过**：rv0、2h41m、RSS 1.5 GB；10 个文件全读、拷到 IIHE；`output_0.root` 4.28 MB、687 行；
  genEventCount 659075 = TrigReport = DAS 这 10 个文件 nevents 之和（逐位）。
- **用户逐组说"一口气交"**，OS GenTag、10 文件/job：WMu0 JOBID 1–722 → cluster 20387235（JOBID 0 用 smoke 的，不重跑）；WMu1 0–934 → 20399756；WMu2 0–968 → 20403976
  （1J/2J 没有 condor smoke）。
- 15:55 状态：0J 722 个全 rv0（exec 48 min–3.7 h，节点快慢差），EOS log 全部文件读完 + copied；1J 860/935 rv0（中位 1.3 h），已结束的全读完；2J 排队。
- **用户：验收不急**。还没做：逐 JOBID genEventCount vs DAS nevents 对账、IIHE 文件数/大小。SS（723/935/969 job）和 WtoTauNu（未移植）等用户定。
  详见 memory `project_2024_mc_production`。
