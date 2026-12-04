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

## Last Session (2026-12-04)

### 2024 WtoMuNu OS 正式提交（15_0_2 condor）

- 12-03 的 condor smoke（cluster 20376784，WMu0 OS GenTag JOBID 0）**通过**：rv0、2h41m、RSS 1.5 GB；10 个文件全读、拷到 IIHE；`output_0.root` 4.28 MB、687 行；
  genEventCount 659075 = TrigReport = DAS 这 10 个文件 nevents 之和（逐位）。
- **用户逐组说"一口气交"**，OS GenTag、10 文件/job：WMu0 JOBID 1–722 → cluster 20387235（JOBID 0 用 smoke 的，不重跑）；WMu1 0–934 → 20399756；WMu2 0–968 → 20403976
  （1J/2J 没有 condor smoke）。
- 15:55 状态：0J 722 个全 rv0（exec 48 min–3.7 h，节点快慢差），EOS log 全部文件读完 + copied；1J 860/935 rv0（中位 1.3 h），已结束的全读完；2J 排队。
- **用户：验收不急**。还没做：逐 JOBID genEventCount vs DAS nevents 对账、IIHE 文件数/大小。SS（723/935/969 job）和 WtoTauNu（未移植）等用户定。
  详见 memory `project_2024_mc_production`。

## 上一 Session (2026-12-03)

### DY jet-bin SF 按年；recoil map 重推 + 逐组重跑；按年打分；三年/两年合并画图；角分布想法

- **2023 data 每 fb⁻¹ 比 2022 高约 30%（11-12 发现）**：zmumu CR（Z 窗 + φ20）里 MC 也高——data 2103→2830/fb（×1.345），MC（DY+TT+W）2431→3128/fb（×1.286）。
  两年截面相同 → 2023 的 ε×A 本身高约 29%，MC 描述了；剩下约 5%（主要 2023BPix，data/MC 0.941，其余 0.86–0.89）就是 DY 单因子 0.864 vs 0.906。ε 为何变高未查；SR 等第二轮 merge 再比。
- **用户定**：DY SF 每年用本年单独拟合、且用最新的（"那肯定用最新的"）——2022 = 12-02 当前 skim 重拟 0.807/0.763/1.168（不是 10-21 无 JME skim 的 0.802/0.765/1.155），
  2023 = 0.820/0.820/1.236；不用合拟。A/B 两组 2022 值拟合脚本完全相同，只差样本版本（11-04 corrections 重跑、zmumu 第二 μ tight iso、JME 链）。
- `common.DY_JETBIN_SF` 改为按 era id（1,2→2022；3,4→2023），`dy_jetbin_sf` 要 `era` 列、缺列或未知 (era, jet_bin) 报错；8 个调用文件在 `jet_bin` 旁加 `era`。
  真实文件测试每 (era, jet_bin) 值正确、三种错误都报错。**`check_mu_tkiso_eff.py:165`（未 commit）用 `DY_JETBIN_SF[jb]`，现在坏了，没动**。
- 2022 recoil map 是按旧 SF 推的 → 用户同意重推 + 重跑。`recoil_zmumu.py` 加 `--new-map`：旧 `recoil_<era>.npz` 须先改名（存在就拒绝），只跳过 skim MET 对 map 的检查；
  2022 skim 重跑后再不带 `--new-map` 跑一次，须复现 map 并通过检查。f45 用 raw MET，2022 recoil 变化不改 DNN 输入。
- **recoil map**：2023/2023BPix 新推；2022/2022EE 旧 map 改名 `.oldSF_20261112`，`--new-map` 重推。2023 SR 全部 merged（DY/DY_SS/W/W_SS 带新 map）；
  zmumu 带新 map 已 merge：2023 DY/W、2022 DY/W（Signal 已交）。**还差**：2023 DY_SS/W_SS/TT_SS zmumu；2022 DY/DY_SS/W/W_SS/Signal 的 SR、2022 SS zmumu
  → merge → `recoil_zmumu.py --year=2022`（不带 `--new-map`）复推须逐位相同 → 2022 MC 重新打分。一次一个组。
- **按年打分**：DNN/BDT 的 `predict.py` + `condor_submit.py` 加 `--year Y`（写 `Prediction/<Y>/`；不带 = 旧的平铺 2022 Prediction/）。ssdata_f45 已打：
  2022/2023/2024 data OS+SS、2022/2023 W/TT/DY（SR）、2022/2023 zmumu（Data_OS/DY/TT/W，2022 加 Signal）；resdy：三年 Data_OS、两年 W/TT/DY。2025 下周再说。
- **画图**：`draw_stage1_mass_by_score_cut.py` 加 `--stack-years=`（只 data，各年叠加）和 `--years=`（各年 Prediction 拼接做 MC vs data），都能配 `--key2`
  （WP 阈值仍用平铺 2022 Signal）；`draw_cr_zmumu.py` 加 `--years=`（可配 `--eff`，不配 `--key2`）。
  结果：OS sideband 三年合计 s1 ε90 54,995 → +WP2 90/70/50 40,541/23,224/12,052（2023 每 fb 高约 20%）。2022+2023 MC vs data：s1 only 高端 MC 偏高（ε50 0.76），
  + stage-2 后三窗 data/MC 都在 0.93–1.08。zmumu 2022+2023：no cut k_DY 1.0005±0.0033；ε90 Z 窗 data 989/MC 965，Ds SR data 262/MC 245（真 Ds 137），
  简单相减真 Ds data/MC ≈1.13±0.12。用户觉得本底剩太多（Run 3 光度还要 ×5）。**用户定：r12 RooFit 重拟等 2024 MC 出来**。
- **用户提出角分布（H 标量 ⇒ W 纵向，μ 在 W 静止系 sin²θ*；φ 纵向 cos²θ_K）压 W+jets，待测**。现有特征里没有。隐患（未验证）：信号 fragment 里 H→W Ds 走
  Pythia `addChannel ... 103`，W 可能按各向同性衰变 ⇒ 信号 MC 没有 sin²θ*、接受度有偏。第一步先在信号 nano GenPart 上看 gen 级 cosθ*（等用户点头）。
  详见 memory `project_angular_distribution_idea`。

### 2024 MC：W+jets 按味道拆；WtoMuNu 生产移植到 15_0_2 + smoke（另一 session）

- 2024（RunIII2024Summer24MiniAODv6）DY/W 按轻子味道拆。**用户定**：W 用 `WtoMuNu-2Jets_Bin-{0,1,2}J` + `WtoTauNu-…`（XSDB 给的是 ℓν 截面 → 每个味道 ×1/3，
  每个 (味道, bin) 各自的 sumw 分母），**先做 WtoMuNu**；DY 暂缓；ttbar 同名（截面同 2022）。GT **`150X_mcRun3_2024_realistic_v4`**；**以后 MC 输入一律 `cms-xrd-global.cern.ch`**；
  输出放 T2_BE_IIHE（`/store/user/kakang/H2DW/Analysis/NanoMVA/MC/2024/WtoMuNu2Jets_<bin>_H_phipimu_GenTag[_SS]/`，剩好几 TB），log 在 EOS。
- 15_0_2 `97aceb5`（已 push）：从 13_0_13 拷 GenTag/NTrueInt producer、MC pset、condor 三件套；GenTag 的 tightId → jetid.json（同 data producer），cff 加 lazyEval；
  cmsRun 写本地 scratch → 容器内 release 的 xrdcp 到 IIHE。DAS dump `condor/das/WMu{0,1,2}_2024.txt` 冻结（7229/9349/9686 = DAS）。
- 本地 smoke 通过：GenTag vs nominal 同行、共有分支逐位同（官方 HTXS_* 未初始化除外）；下游要的 MC 分支都在；nano v15 改名同 2024 data。每个输出文件固定 ~2.2 MB。
- **condor smoke cluster 20376784（lxplus983，WMu0 JOBID 0）session 结束时在跑，结果未查**：查 IIHE 输出、genEventCount、EOS log、实测时间/大小。
  **正式提交等用户确定**。详见 memory `project_2024_mc_production`。
