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

## Last Session (2026-12-02)

### 2023 MC：坏 job 两边删、全量验收；Corrections 接 2023 MC；首轮 SR（--no-recoil）完成

- **2023 MC 坏 job**：1201 原前缀重交 99 个只救回 9 个 JOBID → **用户定：剩下 52 个 JOBID 两边删、不再试**（名单 13_0_13 `condor/condor_logs/MC2023_bad_jobs_dropped_20261202.txt`）。
  全量验收（condor，一次性脚本已删）0 问题；未删样本 genEventCount = DAS 逐位，删过的保留 95.1–99.5%。
- **用户定**：JER 2023 `Summer23Prompt23_RunCv1234_JRV3_MC`、BPix `Summer23BPixPrompt23_RunD_JRV3_MC`（JME 2026-07-15 目录；各 era tag 见 memory `reference_jer_tags_per_era`）；
  W+jets 2023 截面同 2022；MC 光度 17.981 / 9.516 fb⁻¹；**2023 信号 MC 先不做**；DY jet-bin SF 用 2023 zmumu 拟合、**拟完和 2022 比较**。
- **Corrections**（branch corrections）：jme_direct 2023 → 2026-07-15 + `JER_TAG`；lum 2023 PU key；btv/效率图 builder 按 era tagger（ParT）；normalization 2023 lumi、ext1 只并 2022；
  新 `condor/condor_submit_normalization.py`。回归：2022 MC 和 2023/2023BPix/2024 data 的 friend、builder 计数、skim worker 新旧逐位相同。32 张效率图、32 个 normalization.json 已写。
- **15_0_5**：`make_samples_nano` 加 2023 MC 组（无 ext1/信号）和 `--no-recoil`（首轮用，meta 标 NO_RECOIL，merge 不许混）；`recoil_zmumu.py`/`fit_dy_jetbin_zmumu.py` 加 `--year`（2022 默认不变）。
- **首轮 SR `--correct`**（DY/W `--no-recoil`）230 job 全 rv0。第一次 230 个一次全交 → batch 节点读 EOS FUSE 大量 `OSError [Errno 5]`（文件在 lxplus 可读）→ 用户叫删；**用户："一个一个交"** → 逐组交后 0 失败。
  zmumu（OS：DY、TT、W）全 rv0 并 merge（DY/W `--no-recoil`）。condor 现在把 1 核 4 GB 自动改为 2 核 6 GB。
- **DY jet-bin SF 拟合**（`fit_dy_jetbin_zmumu.py`，新增 `--year=2022+2023` 合拟）：2022 当前 skim 重跑 0.807/0.763/1.168（common 里 0.802/0.765/1.155 是 10-21 无 JME skim 的；
  重跑覆盖了 2022 旧图）；**2023 0.820/0.820/1.236**；合拟 0.814/0.792/1.202。2023 比 2022 高（单因子 0.906 vs 0.864），只计统计 χ²=54.7/3，按拟合 χ²/ndf≈10 放大误差后约 5/3。
- 待用户定：2023 用单独值还是合拟值；2022 是否换成重跑值。之后 `common.DY_JETBIN_SF` 按 era → `recoil_zmumu.py --year=2023` → 第二轮带 map 重跑 SR+zmumu、SS zmumu → merge。
  详见 memory `project_2023_mc_downstream`。2025 OS：Muon1 2025D 又 1 个 8901 已 resubmit，其余 13 任务 100%。

### 我犯的错
1. 230 个 skim job 一次全交，没按分批规则。
2. 重交时把同名的旧 job log（AFS 缓存）当成新一轮的 I/O 错误，hold 了正常 job（已 release、已更正）；判失败要只看 scheduler log。
3. 两次等待脚本误报：只数 005 漏看 004 requeued；正则 `return value 0$` 没匹配 `(return value 0)`。

## 上一 Session (2026-12-01)

### lxplus8 停用 → el8 release 的 condor job 包 cmssw-el8；2025 OS CRAB 重交；2023 MC 99 个坏 job 重交；补 push

- **lxplus8 停用**：condor worker 早就全是 el9（以前的 nano job 就是 el9 原生跑 13_0_13）。**用户定：包 cmssw-el8** → 13_0_13 `condor/`、13_0_13 `Simulation/PAT/`、
  12_4_14 `Simulation/AODSIM/` 的 `run.sh` 拆成外层 + `run_inner.sh`（单引号会让 cmssw-el8 的内联命令出错）。nano smoke（WJ1 2023 JOBID 624，el9 worker）与原生产出
  28 行 × 2097 分支逐位相同；PAT/AODSIM **没 smoke**；`Corrections/gencount/run_gencount.sh` 没改，待定。提交在容器外（容器里没有 condor_submit）；IIHE 的 xrdfs 用 15_0_5 cmsenv 的。
- **CRAB**：el9 原生 `crab status`/`resubmit` 正常；`crab submit` 没测。2025 OS 14 个任务 43/10442 失败（8901 为主，原因未查）→ 用户让重交，6 个任务已 resubmit。2025 SS 用户说先不急。
- **2023 MC**：逐 job 扫 log，10792 个里 99 个坏（Lisbon 66、NCHC 30、其他 3）。1119 没定过"不跑"（用户："等剩下四个跑完再看"）。用户："再重交一下看看" →
  原前缀（infn）、tomorrow 全部重交，cluster 20355770-20355783（bigbird19）。再失败的：换 `cms-xrd-global.cern.ch` 前缀或两边删，待定。
- 2022/2023/2024 data 的 merged 用 ROOT 打开核对过（2023/2024 行数 = 记录）。
- 1118–19 没写 session 记录，内容：2023 TT/DY MC 提交、2024 data 完整性检查（`check_data_outputs.py`）和下游（corrections、`Samples/2024` SR+zmumu）。代码这次一起 push。
- 待做：2023 MC 验收（log + OS/SS genEventCount + DAS）与下游；2025 OS 验收（IIHE 文件数）、2025 下游；2024/2025 MC 没有；`Analysis/smoke_el8wrap/` 待用户说删。
