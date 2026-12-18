# Study design: validation of OCE acquisition protocols

This document describes how the validation study behind the manuscript in preparation (simulations matched to experiments for multimeridian MB-mode and synchronized BM-mode acquisition in wave-based OCE) is organized, and which scripts in the two repositories produce each part of it. It contains no results: the data and the numbers belong to the manuscript.

> **About SBM:** the Synchronized BM-mode protocol is a novel acquisition protocol introduced in the thesis of E. Machado Ferrer (PUCP, 2026). It has not yet been published in a peer-reviewed journal.

The work is split across two repositories:

- **[OCE_AcquisitionProtocols_Simulator](https://github.com/emftech/OCE_AcquisitionProtocols_Simulator)**: k-Wave wave fields, acquisition simulation of every protocol, and the simulation sets matched to each experiment.
- **[OCE_Experimental_Protocols](https://github.com/emftech/OCE_Experimental_Protocols)**: acquisition and processing of the experimental data on both OCT systems, and the figures that compare experiment and simulation.

## The four stages

1. **Acquisition simulator (thesis).** A known k-Wave field is sampled with the exact timing of each protocol on the A-line clock of the system being matched, so that the effect of the protocol can be isolated. The thesis formulated multimeridian MB, raster acquisition and SBM on this common basis and derived the SBM timing conditions.
2. **Multimeridian MB on the swept-source OCT.** The protocol that is easiest to implement on a phase-locked system was tested first, on a 200 kHz swept-source OCT and a silicone (Ecoflex) phantom. This stage fixed the experimental chain (field-of-view logging, a thin needle that behaves as a point source, the drive amplitude) and ended in a complete, graded MB dataset: **Study A**.
3. **SBM implementation.** SBM was implemented on the same system and its recovery verified on synthetic data recorded through the acquisition pipeline. Its experimental test needs the excitation to stay locked to the A-line clock in hardware.
4. **Move to spectral-domain OCT.** The protocols were moved to a 50 kHz spectral-domain OCT, whose excitation trigger is derived in hardware from the A-line clock and whose phase is more stable per A-line, at the cost of a four-times slower line rate: **Study B**. Every SBM parameter set was re-derived for the 20 µs clock and a new simulation set was run before the experiments.

## The two studies

| | Study A | Study B |
|---|---|---|
| System | swept-source OCT, 1300 nm, 200 kHz (T_s = 5 µs) | spectral-domain OCT, 1310 nm, 50 kHz (T_s = 20 µs) |
| Phantom | homogeneous silicone (Ecoflex 00-50 + TiO2) | gelatin in 1:1 water-glycerin with TiO2: homogeneous, and with an elliptical inclusion (soft in stiff, stiff in soft) |
| Protocols | multimeridian MB (4-32 meridians), frequency sweep | MB, point-wise raster MB, raster BM, SBM |
| Matched simulations | **set A**: non-dispersive homogeneous medium, same periods, meridians and sampling | **set B**: four gelatin-matched media with frequency-dependent speeds, MB / SBM / raster MB; **measured-medium set**: the inclusion phantoms re-simulated with the speeds and inclusion position measured on them, with the exact settings of each dataset; stiff-inclusion predictions |
| Grading | fixed rules per acquisition (accepted / usable with caveats / not usable) before any cross-experiment analysis | in-band SNR, SBM coherence test against a null distribution of neighbouring frame-DFT bins |

## Protocol definitions

| Protocol | Definition |
|---|---|
| **MB (multimeridian MB-mode)** | at each position along a meridian through the source the beam is held for M A-lines (an M-mode); positions are swept along N meridians and interpolated into an en-face map. The drive is a quasi-harmonic burst triggered once per position. |
| **Point-wise raster MB** | the same M-mode acquisition per position, but on a Cartesian raster grid instead of meridians. |
| **Raster BM** | a continuous raster B-scan with a free-running (unsynchronized) drive. Each A-line is acquired at an unknown excitation phase while the beam moves, so the measured wave is Doppler-shifted by the scan (apparent wavenumber k ± ω/v_scan) and must be referenced per A-line. |
| **SBM (synchronized BM-mode)** | a raster BM scan whose excitation period is an integer number of A-lines (T_exc = P·T_s) and whose trigger is derived from the A-line clock, repeated over N_F frames; the acquisition phase of every sample is known, and the wave is recovered in equivalent time from frame-DFT bin N_P. |

## Processing settings shared by simulations and experiments

- **Estimators:** 1D phase gradient along meridians (MB), 2D phase gradient (PG) and TV-regularized 2D PG (PG-TV), with and without an outward directional filter.
- **2D PG kernel:** 11 px on the common 100 x 100 output grid of the 12 x 12 mm field of view (1.3 mm); fit acceptance R² ≥ 0.7.
- **TV weight rule:** μ = 0.1 · median(k) of the unregularized wavenumber map.
- **Near field:** samples within 1.5 mm of the source are discarded.
- **Background ROI:** an annulus 1.5-5 mm from the source, outside 1.3 times the inclusion ellipse; inclusion ROI inside the ellipse. Metrics: accuracy error E_a, precision error E_p, contrast and CNR.
- **Display convention:** x to the right, y downward (medium-builder convention), so an inclusion at (+2, +2) mm appears below and to the right of the source. Measured maps are expressed relative to the fitted needle position and rotated 180° to match this convention (no mirroring).
- **Data paths:** every study script resolves its inputs through `jbo_paths.m` (environment variables or placeholders); no data are included in the repositories.

## Scripts and the manuscript items they produce

### This repository (OCE_AcquisitionProtocols_Simulator)

| Script | Purpose | Manuscript item |
|---|---|---|
| `Sampling_Acq_Sim_*_v4_*.mlx`, `Codes/` | thesis simulator: wave propagation, acquisition vectors, sampling, SBM recovery, estimators, metrics | simulator description, pipeline figure |
| `Batch_Simulations/AcqSim_Config.m`, `Run_AcqSim_Batch.m`, `Analyze_AcqSim_Batch.m` | **set A**: simulations matched to Study A (5 µs clock, periods, meridian counts and sampling of every experimental group) | Study A experiment-vs-simulation comparison |
| `Batch_Simulations/AcqSim_Config_SDOCT_Closeout.m`, `Run_AcqSim_SDOCT_Closeout.m`, `run_sdoct_*.sh`, `Analyze_SDOCT_Closeout.m` | **set B**: four gelatin-matched media (two cylinders, soft and stiff inclusion) on the 20 µs clock, MB / SBM / raster MB | homogeneous and inclusion simulation results, density and frequency figures |
| `Batch_Simulations/AcqSim_BM_SingleRun.m` | point-wise raster MB acquisition simulation | raster MB results |
| `Batch_Simulations/Run_AcqSim_Raster_30_11_2026.m`, `run_raster_30_11_2026.sh` | **measured-medium set**: inclusion phantoms re-simulated with measured speeds, inclusion position and the exact settings of each dataset | measured-vs-simulated inclusion figure and table |
| `Batch_Simulations/Sim_RasterBM_30_11_2026.m`, `Sim_RasterBM_Measured_30_11_2026.m` | raster BM synthesized from the simulated fields with a free-running drive, physical A-line timing and measured noise; moving-beam (Doppler) test | raster BM table, Discussion on why synchronization is needed |
| `Batch_Simulations/Run_AcqSim_StiffInclusion_17_12_2026.m`, `run_stiff_inclusion_17_12_2026.sh` | stiff-inclusion runs with the measured settings | stiff-inclusion prediction table |
| `Batch_Simulations/Test_SBM_RecoveryOffsets.m`, `Codes/Recovery_fromSampledFrames_SBM_Linear.m` | check of the SBM recovery indexing | SBM recovery-error result |
| `Batch_Simulations/Compare_NeedleSets_SimVsExp.m` | needle-size bias against the early experiments | experimental-chain stage |
| `JBO_Study/Recompute_SimSBM_Kernel.m`, `Recompute_SimMB1D_Region.m` | re-estimation of every simulation with the 1.3 mm kernel and the 1.5-5 mm background region | simulation tables (set B) |
| `JBO_Study/Analyze_SimMeasured_30_11_2026.m` | metrics of the measured-medium set | measured-medium table |
| `JBO_Study/Estimate_StiffInclusion_Sims.m` | metrics of the stiff-inclusion runs | stiff-inclusion prediction table |
| `JBO_Study/Figures_SimSBM_SoftInclusion_vs_Frequency.m`, `Make_Fig_SimMaps_1p3mm.m` | simulated speed maps at 1.3 mm (homogeneous, density, inclusion, soft inclusion vs frequency) | simulated map figures |
| `JBO_Study/check_params.py` | consistency check of the SBM timing parameters (T_exc = P·T_s, N_P·P = N_F·N_φ, frame-DFT bin) | SBM parameter table |
| `View_SDOCT_Closeout_Simulations.m` | interactive viewer of set B | - |

The experimental scripts are listed in [docs/STUDY_DESIGN.md of OCE_Experimental_Protocols](https://github.com/emftech/OCE_Experimental_Protocols/blob/main/docs/STUDY_DESIGN.md).
