# EEG Signal Processing for Olfactory Response Analysis

A comprehensive MATLAB-based framework for analyzing EEG signals in response to olfactory stimuli, focusing on spectral analysis and phase-amplitude coupling in neurodegenerative disease research.

## Overview

This project implements advanced signal processing techniques to investigate neural responses to olfactory stimuli across different clinical populations. The analysis pipeline processes EEG data through two distinct phases: spectral decomposition and cross-frequency coupling analysis.

## Technical Architecture

### Phase 1: Spectral Analysis
- **STFT-based power analysis** across theta (4-8 Hz) and gamma (30-50 Hz) bands
- **Independent Component Analysis (ICA)** for artifact removal and source separation
- **Multi-group comparison** framework for clinical populations
- **Time-frequency decomposition** using optimized windowing parameters

### Phase 2: Cross-Frequency Coupling
- **Phase-Amplitude Coupling (PAC)** analysis using Modulation Index
- **Mean Vector Length (MVL)** computation via wavelet transforms
- **Spatial analysis** across electrode configurations
- **Statistical validation** of coupling strength

## Key Features

- **Real-time spectral analysis** with configurable frequency bands
- **Automated epoch extraction** based on event markers
- **Cross-channel spatial analysis** for connectivity mapping
- **Robust statistical framework** for group comparisons
- **Visualization suite** with polar plots and time-frequency representations

## Prerequisites

- **MATLAB R2020b** or later
- **EEGLAB toolbox** (required for data preprocessing)
- **Signal Processing Toolbox**
- **Wavelet Toolbox** (for Phase 2 analysis)

## Data Structure

```
├── phase1/
│   ├── datasets/          # Preprocessed EEG datasets (.set/.fdt)
│   └── simfiles/          # STFT analysis scripts
├── phase2/
│   ├── datasets/          # Phase 2 datasets
│   └── matlabfiles/       # PAC and MVL analysis
```

## Usage

### Phase 1: Spectral Analysis
```matlab
% Load dataset in EEGLAB
EEG = pop_loadset('HealthyControl_final_set.set');

% Run comparative analysis
run('phase1/simfiles/compare_subjects.m');

% Generate STFT visualizations
run('phase1/simfiles/STFT_odors_channels.m');
```

### Phase 2: Coupling Analysis
```matlab
% Phase-amplitude coupling
run('phase2/matlabfiles/MiAnalysis.m');

% Wavelet-based MVL analysis
run('phase2/matlabfiles/WaveletMvl.m');
```

## Signal Processing Pipeline

1. **Preprocessing**: Bandpass filtering, artifact rejection, ICA decomposition
2. **Epoching**: Event-locked segmentation around olfactory stimuli
3. **Spectral Analysis**: STFT with Hamming windowing (128 samples, 93.75% overlap)
4. **Coupling Analysis**: Hilbert transform for instantaneous phase/amplitude
5. **Statistical Testing**: Cross-group comparisons with multiple comparison correction

## Clinical Applications

- **Alzheimer's Disease** progression monitoring
- **Mild Cognitive Impairment (MCI)** early detection
- **Olfactory dysfunction** quantification
- **Biomarker development** for neurodegenerative diseases

## Performance Specifications

- **Temporal Resolution**: ~0.5 seconds (STFT analysis)
- **Frequency Resolution**: 0.5 Hz bins
- **Processing Speed**: ~2-3 minutes per dataset (typical)
- **Memory Requirements**: 4GB RAM minimum for full analysis

## Contributing

This research framework is designed for reproducible neuroscience research. Contributions should maintain compatibility with EEGLAB standards and include appropriate validation tests.

## License

Academic research use only. Commercial applications require separate licensing.

---

*Developed for advanced EEG signal processing in clinical neuroscience research.*