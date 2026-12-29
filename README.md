[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000535-blue)](https://doi.org/10.82901/nemar.nm000535)

# Data and scripts pertaining to "Human hippocampal responses to network intracranial stimulation vary with theta phase"

This is a derivative dataset: continuous intracranial EEG from 8 participants, downsampled by the original authors to 1000 Hz from an acquisition rate of 20 or 32 kHz, released with the MATLAB analysis code for “Human hippocampal responses to network intracranial stimulation vary with theta phase” by Sarah M Lurie, James E Kragel, Stephan U Schuele, and Joel L Voss. The source record is on Zenodo (zenodo:7294929), doi:10.5281/zenodo.7294929. This deposit is licensed CC-BY-1.0 (CC BY 1.0).

## Content

- `sub-NN/ieeg/sub-NN_task-stim_ieeg.*` contains each released `subjN.mat` continuous signal as BrainVision float32, with stimulation and rest-period events. Sampling rate is 1000 Hz; the release does not state the unit, so microvolts are assumed (consistent with the artefact threshold in the authors' code and the 5000 μV input range given in the article).
- According to the article, recordings used a Neuralynx ATLAS system with a scalp electrode reference and ground, and stimulation was a constant-current symmetric biphasic square wave (5 mA, 0.6 ms). Participants had no task and were free to rest.
- The signals are the release field `data.eeg_raw`, before the common-average or bipolar re-referencing that the authors apply in their analysis code.
- The stimulated contact is included as an ordinary channel. The separate release trace `data.stim` is not written; it matches that channel for every participant except `sub-07`.
- Channel labels and channel types are documented in each `channels.tsv`; electrode coordinates are unavailable and represented as `n/a` in `electrodes.tsv`.
- The Zenodo files contain no age or sex values.

## Verified inventory

There are 8 participants (`sub-01` through `sub-08`), 0 sessions, and 8 continuous BrainVision iEEG recordings (`task-stim`) totaling 5.87 h at 1000 Hz.

Every per-recording channel count was verified on disk:

- `sub-01`: 131 channels (109 SEEG, 21 EEG, 1 TRIG).
- `sub-02`: 67 SEEG channels.
- `sub-03`: 164 SEEG channels.
- `sub-04`: 121 SEEG channels.
- `sub-05`: 122 SEEG channels.
- `sub-06`: 119 SEEG channels.
- `sub-07`: 49 channels in `channels.tsv` (39 SEEG, 9 MISC, 1 REF3); 48 typed channels in `*_ieeg.json`.
- `sub-08`: 64 channels in `channels.tsv` (26 SEEG, 37 MISC, 1 REF1); 63 typed channels in `*_ieeg.json`.

## Scope: what is and is not included

- Converted: the continuous signals, stimulation pulses and rest periods of all 8 released participant files.
- Not included here, but available in the Zenodo record: the original MATLAB files, the aggregated analysis sample (`alldata_analysissample.mat`) and the authors' MATLAB analysis code. The original source files were removed from this NEMAR copy on 2026-12-25; no recording, channel or event file changed.
- `code/` holds the conversion scripts and report, which describe the original conversion and refer to release files that are not in this copy.

## Directory layout

```text
dataset_description.json
participants.tsv
participants.json
CHANGES
README
code/
  convert_zenodo7294929.py
  cv3_common.py
  o5c_A1_common.py
  b3w3_common.py
  b3w10_common.py
  conversion_report.json
derivatives/neuralreport/
  report.html, summary.json, README.md, dataset_description.json
sub-01/ ... sub-08/
  sub-NN_scans.tsv
  ieeg/*_task-stim_*.{eeg,vhdr,vmrk,json,tsv}
  ieeg/*_space-Other_*.{json,tsv}
```

## Source

Zenodo record https://zenodo.org/records/7294929 (doi:10.5281/zenodo.7294929, version 2.0, 2022-03-02).

Please cite the Zenodo dataset and the associated article: preprint doi:10.1101/2022.02.28.482345, published in eLife (https://doi.org/10.7554/eLife.78395).

## Ethics

The published article (Lurie et al. 2022, eLife, doi:10.7554/eLife.78395) states:

> Study protocols were approved by the Northwestern University Institutional Review Board (STU00210599).

It also reports that all subjects provided written informed consent prior to participation.

## License

CC-BY-1.0 (Creative Commons Attribution 1.0 Generic), as in the Zenodo record.
