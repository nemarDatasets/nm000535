"""Convert Zenodo 7294929 ("Data and scripts pertaining to 'Human hippocampal responses to
network intracranial stimulation vary with theta phase'") -> iEEG-BIDS. Source: files/subj1..8.mat (MAT v7.3 struct `data`:
eeg_raw{ch} continuous per-channel vectors, labels{ch}, stim (trace of the stimulated contact, label stim_label), stimidx (sample
indices of stimulation pulses), restperiod{} ([start stop] samples), hcchans / controlchans / controllabels (channels the authors
analysed), *_bipref (their bipolar partners), refidx (channels of the global-average reference)). Sampling rate 1000 Hz from the
release code (indiv_preproc.m: sr=1000). Writes continuous BrainVision float32 (values unchanged), events from stimidx/restperiod.
Usage: python convert_zenodo7294929.py"""
import glob, json, os, re, sys, zipfile
import numpy as np, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cv3_common import *  # noqa

SID = "src-literature-186"; REC = "7294929"
SRC, OUT, REP = paths(SID); fresh(OUT)
F = os.path.join(SRC, "files")
SR = 1000.0
zm = zenodo_meta(REC)
dump(os.path.join(REP, "zenodo_record.json"), zm.get("raw", zm))
report = {"sid": SID, "zenodo": {k: v for k, v in zm.items() if k != "raw"}, "recordings": []}


def isempty(o):
    return "MATLAB_empty" in o.attrs


def cellstrs(f, o):
    """cell of strings (possibly empty) -> list[str]"""
    if isempty(o):
        return []
    a = np.asarray(o[()]).ravel()
    out = []
    for r in a:
        x = f[r]
        if isinstance(x, h5py.Dataset) and x.attrs.get("MATLAB_class", b"") == b"cell":
            out.append(cellstrs(f, x))
        elif isinstance(x, h5py.Dataset) and isempty(x):
            out.append("")
        else:
            out.append(h5str(f, x))
    return out


def cellnums(f, o):
    if isempty(o):
        return []
    return [np.asarray(f[r][()]).ravel() for r in np.asarray(o[()]).ravel()]


subs = sorted(glob.glob(os.path.join(F, "subj*.mat")), key=lambda p: int(re.findall(r"\d+", os.path.basename(p))[0]))
rows_part = []
for p in subs:
    n = int(re.findall(r"\d+", os.path.basename(p))[0]); sub = f"sub-{n:02d}"; stem = f"{sub}_task-stim"
    D = os.path.join(OUT, sub, "ieeg")
    with h5py.File(p, "r") as f:
        d = f["data"]
        labels = cellstrs(f, d["labels"])
        hc = [x for x in cellstrs(f, d["hcchans"]) if x]; hcb = cellstrs(f, d["hcchans_bipref"])
        cl = cellstrs(f, d["controllabels"]); cc = cellstrs(f, d["controlchans"]); ccb = cellstrs(f, d["controlchans_bipref"])
        refidx = np.asarray(d["refidx"][()]).ravel().astype(int).tolist()
        rest = cellnums(f, d["restperiod"])
        stimidx = np.asarray(d["stimidx"][()]).ravel()
        stim_label = h5str(f, d["stim_label"]); stim_bipref = h5str(f, d["stim_bipref"])
        refs = np.asarray(d["eeg_raw"][()]).ravel()
        assert len(refs) == len(labels), (len(refs), len(labels))
        lens = [int(np.prod(f[r].shape)) for r in refs]
        stim = np.asarray(d["stim"][()]).ravel()
        N = max(lens + [stim.size])
        assert len(set(lens + [stim.size])) == 1, ("length mismatch", sorted(set(lens)), stim.size)
        # empty or duplicated release labels -> unique names (original label kept in the channel description)
        orig = list(labels); seen = {}; names = []
        for i, l in enumerate(orig):
            nm = l.strip() or f"unlabelled{i + 1}"
            if nm in seen:
                seen[nm] += 1; nm = f"{nm}_dup{seen[nm]}"
            else:
                seen[nm] = 0
            names.append(nm)
        renamed = {names[i]: orig[i] for i in range(len(orig)) if names[i] != orig[i]}
        if renamed:
            report.setdefault("renamed_channels", {})[sub] = renamed
        labels_u = list(names)
        add_stim = stim_label not in labels
        if add_stim:
            names.append(stim_label)
        X = np.empty((N, len(names)), dtype=np.float32)
        maxerr = 0.0
        for i, r in enumerate(refs):
            v = np.asarray(f[r][()], dtype=np.float64).ravel()
            X[:, i] = v
            maxerr = max(maxerr, float(np.nanmax(np.abs(X[:, i].astype(np.float64) - v))) if v.size else 0.0)
        if add_stim:
            X[:, -1] = stim
        else:
            report.setdefault("stim_trace_equal_to_channel", {})[sub] = bool(np.allclose(X[:, labels.index(stim_label)], stim, equal_nan=True))
    # channel annotations from the authors' analysis lists
    role = {}
    for j, c in enumerate(hc):
        role[c] = f"hippocampal channel analysed by the authors (data.hcchans); their bipolar partner {hcb[j] if j < len(hcb) else 'n/a'}"
    for k, lab in enumerate(cl):
        lst = cc[k] if k < len(cc) and isinstance(cc[k], list) else []
        bl = ccb[k] if k < len(ccb) and isinstance(ccb[k], list) else []
        for j, c in enumerate(lst):
            if c:
                role[c] = f"control-region channel ({lab}) analysed by the authors (data.controlchans); their bipolar partner {bl[j] if j < len(bl) else 'n/a'}"
    refset = {labels[i - 1] for i in refidx if 1 <= i <= len(labels)}
    ch_extra = []
    types = []
    for c in names:
        m = re.match(r"^([A-Za-z]+)", c)
        if add_stim and c == stim_label and c == names[-1]:
            types.append("MISC")
            ch_extra.append({"group": m.group(1) if m else "n/a", "reference": c.split("-", 1)[1] if "-" in c else "n/a",
                             "description": f"trace of the stimulated contact (release field data.stim, label data.stim_label; the authors re-reference it to {stim_bipref}); contains the stimulation artefact"})
            continue
        types.append("SEEG")
        desc = role.get(c, "intracranial contact (release label kept)")
        if c in renamed:
            desc = f"release label {renamed[c]!r} (empty or duplicated in data.labels; renamed here to keep channel names unique)"
        if c in refset:
            desc += "; member of the authors' global-average reference set (data.refidx)"
        ch_extra.append({"group": m.group(1) if m else "n/a", "reference": c.split("-", 1)[1] if "-" in c else "n/a", "description": desc})
    marks = [("Stimulus", "stimulation", int(s) - 1, 1) for s in stimidx]
    ev = [[round((int(s) - 1) / SR, 6), 0, int(s) - 1, "stimulation", "n/a"] for s in stimidx]
    for k, rp in enumerate(rest):
        if rp.size >= 2:
            s0, s1 = int(rp[0]), int(rp[1])
            ev.append([round((s0 - 1) / SR, 6), round((s1 - s0) / SR, 6), s0 - 1, "rest_period", k + 1])
    ev.sort(key=lambda r: r[0])
    sidecar = {"TaskName": "stim",
               "TaskDescription": "Intracranial single-pulse stimulation of a network-targeted contact while recording from hippocampus and other contacts; stimulation-free rest periods marked by the authors (data.restperiod). See the article and Zenodo record.",
               "Instructions": "n/a", "PowerLineFrequency": 60, "SoftwareFilters": "n/a", "HardwareFilters": "n/a", "Manufacturer": "n/a",
               "iEEGReference": "Channel labels carry the recording reference as released (e.g. 'C10-REF1' = contact C10 referenced to REF1); values as released in data.eeg_raw (the authors re-reference to a global average or bipolar montage only in their analysis code)",
               "iEEGPlacementScheme": "Clinical intracranial electrodes for epilepsy monitoring; hippocampal and control-region (amygdala / prefrontal) channels as listed by the authors",
               "ElectricalStimulation": True,
               "ElectricalStimulationParameters": f"Stimulated contact {stim_label} (bipolar partner {stim_bipref}) per data.stim_label / data.stim_bipref; {len(stimidx)} pulses (data.stimidx). Pulse parameters: see the article."}
    r = write_run(D, stem, X, SR, names, ["uV"] * len(names), types, sidecar, ch_extra=ch_extra, markers=marks,
                  comment=f"convert_zenodo7294929.py: {os.path.basename(p)} data.eeg_raw (+ data.stim) as float32")
    wtsv(os.path.join(D, stem + "_events.tsv"), ["onset", "duration", "sample", "trial_type", "rest_period_index"], ev)
    wjson(os.path.join(D, stem + "_events.json"), {"trial_type": {"Levels": {"stimulation": "stimulation pulse (data.stimidx, 1-based sample in the release)", "rest_period": "stimulation-free rest period chosen by the authors (data.restperiod [start stop])"}},
                                                     "sample": {"Description": "0-based sample (release index - 1)"}, "rest_period_index": {"Description": "index into data.restperiod"}})
    r.update(sub=sub, file=os.path.basename(p), n_stim=int(stimidx.size), n_rest=len(rest), n_hc=len(hc), control=cl, stim_label=stim_label, stim_added=add_stim, float32_err_check=maxerr,
             value_range=[float(np.nanmin(X[:, :len(labels)])), float(np.nanmax(X[:, :len(labels)]))], renamed=renamed)
    report["recordings"].append(r)
    rows_part.append([sub, "n/a", "n/a", os.path.basename(p)])
    wtsv(os.path.join(OUT, sub, f"{sub}_scans.tsv"), ["filename", "acq_time"], [[f"ieeg/{stem}_ieeg.vhdr", "n/a"]])
    print(stem, json.dumps(r, default=str)[:600], flush=True)
    del X

add_electrodes_na(OUT, "The release has no electrode coordinates or imaging; x, y, z = n/a. group = label prefix (electrode shaft).", spatial_ref="n/a (no electrode coordinates or images are released)",
                  group_fn=lambda n: (re.match(r"^([A-Za-z]+)", n).group(1) if re.match(r"^([A-Za-z]+)", n) else "n/a"))
wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "age", "sex", "source_file"], rows_part)
wjson(os.path.join(OUT, "participants.json"), {"age": {"Description": "not in the release"}, "sex": {"Description": "not in the release"},
                                               "source_file": {"Description": "release file (subjN.mat; N = participant number)"}})
# sourcedata: release files (MAT text-header dates -> day 01); subject_data.zip only if it is not just a copy of the subj*.mat
zinfo = []
try:
    with zipfile.ZipFile(os.path.join(F, "subject_data.zip")) as z:
        zinfo = [(i.filename, i.file_size) for i in z.infolist()]
except Exception as e:
    zinfo = [("error", repr(e))]
report["subject_data_zip_members"] = zinfo
ssize = {os.path.basename(p): os.path.getsize(p) for p in subs}
dup = all((os.path.basename(n) in ssize and ssize[os.path.basename(n)] == s) or n.endswith("/") for n, s in zinfo if n != "error") and zinfo and zinfo[0][0] != "error"
report["subject_data_zip_duplicate_of_subj_mats"] = bool(dup)
sd = [(p, os.path.relpath(p, F)) for p in sorted(glob.glob(os.path.join(F, "*"))) if os.path.isfile(p) and not (dup and p.endswith("subject_data.zip"))]
for z in ("bosc.zip", "utilities.zip", "CircStat2012a.zip"):
    pass
copy_sourcedata(sd, os.path.join(OUT, "sourcedata", f"zenodo-{REC}"), scrub=True)
copy_code(OUT, [__file__])
lic = "CC-BY-1.0"
authors = zm.get("authors") or ["n/a"]
title = zm.get("title") or "Data and scripts pertaining to 'Human hippocampal responses to network intracranial stimulation vary with theta phase'"
doi = zm.get("doi") or f"10.5281/zenodo.{REC}"
Rr = report["recordings"]; hrs = sum(x["duration_s"] for x in Rr) / 3600
finalize_common(OUT,
    name="Hippocampal responses to network-targeted intracranial stimulation (Zenodo 7294929)",
    dtype="raw", license_=lic, authors=authors,
    refs=[f"https://doi.org/{doi}", f"https://zenodo.org/records/{REC}"] + [x for x in zm.get("related", []) if x],
    howto=f"Cite the Zenodo dataset doi:{doi} ({', '.join(authors)}) and the associated article.",
    keywords=["intracranial EEG", "hippocampus", "electrical stimulation", "theta phase", "evoked potentials"],
    source=[{"DOI": f"doi:{doi}", "URL": f"https://zenodo.org/records/{REC}", "Version": f"Zenodo version {zm.get('version') or 'n/a'} ({zm.get('publication_date') or 'n/a'})"}],
    generated_by=[{"Name": "convert_zenodo7294929.py", "Description": "Per-channel continuous vectors (data.eeg_raw) and the stimulated-contact trace (data.stim) written as BrainVision float32; stimulation pulses and rest periods as events. Code in code/. The unpacked Zenodo release data and analysis code are preserved under sourcedata/zenodo-7294929/."}],
    ethics=["Approved by the Northwestern University Institutional Review Board; all subjects provided written informed consent (associated article doi:10.1101/2022.02.28.482345)."],
    readme=f"""# Hippocampal responses to network-targeted intracranial stimulation (Zenodo {REC})

Continuous intracranial EEG of {len(Rr)} patients ({hrs:.2f} h) released on Zenodo by {', '.join(authors)} as
"{title}" (doi:{doi}, licence {lic}), together with the MATLAB analysis code of the article
"Human hippocampal responses to network intracranial stimulation vary with theta phase".

## Content
- `sub-NN/ieeg/sub-NN_task-stim_ieeg.*`: the release's `subjN.mat` (`data.eeg_raw`, one vector per channel) written
  unchanged as BrainVision float32 (max float64->float32 rounding error in code/conversion_report.json). Sampling rate 1000 Hz
  is taken from the release code (`indiv_preproc.m`: `sr=1000`); the .mat files do not store it. Unit: microvolts assumed
  (the release does not state it; the authors' artefact threshold of +-400 in `indiv_preproc.m` is consistent with uV).
- Channel labels as released (`<contact>-<reference>`, e.g. `C10-REF1`). Channel type SEEG is assumed (the release does not state the
  electrode type; the analysed channels are hippocampal and amygdala contacts). `channels.tsv` description marks the
  hippocampal and control-region channels the authors analysed (`data.hcchans`, `data.controlchans` with
  `data.controllabels`), their bipolar partners, and the global-average reference set (`data.refidx`).
- Empty or duplicated labels in `data.labels` (if any) are renamed `unlabelledN` / `<label>_dupN` (list in code/conversion_report.json,
  key renamed_channels; original label in the channel description).
- The trace of the stimulated contact (`data.stim`, label `data.stim_label`) is added as a MISC channel when that label is not
  among the recorded channels.
- `events.tsv`: `stimulation` = every pulse in `data.stimidx` (release indices are 1-based; `sample` here is 0-based);
  `rest_period` = the authors' stimulation-free periods (`data.restperiod`).
- No electrode coordinates, imaging, age or sex are in the release (`electrodes.tsv` x/y/z = n/a).
- `sourcedata/zenodo-{REC}/`: the release files (data and code) with MAT text-header creation dates reduced to day 01
  (manifest with sha-256 before/after); `subject_data.zip` is {'omitted because it only re-packs the subjN.mat files (member list in code/conversion_report.json)' if dup else 'included as released'}.

## Provenance
This BIDS conversion preserves the released signals and analysis materials; see `code/convert_zenodo7294929.py`.
""",
    changes_note="BIDS repackaging of Zenodo record 7294929 for NEMAR.")
open(os.path.join(OUT, ".bidsignore"), "w").write("code/\nsourcedata/\n")
dump(os.path.join(OUT, "code", "conversion_report.json"), report)
dump(os.path.join(REP, "conversion_report.json"), report)
print(json.dumps({"recordings": len(Rr), "hours": hrs, "rt": [x["roundtrip_ok"] for x in Rr], "licence": lic, "authors": authors}, indent=1, default=str))
assert all(x["roundtrip_ok"] for x in Rr)
print("CONVERT_DONE")
