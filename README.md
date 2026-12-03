# Analysis code and derived tables for "Range filters in a global camera-trap classifier suppress the names of alien species"

Hironori Takimoto (Department of Information and Communication Engineering, Okayama Prefectural University, Soja, Japan)
and Sulfayanti F. Situju (Universitas Sulawesi Barat, Majene, Indonesia)

This archive holds the analysis code and the derived tables of the paper. It contains no camera-trap images.
The images and their annotations are public and are cited in `LICENSE-DATA.md`.

## Software and versions used in the paper

- SpeciesNet model 4.0.3a, run with the `speciesnet` Python package 5.0.6 and the geofence distributed with that
  model (release of 9 June 2026; repository commit 21488b54ee), all thresholds at their default values
- MegaDetector version 5a
- GRIIS Country Compendium version 1.0; GBIF backbone taxonomy, accessed 9 November 2026
- Seven versions of the geofence file from the history of the cameratrapai repository (30 August 2025 to
  15 November 2026; commits and checksums in `audit/inputs/geofence/VERSIONS.csv`)

The scripts that reproduce results from the files of this archive need Python 3.8 or later and numpy
(`reproduce_audit.py` needs only the standard library; the scripts in `figures/` also need matplotlib).
They were run for this archive with Python 3.10.21 and numpy 2.2.6 (figures: Python 3.13.12, matplotlib 3.10.9) on
Windows 11. No GPU is needed.

## Quick start

```
python reproduce_audit.py          # global audit: rebuilds it from audit/inputs/ and checks the values of the paper
python reproduce_image_eval.py     # image evaluation: recomputes all values from the sequence-level tables (about 1 min)
python figures/make_fig_design_v4.py  # Fig. 1 (schematic, no data; written to figures/out/)
python figures/make_figs_v4.py        # Figs. 2, 3 and 4 (add "ja" for Japanese lettering)
```

Both `reproduce_*.py` scripts print a table "manuscript value | recomputed value | match", exit with status 0 only if
everything matches, and write their log to `logs/`. The logs of the runs made when the archive was assembled are in
`logs/reproduce_audit_log.txt` and `logs/reproduce_image_eval_log.txt`.

## Contents

| Folder | Contents |
|---|---|
| `audit/` | Global audit of GRIIS alien mammals and birds against the geofence (Methods 2.2, Results 3.1, Online Resource 1 "Geofence versions" and "Higher-taxon labels", Online Resource 2) |
| `image_eval/` | Main analysis of the four camera-trap datasets, from sequence-level derived tables (Methods 2.3-2.7, Results 3.2-3.4, Tables 1 and 2, Figs. 3 and 4, Online Resource 1) |
| `second_implementation/` | The separately written second implementation of the main analysis and its output; an independent rebuild of the audit |
| `sequential/` | Exploratory sequential evaluation (Online Resource 1, "Sequential evaluation"): scripts, results, independent check |
| `figures/` | Scripts and input files of Figs. 1 to 4. `make_fig_design_v4.py` and `make_figs_v4.py` draw the figures of the paper at its text width (131 mm). `make_figs.py`, `make_fig_design.py` and `make_fig_review.py` draw the earlier versions; the earlier Figs. 1 and 4 also showed the stratified review (now Online Resource 1, "Stratified review") |
| `upstream/` | Scripts that lead from the images to the derived tables. They need the images and the classifier and do not run from this archive alone (see `upstream/README.md`) |
| `logs/` | Logs of the two reproduction scripts |

### audit/

- `alien_pairs_country_species.csv`: the country x species table, one row for each of the 2,128 alien country-species
  pairs matched to a SpeciesNet species label. Columns: country code and name, GRIIS species name and record
  identifier, class, GRIIS invasive flag, GBIF accepted taxon key and name, the matched SpeciesNet label, whether the
  species is domestic or of pet origin, the geofence decision (`allowed` / `suppressed`) for the release of
  9 June 2026, the decision for the genus and family labels, `family_also_suppressed`, and one column per geofence
  version. The column definitions are in the header of `scripts/build_pair_table.py`.
- `audit_by_country.csv`: values by country (174 rows). Its content is identical to Online Resource 2 of the paper.
- `inputs/`: unchanged copies of the inputs (GRIIS Country Compendium, the cache of GBIF name matches, the SpeciesNet
  label and taxonomy files, the geofence files of seven commits, the list of manual corrections, the base list and
  the model card). Licences are in `LICENSE-DATA.md`.
- `scripts/`: `bpc_gbif_match.py` (name matching; needs network access and is not needed again because its cache is
  included), `bpc_griis_geofence_v2.py` (the audit), `bpc_geofence_higher.py` (higher-taxon labels),
  `build_pair_table.py` (the country x species table), `gf7_versions.py` (seven versions and the manual corrections),
  `gf7_extra.py` (rank to which suppressed pairs roll up, by version), `gf7_country_origin.py` (origin of the
  allowances: base list or manual correction; training images per country from the model card), `pairs_io.py`.
- `outputs/`: the outputs of these scripts (`griis_geofence_audit_v2.json`, `gbif_match_table.csv`,
  `geofence_higher_audit.json`, `gf7_*`).

In the audit outputs, "blocked" means suppressed.

### image_eval/

- `tables/rows_<dataset>.csv` and `tables/meta_<dataset>.json` for `nkhotakota`, `wellington`, `mica` and `lux`:
  one row per evaluated sequence (Table 1 of the paper: 4,284, 13,194, 29,531 and 26,290 rows). The format is plain
  CSV and JSON, read by `rows_io.py`. Columns:
  `site`, `t` (time used for the register lookup), `cls` (annotated class), `kind` (rank of the class), `newcomer`
  (1 = unregistered), `country`, `tod` (day / night), `nreg`, `ncomp` (number of classes in the register and in the
  complete site list), `none_label`, `geo_label` (SpeciesNet decision without and with the geofence), `none`, `geo`
  (their output categories), `reg_pick`, `site_pick` (class assigned by the candidate maximum rule with the register
  and with the complete site list), `mass` (probability on registered classes), `score` (its logarithm, the alert
  score), `maj` (class recorded most often at the site so far), `reg_anc` (category under the ancestor mapping
  rule), `mclass`, `mclass_nmatch` (dataset class of the geofence decision, for the classifier-alone list).
  The JSON file holds, per dataset, the taxon of every class and, per site, the classes first recorded after the
  set-up period. The order of the rows is part of the analysis (tie order and random streams); do not sort the files.
  The complete site list (`ncomp`, `site_pick`; `site_max` and `site_list` in the outputs) is not reported in the
  paper and is kept for completeness.
- `fix_analyze.py`: computes every value of the image evaluation from these tables and writes `corrected.json`
  (unrounded values) and `fig2_data_corrected.json`. `fix_show.py` prints a `corrected.json`.
- `outputs/corrected.json`, `outputs/fig2_data_corrected.json`: the stored outputs used for the paper.
- `alien_recovery.py`: exploratory recall of the confidence-ranked alert for unregistered sequences of species recorded
  as alien in the country of the site in GRIIS, and of other species (Results 3.4). Reads the same tables and
  `audit/inputs/griis/`, and writes `outputs/alien_recovery.json`. Standard library only. The classes of Wellington
  are mapped to species by hand in the script.
- `geofence_changed.py`: exploratory count of the sequences whose decision was changed by the geofence (Results 3.4,
  last paragraph; Discussion 4.4). Reads the same tables and writes `outputs/geofence_changed.json`. Standard
  library only. In Luxembourg, 2,662 of the 2,706 raccoon sequences from sites in the country were named
  correctly without the geofence (98.4%); of the 13 from sites in Germany, 12 kept the species name with the
  geofence (Results 3.2).
  In these files `newcomer` means unregistered, `reg_max` the site register with the candidate maximum rule,
  `site_max` the complete site list, `reg_anc` the ancestor mapping rule and `majority` the classifier-free rule.
- `outputs/detect_corrected.json`: sequences without a detection (Methods 2.3; Online Resource 1, "Detection and
  ties"), written by `upstream/fix_detect.py`.
- `outputs/geofence_comparisons/`: per-class outputs with and without the geofence (Results 3.2):
  `seq_eval_nkhotakota_all.json` (Nkhotakota, day and night), `wellington_geo.json` (Wellington, night-time bursts),
  `seq_eval_wellington_day.json` (Wellington, daytime sequences), written by scripts in `upstream/`.

### second_implementation/

- `check_f.py`: the second implementation of the main (corrected) analysis referred to in Methods 2.7. It was
  written separately from `upstream/fix_build.py` and `image_eval/fix_analyze.py`. It starts from the upstream
  outputs (sequence probabilities, SpeciesNet decisions, annotations), builds its own evaluation rows, its own
  rule for nested labels, the alert and the review strategies. It shares with the main implementation the data
  loaders, the taxonomy helpers, the bootstrap function and the random seeds (20261109; 20261111 for the uniform
  random draws), so that point values and intervals can be compared digit by digit. It needs the upstream outputs
  and therefore does not run from this archive alone.
- `outputs/check_f_output.txt`: its output for the four datasets (run of 22 November 2026). For Nkhotakota,
  Wellington, MICA and Luxembourg it gives the same numbers of evaluated, known and unregistered sequences and
  sites; the share of known sequences correct under the site register and under the geofence, their difference and
  its interval; the alert recall at 2, 5, 10, 20 and 30% with the interval at 10% and the number of reviewed
  sequences; for MICA the recall for species-rank unregistered sequences; for Luxembourg the recovery of first
  raccoon records; and, at 10 and 20% budgets, the stratified review against the classifier alone and against a
  uniform random review with their intervals. All of these (180 printed values) agree with
  `image_eval/outputs/corrected.json` to the printed precision. The interval of "stratified minus classifier alone"
  is the one stored under `review.main.<budget>.strat_minus_classifier`, which is the interval printed in Table 2c and in Table S2 of Online Resource 1; `strat_vs_classifier_eval` holds
  the interval of the same difference from another position of the random stream, which can differ in the first
  decimal and is not reported. The output also contains the two sensitivity values of Online Resource 1 for the alert in MICA
  (42.8% with the earlier rule, 34.9% when labels added from the genus are also kept for the species; site
  register 68.1% in MICA and 92.1% in Luxembourg).
- `audit_rebuild.py` and `outputs/audit_rebuild_log.txt`, `outputs/audit_rebuild_out.json`: an independent rebuild of
  the global audit. It runs from `audit/inputs/` and gives the same 2,128 pairs and the same values by country and
  by species as `audit/outputs/griis_geofence_audit_v2.json`.

### sequential/

See `sequential/README.md`. The inputs of this analysis (probability vectors of all evaluated sequences, about
690 MB) are not included; the README explains how to rebuild them.

### figures/

`make_figs.py` draws Fig. 2 (world map; output file `fig1_world_suppression`) from `audit/outputs/griis_geofence_audit_v2.json` and the Natural Earth base map
(`ne_110m_admin_0_countries.geojson`), and Fig. 3 (output file `fig2_gains_losses`) from `fig2_data.json` (a copy of
`image_eval/outputs/fig2_data_corrected.json`). `fig1_coverage.json` lists the 28 states that are too small to be
drawn at this scale. `make_fig_design.py` draws Fig. 1, a schematic with an invented example that reads no data.
`make_fig_review.py` draws Fig. 4 from `image_eval/outputs/corrected.json` (keys `alerts.curve` and `review.main`).
The output file names of `make_figs.py` keep the numbering of an earlier draft. The figure files themselves are not
included.

## What can be reproduced from this archive, and what cannot

Reproduced by the scripts of this archive, without images:

- the global audit from its inputs (`reproduce_audit.py`): the country x species table, the values by country, the
  values of Results 3.1, the seven geofence versions and the higher-taxon labels;
- the image evaluation from the sequence-level tables (`reproduce_image_eval.py`): the counts of Table 1, Table 2,
  Tables S1 and S2 and the after-correction values of Table S4 of Online Resource 1, and the other values held in `corrected.json` (output categories of Fig. 3,
  reassignments, candidate lists, classifier-free rule, ties);
- Figs. 1 to 4.

Not reproducible without the images and the classifier:

- the sequence-level tables themselves (detection, cropping, classification, geofence decisions, registers):
  `upstream/`;
- the shares of sequences without a detection (`image_eval/outputs/detect_corrected.json`) and the per-class
  comparisons of Results 3.2 (`image_eval/outputs/geofence_comparisons/`), which are given as stored outputs;
- the second implementation (`second_implementation/check_f.py`) and the sequential evaluation, which need the
  probability vectors of the sequences.

Not included: the values "as first evaluated" of Table S4 of Online Resource 1 (outputs of the analysis before the
two corrections and two changes of rule).

## Changes after the held-out evaluations

As described in Methods 2.7 and in Online Resource 1 (section S6), two coding errors were corrected and two rules
were changed after the held-out evaluations. Coding errors: the time at which the register was looked up in
Nkhotakota (C2 in `upstream/fix_build.py`), and the counting of nested labels in the list of the classifier alone
(C4). Changes of rule, made with the first results known: MICA sequences labelled by another classifier, which the
first evaluation included as planned, are no longer evaluated (C1), and labels that fall within more than one
candidate (nested labels), which the original code dropped, are counted for the most specific candidate (C3). All
tables and outputs in this archive come from the revised analysis. As first evaluated, the alert in MICA recovered
7.6% of unregistered sequences at a 10% budget (42.8% after C1 alone, 49.3% after C1 and C3). The planned test of the
alert in MICA therefore failed, and the paper reports the revised MICA values as exploratory. The flag
`thresholds.alert_recall_ge40` in `corrected.json` is computed on the revised analysis and is not the verdict of the
paper for MICA. The Luxembourg evaluation was designed after the first MICA result and before the
classifier was run on the Luxembourg images.

Two definitions of the analysis that are easy to miss:

- Correctness under the site register is an exact match of the assigned class with the annotated class
  (`image_eval/fix_analyze.py`), whereas under no restriction, the geofence and the ancestor mapping rule an output
  within a class annotated at genus or family rank counts as correct (`upstream/probe_p0_speciesnet_eval.py`,
  `categorise`). The stricter criterion affects 160 known sequences in MICA (81.1% instead of 81.6%) and none in the
  other datasets (Methods 2.5).
- Registers are built from all annotated sequences of a site (in MICA and Luxembourg, those labelled by people),
  including daytime sequences, sequences without a detection and sequences of the set-up period. In Luxembourg only
  species-rank annotations are evaluated, but classes annotated at genus or family rank stay in the registers
  (Methods 2.4).

## Notes

- All comments and messages in the scripts are in English. The scripts in `upstream/` are copies of the working
  scripts with rewritten file headers; nine modules were trimmed to the functions that the published analysis
  uses (each such file says so in its header, and `upstream/README.md` lists them). Paths were made relative to the archive or to a data root.
- File and variable names of the working scripts were kept (`bpc_*`, `fix_*`, `gf7_*`, `seq_*`), so that outputs
  and scripts can be matched.
- Licences: code under the MIT licence (`LICENSE-CODE`); derived tables under CC BY 4.0, third-party files under
  their own licences (`LICENSE-DATA.md`).
- Generative AI was used in writing and checking parts of the code, as stated in the paper (Statements and
  Declarations, "Use of generative AI").
