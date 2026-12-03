# Sequential evaluation (exploratory)

Online Resource 1 of the paper, paragraph "Sequential evaluation (exploratory)".

## Design

- Each site is processed in time order. Its register starts from the classes annotated during the set-up period
  (14 days) and is then updated only by reviewed sequences.
- Review takes place every 30 days. Of the n evaluated sequences of a site in a period, k = round(B x n), at least
  one, are reviewed. The three strategies review the same k.
- Only the classes of reviewed sequences are added to the register, at the end of the period.
- Alert: the sequences of the period are ranked by their probability on the current register (candidate maximum
  bookkeeping as in the main analysis) and the lowest k are reviewed. Stratified review: strata are the geofence
  decisions of the period. Random review: uniform.
- Budgets B = 5, 10 and 20%; 50 random draws; intervals from 2,000 resamples of sites.
- Sites: at least 20 evaluated sequences and at least one class first recorded after the set-up period
  (47, 125, 48 and 272 sites in Nkhotakota, Wellington, MICA and Luxembourg).
- Variants in `seq_run.py`: periods of 14 and 60 days, no minimum of one sequence (mode `carry`: the budget is
  accumulated over periods), and all sites.
- Additional strategies in `verify/verify_seq.py`: `smem`, a stratified review that takes labels not yet reviewed at
  the site first; `apool` and `rpool`, alert and random review with the budget pooled over sites.

## Files

| File | Role |
|---|---|
| `seq_build.py` | Step 1: builds `seqin_<dataset>.pkl` (probability vectors, register events) from the upstream outputs and checks them against `image_eval/tables/` |
| `seq_core.py` | Core functions (masks, strategies, simulation of one site); numpy only |
| `seq_run.py` | Step 2: checks, simulation and summaries; writes `seq_results_<dataset>.json` |
| `seq_report.py` | Tables from the result files (`outputs/tables.md`) |
| `seq_test.py` | Tests of `seq_core.py` on small synthetic data whose answers can be worked out by hand (`outputs/test_output.txt`); runs from this archive: `python seq_test.py` |
| `outputs/seq_results_<dataset>.json`, `outputs/run_log_<dataset>.txt` | Results and logs of `seq_run.py` |
| `verify/verify_seq.py` | Independent check, written from the design above without importing `seq_core.py`; also computes `smem`, `apool`, `rpool` |
| `verify/outputs/verify_<dataset>.json`, `verify/outputs/log_<dataset>.txt` | Its results and logs; each file also holds the comparison with `seq_results_<dataset>.json` (key `compare`) |
| `verify/show.py` | Prints a summary of the verify files |
| `seq_mix_mem.py` | Split of the review budget between the alert and the stratified review (`smem`) within each site and period: shares of 0, 25, 50, 75 and 100% for the alert, no sequence reviewed twice, same total |
| `outputs/mixmem_results_<dataset>.json`, `outputs/runmem_log_<dataset>.txt` | Its results and logs |

## Where the values of Online Resource 1 come from

In the paper, the paragraph reports the reviewed share, per-site recall of the alert and the random review, first
raccoon records and the share of the gain that remained; the values of the stratified review in this setting are in
Online Resource 1, "Stratified review". The rows on stratified minus random, on the stratified review without priority to labels not yet reviewed, on the
stratified and random values of the raccoon records other than those quoted, and on splitting the budget (from
`mixmem_results_<dataset>.json`) are no longer reported in the paper and are kept for completeness.

The values of the paragraph are for a 10% budget and 30-day periods. Unless the table names another file, they are
read from `verify/outputs/verify_<dataset>.json`, key `runs["10"]`:

| Value in Online Resource 1 | Key |
|---|---|
| Reviewed share (29, 12, 11, 10.5%) | `policies.alert.realised_budget_pooled` |
| Per-site recall of unregistered species, alert / stratified / random | `policies.alert.recall.mean`, `policies.smem.recall.mean`, `policies.random.recall.mean` |
| Stratified minus random | `diff["smem-random"].recall` (mean, ci) |
| Alert minus stratified | `diff["alert-smem"].recall` |
| Stratified minus random without priority to labels not yet reviewed | `diff["layered-random"].recall.mean` |
| First raccoon records found (Luxembourg), median days | `policies.<alert, smem, random>.target.found_share`, `.median_delay_days` |
| Share of the gain of the site register that remained | `policies.<...>.accuracy` and `paper_setting_accuracy` |
| Per-site recall when the alert chose half of the reviewed sequences | `outputs/mixmem_results_<dataset>.json`, `runs["10"].shares["0.5"].recall.mean` |
| Half minus the alert alone | same file, `runs["10"].diff["0.5-1.0"].recall` (mean, ci) |
| Half minus the stratified review alone | same file, `runs["10"].diff["0.5-0.0"].recall` (mean, ci) |
| Per-site recall with three quarters of the reviews given to the alert | same file, `runs["10"].shares["0.75"].recall.mean` |
| Budgets of 5 and 20%, alert share of one quarter (reported as "a similar pattern") | same file, `runs["5"]` and `runs["20"]`; `shares["0.25"]` and `diff["0.25-0.0"]` |
| First raccoon records found with the half split (Luxembourg) | same file, `runs["10"].shares["0.5"].target["Procyon lotor"].found_share.mean` |

The values of the stratified review alone come from `verify_<dataset>.json`, and the differences between a split and
the stratified review alone from `mixmem_results_<dataset>.json` (share 0), a separate run with other random draws;
the two runs agree within 0.2 percentage points at a 10% budget.

"Stratified" in Online Resource 1 is the strategy `smem`. The strategy `layered` of `seq_run.py` is the stratified
review without priority to labels not yet reviewed.

## How to rerun

The inputs `seqin_<dataset>.pkl` hold the probability vectors of all evaluated sequences (about 690 MB for the four
datasets) and are not included. To rebuild them, first produce the upstream outputs (see `../upstream/README.md`),
then:

```
set BPC_DATA_ROOT=<data root>            (Linux / macOS: export BPC_DATA_ROOT=<data root>)
python seq_build.py nkhotakota           (also: wellington, mica, lux)  -> seqin_<dataset>.pkl in this folder
python seq_run.py nkhotakota             -> rerun/seq_results_nkhotakota.json
python verify/verify_seq.py nkhotakota   -> verify/rerun/verify_nkhotakota.json
```

`seqin_<dataset>.pkl` is written in Python's pickle format as a local intermediate file. Only load pickle files
that you have written yourself. With the original inputs, the copies of `seq_run.py` and `verify_seq.py` in this
archive reproduce the stored result files exactly (checked for the four datasets when the archive was assembled).
