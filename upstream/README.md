# Upstream: from the images to the sequence-level tables

These scripts need the camera-trap images, their metadata and the classifier. They do not run from this archive
alone. They are provided to document exactly how the derived tables in `../image_eval/tables/` were made.

Every script reads and writes below one data root. Set the environment variable `BPC_DATA_ROOT` to that folder
(default: this folder). Scripts that run SpeciesNet or MegaDetector need an environment with the `speciesnet` package
5.0.6, the model v4.0.3a and a GPU; the other scripts need Python with numpy (and Pillow for the cropping steps).

## Expected layout below the data root

| Path | Content | Source |
|---|---|---|
| `ext_data/speciesnet_20261106/model_cache/models/google/speciesnet/pyTorch/v4.0.3a/1/` | SpeciesNet model package v4.0.3a (classifier, MegaDetector v5a weights, labels, taxonomy, geofence) | SpeciesNet |
| `dataset/wellington/wellington_camera_traps.json.zip`, `wellington_mdv5a.json.zip` | Wellington metadata and the MegaDetector v5a results distributed for the dataset | LILA BC |
| `ext_data/wellington_night_20261106/images/`, `ext_data/wellington_day_20261107/images/` | Wellington images (night; day for the selected classes) | LILA BC |
| `ext_data/bpc_nkhotakota_20261109/lila_meta/` | Nkhotakota metadata and distributed detection results (zip files) | LILA BC |
| `ext_data/pd1_20261109/lila_meta/lila-taxonomy-mapping_release.csv` | LILA taxonomy mapping (class name -> scientific name) | LILA BC |
| `ext_data/mica_meta_20261108/datapackage-mica-agouti-v3.zip` | MICA Camtrap DP package (version 3) | GBIF / INBO |
| `ext_data/mica_meta_20261108/mica_night_first3_media.csv` | list of the first three media of every night-time non-empty MICA sequence (see below) | made from the package |
| `ext_data/mica_night_20261108/images/` | the listed MICA media | Agouti |
| `ext_data/future_data_20261110/camtrapdp/luxvalmoni20202022.zip` | Luxembourg Camtrap DP package (version 3) | GBIF / LIST |
| `ext_data/lux_images_20261110/images/` | the listed Luxembourg media | Agouti |

All other folders named in the scripts (`ext_data/r2_prep_20261107/`, `ext_data/r2c_prep_mica/`,
`ext_data/r2c_prep_lux/`, `ext_data/mica_md_20261108/`, `ext_data/lux_md_20261110/`, `ext_data/lux_meta_20261110/`,
`ext_data/bpc_wellington_20261109/`, `ext_data/bpc_eval_20261109/`, `ext_data/bpc_eval_lux_20261110/`,
`ext_data/bpc_nk_recount_20261109/`, `ext_data/bpc_review_detect_20261111/`) are written by the scripts.

## Order of the steps

| Dataset | Steps |
|---|---|
| Wellington (night-time bursts) | `prep_r2_night_crops.py` -> `prep_r2_night_sn.py` -> `prep_r2_night_sn_ens.py` -> `bpc_wellington_burst_dec.py` |
| MICA (night-time sequences) | media list (see below) -> `prep_mica_md.py` -> `prep_mica_crops.py` -> `prep_r2c_sn.py mica` -> `prep_mica_sn_ens.py` -> `bpc_mica_nogeo_dec.py` |
| Luxembourg | `lux_list.py` -> `lux_media_ext.py` -> MegaDetector v5a on the listed media -> `prep_lux_crops.py` -> `prep_r2c_sn.py lux` -> `lux_country_map.py` -> `prep_lux_sn_ens.py` -> `bpc_lux_nogeo_dec.py` |
| Nkhotakota | `bpc_nk_fetch.py` -> `bpc_nk_sn.py` |
| all | `fix_build.py <dataset> <output_dir>` -> `rows_<dataset>.csv`, `meta_<dataset>.json`; `fix_detect.py <output_dir>` -> `detect_corrected.json` |

Notes on steps that are not fully covered by a script in this folder:

- The MICA media list (`mica_night_first3_media.csv`) was written by a script that is not included. Its rule:
  night-time sequences (start and end between 19:00 and 05:59, Europe/Brussels) inside their deployment, whose
  observations are all of one type (animal, unknown or unclassified) and name at most one species; the first three
  media of the sequence in time order; columns mediaID, eventID, rank, timestamp, deploymentID, filePublic.
- The MegaDetector run on the Luxembourg media wrote `ext_data/lux_md_20261110/md_v5a_results.json` in the format
  of `prep_mica_md.py` (which accepts `--images`, `--media` and `--out`). There is no separate script for that run.

Other scripts: `bpc_seq_eval.py`, `bpc_nk_recount.py`, `bpc_wellington_geo.py` and `bpc_wellington_day_sn.py`
produce the per-class comparisons with and without the geofence of Results 3.2
(`../image_eval/outputs/geofence_comparisons/`); `bpc_review_detect_ties.py` produces the detection shares for
Wellington and for all Nkhotakota sequences reported in Online Resource 1.

## Library modules

`probe_p0_speciesnet_eval.py`, `probe_p0_speciesnet_labels.py`, `probe_p9_mask_audit.py`, `r2_data_mica.py`,
`r2_taxa.py`, `bpc_lreg.py`, `bpc_mica_eval.py`, `bpc_lux_eval.py` and `bpc_nk_recount.py` are trimmed copies: only
the functions used by the published analysis are kept, and their headers were rewritten. The kept functions are
unchanged.

## Check made when the archive was assembled

With the original upstream outputs as data root, `fix_build.py` of this folder wrote tables that are byte-identical
to `../image_eval/tables/` for the four datasets, and `fix_detect.py` wrote the same values as
`../image_eval/outputs/detect_corrected.json`.
