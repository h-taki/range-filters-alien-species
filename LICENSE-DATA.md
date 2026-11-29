# Licences of the data in this archive

## 1. Derived tables and outputs written for this study

The derived tables and outputs written for this study are released under the
Creative Commons Attribution 4.0 International licence (CC BY 4.0,
https://creativecommons.org/licenses/by/4.0/). They are

- `audit/alien_pairs_country_species.csv`, `audit/audit_by_country.csv`, `audit/outputs/`
- `image_eval/tables/`, `image_eval/outputs/`
- `second_implementation/outputs/`, `sequential/outputs/`, `sequential/verify/outputs/`
- `figures/fig2_data.json`, `figures/fig1_coverage.json`, `logs/`

These files contain values taken from the source datasets listed below
(species names, site identifiers, time stamps, labels). When you reuse them,
cite the paper and the source datasets, and follow the licences of the sources.

## 2. Source datasets

"Local record" names the file from which the licence was read when this
archive was assembled. Three entries were read from the web page or registry of the source on 22 November 2026.

| Source | What this archive contains from it | Citation | Licence | Local record of the licence |
|---|---|---|---|---|
| GRIIS Country Compendium, version 1.0 | The complete file (`audit/inputs/griis/griis_country_compendium_v1_0.csv`, unchanged, md5 `6cdbed57a49f49d696ece545908baf1f`); country, species name and record identifier of 2,128 pairs in the country x species table | Pagad S, Bisset S, Genovesi P, et al. (2022) Sci Data 9:391, doi:10.1038/s41597-022-01514-z; dataset: Pagad S, Bisset S, McGeoch MA (2022) Zenodo, doi:10.5281/zenodo.6348164 | CC BY 4.0 | Zenodo record metadata saved with the download (licence id `cc-by-4.0`), downloaded 2026-11-09 |
| GBIF backbone taxonomy (name matching through the GBIF species-match API) | `audit/inputs/gbif/gbif_match_cache.jsonl` (one API response per name: match type, status, rank, taxon keys, matched name); taxon keys and matched names in `audit/outputs/gbif_match_table.csv` and in the country x species table | GBIF Secretariat (2023) GBIF backbone taxonomy, doi:10.15468/39omei, accessed via GBIF.org on 9 November 2026 | CC BY 4.0 | licence field of the dataset record in the GBIF registry (api.gbif.org, dataset d7dddbf4-2cf0-4f39-9b2a-bb099caae36c), read on 2026-11-22 |
| SpeciesNet (cameratrapai): geofence files of seven repository commits, `geofence_base.json`, `geofence_fixes.csv`, label file and taxonomy file of model v4.0.3a (release 20260609), model card v4.0.1a | Unchanged copies in `audit/inputs/geofence/` and `audit/inputs/speciesnet/` (commits and md5 in `audit/inputs/geofence/VERSIONS.csv`); SpeciesNet label strings in the derived tables | Google, SpeciesNet (cameratrapai), https://github.com/google/cameratrapai; Gadot T, Istrate S, Kim H, et al. (2024) IET Comput Vis 18:1193-1208, doi:10.1049/cvi2.12318 | Apache License 2.0 | `LICENSE` of the repository at commit 9fe909f81b (copied to `audit/inputs/speciesnet/LICENSE-APACHE-2.0.txt`); `README.md` of the model package v4.0.3a (`license: apache-2.0`) |
| Nkhotakota Camera Traps (LILA BC) | Sequence-level table `image_eval/tables/rows_nkhotakota.csv`: location code, time stamp, annotated class of 4,284 sequences; no images, no coordinates | Appel CL, Subramanian A, Koning JS, et al. (2025) Ecol Appl 35(6), doi:10.1002/eap.70096 | CDLA-Permissive 1.0 | LILA BC dataset page (https://lila.science/datasets/nkhotakota-camera-traps/), read on 2026-11-22 |
| Wellington Camera Traps (LILA BC) | Sequence-level table `image_eval/tables/rows_wellington.csv`: location code, time stamp, annotated class of 13,194 night-time bursts; no images, no coordinates | Anton V, Hartley S, Geldenhuis A, Wittmer HU (2018) J Urban Ecol 4(1):juy002, doi:10.1093/jue/juy002 | CDLA-Permissive 1.0 | LILA BC dataset page (https://lila.science/datasets/wellingtoncameratraps), read on 2026-11-22 |
| MICA - Muskrat and coypu camera trap observations in Belgium, the Netherlands and Germany (version 3) | Sequence-level table `image_eval/tables/rows_mica.csv`: locationID, time stamp, annotated taxon of 29,531 night-time sequences; no images, no coordinates | Cartuyvels E, Adriaens T, Baert K, et al. (2025) Research Institute for Nature and Forest (INBO), doi:10.15468/5tb6ze, accessed via GBIF.org on 8 November 2026 | data CC0 1.0; media CC BY 4.0 (no media are redistributed here) | `datapackage.json` of the Camtrap DP package (`licenses`) |
| Luxembourg national monitoring (valerian) 2020-2022 (version 3) | Sequence-level table `image_eval/tables/rows_lux.csv`: locationID, time stamp, annotated taxon of 26,290 sequences; country code per location; no images, no coordinates | Dohet A, Reitz C, Walzberg C, et al. (2026) Luxembourg Institute of Science and Technology, doi:10.15468/v2zchq, accessed via GBIF.org on 9 November 2026 | data CC0 1.0; media CC BY 4.0 (no media are redistributed here) | `datapackage.json` of the Camtrap DP package (`licenses`); note written at download |
| Natural Earth, 1:110m Admin 0 Countries, v5.1.2 | `figures/ne_110m_admin_0_countries.geojson` (unchanged), base map of Fig. 2 | Natural Earth, https://www.naturalearthdata.com | public domain | note written at download (2026-11-11) with the terms-of-use address https://www.naturalearthdata.com/about/terms-of-use/ |
| MegaDetector (model MDv5a and Python package) | Nothing is redistributed (the detector was only run) | Morris D, MegaDetector (model MDv5a and Python package megadetector), https://github.com/agentmorris/MegaDetector | not relevant for this archive | - |

Notes

- The derived tables contain no geographic coordinates and no images. Site
  identifiers are the location codes or locationID values of the source metadata.
- The text of the CDLA-Permissive 1.0 licence is at https://cdla.io/permissive-1-0/ and is not copied into this archive.
- Third-party files in `audit/inputs/` and `figures/` are redistributed
  unchanged under their own licences; they are not covered by the CC BY 4.0
  licence of section 1 or by the MIT licence of the code.
