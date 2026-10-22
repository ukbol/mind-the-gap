# Freshwater Macroinvertebrate COI Gap Analysis

This module maps freshwater macroinvertebrate taxon lists to the UK Species Inventory (UKSI) and reports their COI barcode coverage from the BOLD gap analysis. The output is a single Excel workbook in which every row links back to a UKSI Taxon Version Key (TVK).

It was written for the 2026 UKCEH DNA macroinvertebrates gap analysis and is designed to be rerun when UKSI, the gap analysis or the taxon lists are updated.

## Overview

The script runs three analyses:

1. **Freshbase species.** Every species flagged `freshbase = Y` in the gap analysis file, with its gap category, BAGS grade and synonyms. It also flags whether the species falls within a RICT or morphological taxon.
2. **RICT taxon lists (TL1–TL5) mapped to UKSI.**
   - **(a) All species within reported taxa.** Each RICT taxon is expanded to its freshwater UKSI species, giving a long table (taxon × species) and a de-duplicated species list with TL flags.
   - **(b) Taxa at the level reported.** One row per RICT taxon per TL. A taxon counts as **covered** if at least one freshwater UKSI species within it has BOLD records.
3. **Morphological sample identifications mapped to UKSI.** The same two views as analysis 2 (taxa as reported, and contained species).

## Requirements

- Python 3.9+
- `pandas` and `openpyxl`
- Network access to `api.checklistbank.org`, unless you run with `--offline` and a populated cache

```bash
pip install pandas openpyxl
```

## Input Files

| Input | Option | Source in this repo | Notes |
|-------|--------|---------------------|-------|
| UKSI SQLite database | `--uksi-db` | `uksi_processing/uksi_db/<date>/uksi.db` | Built by `uksi_import.py`. Tables used: `taxa`, `names`, `freshbase_resolved`, `ukceh_freshwater_resolved`. |
| BOLD COI gap analysis | `--gap` | `final_result/<date>_bold_coi_gap_analysis.tsv` | Output of `gap_analysis.py`, with the UKSI export columns (`taxon_version_key`, `organism_key`, taxonomy, `freshbase`, `ukceh_freshwater_list`, `freshwater`, `species_status`, `bags_grade`, `issues`, `synonyms`, `other_names`, …). |
| RICT taxon list | `--rict` | Project data (not in repo) | TSV export of the RICT taxon list. Required columns: `Taxonomic Level` (e.g. `TL4 - RIVPACS species`), `NBN_Code`, `NBN_Name`, `Maitland_Code`, `Maitland_Name`, `Furse_Code`, `Furse_Name`. Abundance and site columns are ignored. |
| Morphological identifications | `--morpho` | Project data (not in repo) | TSV with columns `Taxon`, `Phylum`, `Class`, `Order`, `Family`, `WHPT_Family`. One row per taxon; the `Family` column is used to disambiguate homonyms. |

The 2026 run used project copies :

- `bold_coi.tsv`, a copy of the gap analysis, which is not byte-identical to `final_result/2026-09-15_bold_coi_gap_analysis.tsv`;
- `RICT taxon list June 2020.tsv`;
- `Morpho_data.tsv`.

If you rerun with a different gap file, record which one you used. The workbook README sheet records every input path automatically.

## Usage

```bash
python macroinvert_processing/macroinvert_gap_analysis.py \
    --uksi-db uksi_processing/uksi_db/20260915/uksi.db \
    --gap final_result/2026-09-15_bold_coi_gap_analysis.tsv \
    --rict "path/to/RICT taxon list June 2020.tsv" \
    --morpho path/to/Morpho_data.tsv \
    --output path/to/UKCEH_macroinvert_COI_gap_analysis.xlsx
```

A full run takes about 1–2 minutes with a warm Catalogue of Life cache. The first run with an empty cache makes about 100 API calls and takes a few minutes more.

### Command Line Options

| Option | Required | Default | Description |
|--------|----------|---------|-------------|
| `--uksi-db` | Yes | — | UKSI SQLite database |
| `--gap` | Yes | — | BOLD COI gap analysis TSV |
| `--rict` | Yes | — | RICT taxon list TSV |
| `--morpho` | Yes | — | Morphological identifications TSV |
| `--output` | Yes | — | Output `.xlsx` path |
| `--col-cache` | No | `col_cache.json` beside the script | JSON cache of Catalogue of Life API responses. It is gitignored because it is large and can be regenerated. |
| `--offline` | No | off | Use only the cache and make no network calls. Taxa not in the cache get no COL-derived members. |
| `--diagnostics` | No | off | Print unmatched, unassessable, ambiguous and COL-derived units to the console. Use this to review a new RICT or morpho list. |

### Reproducing exactly

Catalogue of Life is rebuilt monthly (`3LR` = latest release), so COL-derived member lists can change between runs. To reproduce a previous run exactly, reuse its `col_cache.json` with `--offline`. Each run also writes `<output>_col_members.tsv`, which records every COL-derived and manual mapping used. The file for the October 2026 run is committed here as `2026-10-22_col_members.tsv`.

## Outputs

### Workbook sheets

| Sheet | One row per | Content |
|-------|-------------|---------|
| `README` | — | Inputs, keys, gap categories, method notes (generated) |
| `Summary` | — | Counts by gap category and TL. These are **live COUNTIF/COUNTIFS formulas** over the analysis sheets, so filtering or editing a sheet updates them. They calculate when the file is opened in desktop Excel; web previews may show them blank. |
| `1_Freshbase_species` | freshbase species | All gap-file columns, plus `uksi_synonyms`, freshwater flags, `gap_category`, and `TLn_within_reported_taxon`, `TLn_reported_as_species`, `Morpho_within_reported_taxon`, `Morpho_reported_as_species`. Freshbase taxa absent from the gap file (aggregates, subspecies) are appended at the end. |
| `2a_RICT_species_unique` | UKSI species | Species contained in any RICT taxon, with `in_TL1`…`in_TL5`, `n_RICT_units` and `RICT_units` |
| `2a_RICT_species_by_unit` | RICT taxon × species | Long form of 2a |
| `2b_RICT_taxa_as_reported` | RICT taxon × TL | UKSI mapping, counts per gap category, `covered_any_barcoded_descendant`, and lists of missing, interim-BIN and barcoded species. Single-species taxa also get `single_species_gap_category` and `single_species_bags_grade`. |
| `3_Morpho_taxa_as_reported` | morpho taxon | As 2b |
| `3_Morpho_species` | UKSI species | Species contained in morpho taxa, with the list of morpho taxa containing each |
| `Linkage_UKSI` | source taxon | Source code and name → UKSI recommended TVK, name, authority, rank, organism key, redundant flag, member TVKs, phylum/class/order/family, `match_method`, `match_note` |
| `UKSI_synonyms` | UKSI Latin name | Every recommended and non-recommended Latin name, with its name TVK, for every TVK used in the workbook |

### Side file

`<output_stem>_col_members.tsv` lists every UKSI taxon that needed members from Catalogue of Life or from the manual mapping, with the members found and a note.

### Key fields

| Field | Meaning |
|-------|---------|
| `taxon_version_key` | UKSI recommended TVK for a species; the join key across all species-level sheets |
| `uksi_recommended_tvk` | Recommended TVK(s) a source taxon maps to, `;`-separated for composites |
| `member_tvks` | Additional UKSI taxa used to assess a unit: aggregate members, composite components, or members recovered from Catalogue of Life |
| `n_fw_species_uksi` | Number of freshwater UKSI species (present in the gap file) within the unit |
| `covered_any_barcoded_descendant` | `Y` if at least one is barcoded, `N` if none, `No UKSI species in gap file` if nothing could be assessed |

### Gap categories

These come straight from `species_status` in the gap file.

| `gap_category` | `species_status` |
|----------------|------------------|
| Missing (no BOLD records) | `no_records` |
| Barcoded - valid name | `valid_name` |
| Barcoded - valid name and synonym | `valid_and_synonym` |
| Barcoded - synonym only | `synonym_only` |
| Barcoded - BIN shared with other species | `shared_bin_species` |
| Barcoded - BIN shared with interim name | `shared_bin_interim` |

"Barcoded" means `species_status != no_records`. `bags_grade` and `issues` are carried through unchanged.

## Method

### Freshwater filter

When a higher taxon is expanded to species, a species is kept if it is flagged freshwater in **at least one** of these sources:

- freshbase (`freshbase_resolved`, or `freshbase = Y` in the gap file);
- the UKSI freshwater flag (`taxa.FRESHWATER`, or `freshwater = Y` in the gap file);
- the UKCEH freshwater list (`ukceh_freshwater_resolved`, or `ukceh_freshwater_list = Y`).

A species that is itself reported, or is a member of a reported aggregate, is always kept. Descendants are found by prefix-matching the UKSI `LINEAGE` path, using only non-redundant taxa.

### Matching RICT taxa to UKSI

1. **NBN code first.** If `NBN_Code` is a UKSI TVK and the UKSI names for its recommended TVK include `NBN_Name`, the code is used.
2. **Otherwise by name.** This happens when the code is not in UKSI or the names disagree.
   - **Colliding codes.** Many RICT `NBNSYS0100…` codes are UKSI TVKs of **unrelated organisms**. For example, the code for Lymnaeidae resolves to a moth and Tanypodinae to a diatom. These were apparently locally generated keys that collide with the NBN namespace. The note records the colliding UKSI name.
   - **No UKSI key.** `<NEW-CODE>` taxa have no UKSI key and are always matched by name.
3. **Choosing between candidates.** Name matching tries the exact Latin name, then the name with parenthetical text removed, then a fuzzy match within the same genus (cutoff 0.88, flagged). When a name has several candidates, the script ranks them by:
   - Animalia;
   - non-redundant in UKSI;
   - within the stated family (morpho only);
   - has freshwater descendants;
   - expected rank from the name ending (-idae, -inae, -ini, binomial);
   - exact recommended name.

   Ties are flagged `AMBIGUOUS` in `match_note`.

### Units reported as a single taxon

| Source form | Handling |
|-------------|----------|
| Aggregates and slash names (`Gammarus pulex/fossarum agg.`, `X a or b`) | Reported as one unit; members are parsed from the name and assessed together. This also applies when UKSI maps a RICT species to an aggregate (e.g. *Baetis rhodani* → *B. rhodani/atlanticus*). |
| Composites (`Dytiscidae (incl. Noteridae)`) | Split into component families for coverage; still one row |
| Groups (`Baetis scambus group`, `Cricotopus group`) | The UKSI species group if one exists, otherwise the nominal taxon (flagged). Genus-level groups therefore assess the whole genus. |
| `X sp.` | Trailing `sp.`/`spp.` removed |
| Subspecies | Assessed via the parent species |

### Redundant UKSI taxa and Catalogue of Life

Some names used in RICT and the morpho data are **flagged redundant in UKSI and have no current children**, so the lineage holds no species to expand. These include:

- the chironomid subfamilies and tribes (Tanypodinae, Orthocladiinae, Chironomini, …);
- the crane fly subgenera (*Limnophila (Limnophila)*, *Pedicia (Tricyphona)*, …);
- Ancylidae and Naididae s.str.;
- several tubificid and naidid oligochaete species.

For any unit with no freshwater species in the gap file, the script queries Catalogue of Life through ChecklistBank (`dataset/3LR`):

1. **Find the taxon.** It looks the taxon up and requires the COL classification to contain the UKSI anchor family, order, class or phylum. If the COL name is a synonym, the accepted name is used.
2. **Collect members.** It takes the accepted genera below the taxon, or the species for genera and subgenera.
3. **Map back to UKSI.** It matches those names back to non-redundant UKSI taxa within the same anchor.

Nominotypical subgenera, such as *Limnophila (Limnophila)*, resolve to the whole genus because UKSI no longer holds the subgenus. Aggregates whose members were already found by parsing also appear in the side file as "no COL match"; that is harmless.

There is a manual mapping, `MANUAL` in the script, for informal or legacy-sense groups that COL lacks:

| Source name | UKSI taxon used | Reason |
|-------------|-----------------|--------|
| Hydracarina | Hydrachnidiae | Water mites; informal group, redundant in UKSI |
| Oribatei | Oribatida | Informal group |
| Pyralidae | Acentropinae | RICT "Pyralidae" = aquatic moths, now Crambidae: Acentropinae |

Add entries here if a new list uses other informal groupings.

### Known unassessable taxa (2026 run)

These get `No UKSI species in gap file` and need checking directly in BOLD:

- **Oligochaetes flagged redundant in UKSI:** *Aulodrilus limnobius*, *Eclipidrilus lacustris*, *Ilyodrilus templetoni*, *Piguetiella blanci*, *Potamothrix heuscheri*, *Pristina longiseta*, *Psammoryctides albicola*, *Ripistes parasita*, *Vejdovskyella intermedia*.
- ***Aeolosoma* and Aeolosomatidae.**
- ***Simulium* complexes:** *ornatum*, *vernum* and *tuberosum*. These are UKSI Species groups with no linked member species.
- **Subgenera with no usable COL members:** *Ormosia (Rhypholophus)*, *Pilaria (Pilaria)* and *Simulium (Wilhelmia)*.
- **Morpho taxa:** Hemerodromiinae, Oribatei and Fanniidae. The last two have no freshwater-flagged species.

## Rerunning with updated inputs

1. **New UKSI release.** Build the database with `uksi_processing/uksi_db/uksi_import.py` and point `--uksi-db` at it.
2. **New gap analysis.** Run `gap_analysis/gap_analysis.py` against the matching UKSI export and point `--gap` at the result. The gap file and UKSI database should come from the same UKSI release, otherwise some TVKs will not link.
3. **Run with `--diagnostics`.** Check:
   - unmatched units (`match_method = UNMATCHED`);
   - ambiguous matches;
   - any new "no UKSI species" taxa.
4. **Add `MANUAL` mappings** for any informal groups that remain unmatched.
5. **Keep or archive the side file and cache.** Keep `<output>_col_members.tsv` with the results. To freeze the COL state, archive `col_cache.json` as well.

## Troubleshooting

**`KeyError` on a column name.** The input TSV headers differ from those listed under Input Files. Rename the columns or adjust the `rd(...)` loading lines.

**Many `NBN code (UKSI TVK)` matches suddenly become name matches.** The UKSI release may have changed recommended names. This is expected, and the notes record it.

**COL errors or timeouts.** Failed calls are cached as errors. Delete the affected entries, or the whole `col_cache.json`, and rerun online.

**Summary sheet shows zeros or blanks.** Open the workbook in desktop Excel; formulas without cached values are calculated on open.

## Author

Ben Price / Claude
Date: 2026-10-22
