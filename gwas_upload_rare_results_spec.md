# GWAS upload rare results: API and frontend spec

The worker now splits every upload that has EAF into a common half (`{guid}`) and a rare half (`{guid}-rare`, variants with 0.000012 <= EAF <= 0.01). The rare half is compared per LD block with the GP map's rare studies (and with the rare halves of compared uploads), like `compare_rare_studies_in_ld_block.R` does in the main pipeline. A group is formed at a variant when at least two studies have P <= 1.5e-4 there. This spec covers what the API and frontend need to do with the results. The worker side is built; nothing on the API or frontend side is.

## 1. Redis message: unchanged

The split is automatic: the worker decides from the uploaded file (EAF column present and not all NA). The upload form, the Redis message and the `gwas_upload` row don't change.

## 2. New worker outputs

### 2.1 `compiled_rare_results.tsv` (Oracle bucket, next to the other compiled files)

One row per study in each rare result group. Only variants present in `variant_annotations` are kept.

| column | type | meaning |
|---|---|---|
| `rare_result_group_id` | int | Group number, unique within one LD block's results. Groups from different blocks can share a number, so key a group by (`ld_block`, `rare_result_group_id`). |
| `unique_study_id` | text | The extraction id. For GP map rows it is the same id the main pipeline writes to `study_extractions.unique_study_id`. |
| `study` | text | `{guid}-rare`, a compared upload's `{compare_guid}-rare`, or a GP map study name |
| `snp` | text | Pipeline SNP id (`chr:bp_A1_A2`). Matches `variant_annotations.snp`. |
| `ld_block` | text | e.g. `EUR/1/1892607-3582736` |
| `min_p` | double | P of that study at the group's variant |
| `gene` | text | Gene symbol of the variant, or empty |

### 2.2 Extra rows in existing outputs

- **`study_extractions`** (PUT body and `compiled_study_extractions.tsv`): one extra row per distinct `unique_study_id` of `{guid}-rare` that is in a rare result group. Its `study` is `{guid}-rare`. `chr` and `bp` are parsed from the SNP, and `file_with_lbfs` is NA because the rare half isn't finemapped. If the upload's rare half forms no group, it has no rows.
- **`associations`** (PUT body and `compiled_associations.tsv`): one row per study and variant in the rare groups. This covers the upload's rare half (`study_name = {guid}-rare`) and the GP map rare studies (values from the synced `rare_significant_variants.tsv.gz`). All have `imputed = FALSE`. Compared uploads' rare halves get no rows, as their associations already live under their own upload. The rows are deduplicated with the coloc associations on (`study_name`, `snp`).

### 2.3 `compare_updates[].rare_results` (PUT body and `compiled_compare_updates.json`)

Each `compare_updates` entry has a new `rare_results` array. It holds every row (all studies) of the groups that contain `{compare_guid}-rare`, with the columns of 2.1. It is empty when that upload's rare half shares no group with this one. The API should add these rows to the compared upload's results, as it does with `coloc_groups` today.

## 3. `gwas_upload.db` `rare_results` table

Already defined in `pipeline_steps/database_definitions.R` (`gwas_upload_db$rare_results`):

```sql
CREATE TABLE rare_results (
  gwas_upload_id INTEGER,
  rare_result_group_id INTEGER,
  existing_study_id INTEGER,
  existing_study_extraction_id INTEGER,
  upload_study_extraction_id INTEGER,
  variant_id INTEGER NOT NULL,
  ld_block_id INTEGER,
  gene_id INTEGER,
  min_p DOUBLE CHECK (min_p BETWEEN 0 AND 1)
)
```

One row per row of 2.1. Exactly one of the `existing_*` pair or `upload_study_extraction_id` is set, as in `coloc_groups`. `rare_result_group_id` should be made unique per upload when inserting, e.g. by numbering the distinct (`ld_block`, `rare_result_group_id`) pairs.

## 4. ID resolution

| column | source |
|---|---|
| `gwas_upload_id` | `gwas_upload.id` of the upload the row is stored under (this upload, or the compared upload for `compare_updates` rows) |
| `variant_id` | `studies.db` `variant_annotations.id`, matched on `variant_annotations.snp = snp` |
| `ld_block_id` | `studies.db` `ld_blocks.id`, matched on the `ld_block` text as for `coloc_groups` |
| `gene_id` | `studies.db` `gene_annotations.id`, matched on `gene_annotations.gene = gene` (as `create_db_from_results.R` resolves symbols), NULL when empty or unmatched |
| `existing_study_id` | GP map rows: `studies.db` `studies.id`, matched on `studies.study_name = study` |
| `existing_study_extraction_id` | GP map rows: `studies.db` `study_extractions.id`, matched on `unique_study_id`. NULL when there is no extraction row, i.e. the GP map study had no rare group partner in the last pipeline run (only those get a `study_extractions` row). `existing_study_id` still identifies the study. |
| `upload_study_extraction_id` | Upload rows (`{guid}-rare` or `{compare_guid}-rare`): `gwas_upload.db` `study_extractions.id` of the matching `unique_study_id` from 2.2 |

## 5. Frontend

The upload page gets a "Rare variant results" section (hidden when there are none). It shows one row per group with:
- the variant (display SNP and rsID from `variant_annotations`);
- the gene;
- the upload's rare half `min_p`;
- the matching GP map rare studies (trait name, `min_p`), linked to their study pages;
- matching compared uploads, if any.

GP map rare studies built from a summary stats GWAS (`{name}-rare`) share `{name}`'s trait, so the trait name is the link target.

## 6. Open question

The PUT body still sends only `coloc_pairs`, `study_extractions`, `coloc_groups`, `associations` and `compare_updates`. The upload's own `rare_results` are in `compiled_rare_results.tsv` and in the compared uploads' `compare_updates`, but not in the PUT body. Should the API read them from the bucket file, or should the worker add `rare_results = results$rare_results` to the PUT body (one line in `send_update_gwas_upload`)?
