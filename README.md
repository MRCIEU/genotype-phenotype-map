# genotype-phenotype-map

Pipeline for ingesting GWAS and QTL summary statistics, performing finemapping and colocalisation.

![CI Tests](https://github.com/MRCIEU/genotype-phenotype-map/actions/workflows/main.yml/badge.svg)

![Pipeline summary](figure_pipeline_summary_repo.jpg)

## Onboarding

The best way to understand how the GPMap pipeline works is by looking at the `Snakefile`.  This is a literal representation of the steps that are
performed in the pipeline, the order in which they run, and how they are called.

1. Clone the repository on ieu-p1 (or a machine with access to the data):
   ```bash
   git clone git@github.com:MRCIEU/genotype-phenotype-map.git && cd genotype-phenotype-map
   ```

2. Populate the `.env` file:
   - Use `.env.pipeline_local` or `.env.pipeline_worker` as a template if available
   - Set `DATA_DIR`, `RESULTS_DIR`, and other variables as needed

3. Add studies to `pipeline_steps/data/study_list.csv` (see [DOCUMENTATION.md](DOCUMENTATION.md#adding-new-data-to-the-pipeline))

4. Run the pipeline:
   ```bash
   ./run_pipeline.sh
   ```
   This first identifies studies that have not been processed, then runs the Snakemake pipeline.

**Note:** Snakemake performance degrades with very large batches. Keep the number of studies per run below ~200,000.

### Development

#### Tests

Tests require substantial test data and are not run in GitHub Actions. You must run tests locally before merging a PR:

```bash
make test
```

This takes around 10 minutes and validates the pipeline and pipeline worker.

There are 3 types of tests currently:
1. Unit: tests the pipeline_steps/ code at the script level.
2. Pipeline: tests the whole pipeline flow from front to back
3. Worker: tests that the pipeline worker that runs on the server is functioning correctly

To run one suite, or one unit test file, while working on something:

```bash
Rscript tests/testthat/run_tests.R --only unit    # or pipeline, or worker
Rscript -e 'testthat::test_file("tests/testthat/unit/test_extract.R")'
```

Test data lives in two places, `tests/data/` and local-scratch:

| Where | What | How to rebuild it |
|-------|------|-------------------|
| `tests/data/` | Small, synthetic or public files, versioned with the tests | In git |
| `/local-scratch/projects/genotype-phenotype-map/test/unit/fixtures` | Inputs of the unit tests | `tests/generate_unit_fixtures.R` |
| `/local-scratch/projects/genotype-phenotype-map/test/e2e/data/input_studies/worker_existing_studies` | Main pipeline studies that the worker test's upload colocalises with | `tests/generate_worker_fixture.R` |
| `/local-scratch/projects/genotype-phenotype-map/test/e2e/data`, the rest | Input studies of the pipeline test, the worker test's compare upload | No script yet |

Large files, and anything with participant-level data (such as reference panel genotypes), must stay on
local-scratch: this repository is public. The LD reference panel and liftover files are links to the production data.

GitHub Actions can't run the tests, so it checks `tests/testing_complete.txt` instead, which a full `make test` writes.
A PR passes if the tests passed on its branch, and `pipeline_steps/` (except `pipeline_steps/data/`), `worker/`,
`tests/`, `Snakefile` and `config.yaml` haven't changed since the commit they ran on. So before merging: commit your
changes, run `make test`, then commit `tests/testing_complete.txt`. `--only` runs don't count, and leave the file as it is.

#### Linting

To check and fix code style:

```bash
make format    # Format R files with styler
make lint      # Run lintr
make lint-summary  # Summarise lint issues
```

## Documentation

See [DOCUMENTATION.md](DOCUMENTATION.md) for:

- Adding new data to the pipeline
- Ancillary data requirements
- Data and results directory layout

## Wiki

See [the wiki](https://github.com/MRCIEU/genotype-phenotype-map/wiki) for:

- More detailed information on how to add data to the pipeline
- Formatting data into BESD format
- More detailed data architecture information
- More detailed information of the results

## Licence

We have released the GPMap under the [AGPLv3 licence](LICENCE).  However, if you wish to use the GPMap commercially, please [reach out to us](https://gpmap.opengwas.io/contact.html)