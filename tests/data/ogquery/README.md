# ogquery test Store Release

`hybrid_observed.tar.gz` is the `tests/contract/releases/hybrid_observed` Store Release from ogquery v0.16.0
(https://github.com/opengwas/ogquery, GPL-3.0-only, copyright University of Bristol), without its `overview.html`.
It is format 0.3.0, GRCh38, hybrid layout, observed values only, with two analyses (`trait_a`, `trait_b`) of 400
variants each on chr1:1,000-499,000. The variants are synthetic.

It is one archive because a release is ~170 small files. `tests/testthat/unit/helper_unit.R` unpacks it into the test
session's temporary folder. To replace it with another release, from the folder that holds `hybrid_observed/`:

```bash
tar --sort=name --mtime=2026-01-01 --owner=0 --group=0 --numeric-owner -cf - hybrid_observed | gzip -9n \
  > hybrid_observed.tar.gz
```
