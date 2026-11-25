TODO: Next time we ingest some data, clean up this directory, and also document how it's done.

It's not going to be a totally streamlined process, but can be broken into steps (like the ukb.ppp pipeline)

The probe positions in the ukb.ppp `.flist` (and so the `.epi` files) were GRCh37, while the SNPs were GRCh38.
`ukb.ppp.pipeline/05.lift.epi.to.grch38.sh` lifts the `.epi` probe positions to GRCh38 (originals kept as `*_backup.epi`).
Check the build of the probe positions as well as the SNPs for any new BESD source.