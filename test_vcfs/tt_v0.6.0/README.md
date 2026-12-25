# TandemTwister v0.6.0 test files

## real_example/ (real TandemTwister v0.6.0 output)

These come from TandemTwister's own test data (`test/example.bam`, `test/ref_test.fa`, `test/example_tr_regions.bed`):

    tandemtwister somatic  -b test/example.bam -r test/ref_test.fa -m test/example_tr_regions.bed -o ex  -sn test -rt CCS -s 0 -mol -t 4
    tandemtwister germline -b test/example.bam -r test/ref_test.fa -m test/example_tr_regions.bed -o exg -sn test -rt ONT -s 0 -mol true -t 4

- `ex.*`: somatic run (VCF, `.somatic.tsv.gz`, `.error_model.tsv`). The run has too few regions to learn the sequencing errors, so every copy is `not_phased` or `few_reads`.
- `exg.*`: germline run with the molecule table (`.molecules.tsv.gz`). The somatic run got `-mol` without a value, so it wrote no molecule table; the germline run used `-mol true`. Its VCF has `NOT_SPANNING`.

## simulated/ (SIMULATED, v0.6.0 layout)

`HG002_sim_v0.6.0.*` was simulated from `../tt_v0.4.0/HG002_pathogenic_v0.4.0_meth.vcf.gz`, plus 24 homopolymer loci from the GRCh38 reference.

The read lengths, statuses, p and q values, the molecule table, `NOT_SPANNING` and `HPM` are all made up. They are meant for testing the viewer and are not results. The files include:
- mosaic expansions at HTT, DMPK, FXN and ATXN3;
- every "probably not mosaic" status (like_other_copy, uneven_copies, both_copies, irregular);
- the not-tested statuses high_depth, no_model and few_reads;
- male chrX outside the PARs as one copy.
