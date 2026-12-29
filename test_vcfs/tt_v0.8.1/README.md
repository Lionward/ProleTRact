# TandemTwister v0.8.1 test files

`HG002_reads_v0.8.1.*` is real output for 7 disease loci (*HTT*, *ATXN1*, *ATXN7*, *DMPK*, *FMR1*, *FXN*, *RFC1*) of the reference sample HG002, from public PacBio PureTarget HiFi reads (GRCh38):

    tandemtwister germline -b HG002_puretarget.bam -r GRCh38.fa -m loci.bed -o HG002_reads_v0.8.1 -sn HG002 -rt CCS -s 1 -rs true -meth true -t 4

`-rs true` adds the sequence of every read to the table of the reads (`.molecules.tsv.gz`). ProleTRact shows them under Locus → Reads.

`HG001_ont_v0.8.1.*` is real output for 8 repeats of chr20 from public ONT reads of the reference sample HG001. 7 of them were changed by a model: `STM`, `STM_LEN` and `STM_DP` (two alleles made one by the stutter model), `HPM_RUNS` (run length set by the homopolymer model). `HG001_ont_models_off.vcf.gz` has the same repeats with `-stm false -hpm false`, to compare the two in ProleTRact (Compare runs). The models learn from all repeats of a run, so both files were cut from a run with 800 repeats:

    tandemtwister germline -b HG001_ont.bam -r GRCh38.fa -m chr20.bed -o HG001_ont_v0.8.1 -sn HG001 -rt ONT -s 0 -rs true -t 3
