# TandemTwister v0.4.0 test VCF

`HG002_pathogenic_v0.4.0_meth.vcf.gz`: HG002 (GIAB, ONT 30x slice), 73 pathogenic
catalog loci (`pathogenic_loci.tt.bed`), genotyped with

    tandemtwister germline -b HG002...cram -r GRCh38_no_alt_analysis_set.fasta \
        -m pathogenic_loci.tt.bed -s 1 -sn HG002 -rt ONT -t 8 -meth true

Useful checks: HTT chr4:3074876-3074933 is 24/17 CAG; FMR1 chrX:147912049-147912111
is 29 GCG units, hemizygous (male), mean 5mC 0.286.
