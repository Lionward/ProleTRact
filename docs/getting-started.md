# Getting started with ProleTRact

This guide takes you from the installation to a figure for your paper, in about 20 minutes. You need no data of your own and no programming, only a terminal to copy a few commands into.

![The welcome screen of ProleTRact](images/welcome.webp)

> [!NOTE]
> The pictures show version 2.2.0. If yours looks different, update it with `pip install --upgrade proletract`.

**Contents**

1. [What ProleTRact shows](#1-what-proletract-shows)
2. [Install and start](#2-install-and-start)
3. [Get example data](#3-get-example-data)
4. [Look at one sample](#4-look-at-one-sample)
5. [Read one repeat](#5-read-one-repeat)
6. [Check the quality](#6-check-the-quality)
7. [Compare with a population](#7-compare-with-a-population)
8. [Explore a cohort](#8-explore-a-cohort)
9. [Somatic changes](#9-somatic-changes)
10. [Save figures, tables and reports](#10-save-figures-tables-and-reports)
11. [Use your own data](#11-use-your-own-data)
12. [When something does not work](#12-when-something-does-not-work)

## 1. What ProleTRact shows

A **tandem repeat** is a short piece of DNA, the **motif**, that is repeated many times in a row, such as `CAGCAGCAG…`. The number of copies differs between people. At some genes, too many copies cause a disease: from 36 copies of CAG in *HTT*, for example, Huntington disease can develop.

[TandemTwister](https://github.com/Lionward/tandemtwister) measures these repeats in long-read data and writes a VCF file. ProleTRact opens that file and shows, for every repeat:

- how long each allele is and which motifs it is made of,
- whether its size is in the normal, intermediate or pathogenic range,
- how common that size is in the population.

A few words that you will meet:

| Word | Meaning |
|---|---|
| Locus | One repeat at one place in the genome |
| Allele | One of the two copies of a locus, one from each parent |
| Unit | One copy of the motif |
| Interruption | Sequence inside the repeat that is not a copy of a motif, or not of the disease motif |
| Catalog locus | A repeat that is known to cause a disease, from [STRchive](https://strchive.org) |

## 2. Install and start

You need Python 3.10 or newer, on Linux or macOS.

```bash
pip install proletract
proletract
```

ProleTRact opens in your browser at <http://localhost:8502>. Your files are read on the computer where ProleTRact runs and are not uploaded. Press Ctrl+C in the terminal to stop it.

**On a server:** start it there with `proletract --no-browser`. Then connect from your own computer with `ssh -L 8502:localhost:8502 you@server` and open <http://localhost:8502>. The paths you type are paths on the server.

### From a clone

This needs [Node.js](https://nodejs.org) 16 or newer. The app then opens at <http://localhost:3000>.

```bash
git clone https://github.com/Lionward/ProleTRact.git
cd ProleTRact
pip install -r requirements.txt
./run.sh --open
```

## 3. Get example data

This command simulates a cohort of 60 people, with some disease expansions among them. It takes a few seconds.

```bash
python -m proletract.tools.simulate_cohort --out sim_cohort --n-samples 60 --meth
```

You now have a folder `sim_cohort`:

| Path | Content |
|---|---|
| `sim_cohort/reads` | One VCF file per person |
| `sim_cohort/assembly` | The same people, with one VCF file per haplotype |
| `sim_cohort/truth.tsv` | The true size of every allele, to check what you see |

The people are not real. A real sample (HG002) and a somatic example are in the folder [`test_vcfs`](../test_vcfs) of this repository.

## 4. Look at one sample

1. Choose **Single sample** in the sidebar.
2. Click **Browse** and pick `sim_cohort/reads/SIM0027.vcf.gz`, or type its full path.
3. Click **Load VCF**.

![The overview of one sample](images/overview.webp)

The **Overview** shows every catalog locus of this person. Each dot is one allele. The further right it is, the closer it is to the size that causes disease. Dots right of the dashed line are in the pathogenic range: here *ATXN1*, *ATXN7*, *FMR1* and *RFC1*.

The text above the plot counts only three. *RFC1* disease is recessive, so one long allele alone makes a carrier. ProleTRact takes the inheritance into account.

**Click a dot** to open that locus. To find any other one, press <kbd>⌘K</kbd> (<kbd>Ctrl</kbd>+<kbd>K</kbd> on Linux) and type a gene, a disease or a position such as `chr4:3,074,876`.

![Searching for a disease](images/search.webp)

## 5. Read one repeat

Search for `ATXN1` and press Enter.

![The locus page of ATXN1](images/locus.webp)

**From top to bottom:**

- **The header** gives the result. Allele 1 has 35 units and is normal. Allele 2 has 81, and from 39 on the size is pathogenic. *AD* means autosomal dominant: one long allele is enough.
- **Allele size in context** compares both alleles with the genomes in gnomAD. The grey bars are the sizes seen there, on a log scale, so rare sizes stay visible. The red area is the pathogenic range.
- **Allele structure** shows what the alleles are made of.

![The structure of the ATXN1 alleles](images/tracks.webp)

Each colour is one motif. Equal copies in a row are drawn as one block, so ×12 stands for 12 copies. All rows have the same scale, so a longer bar is a longer allele.

This picture tells more than the size. The reference and allele 1 have two interruptions (`ATG`, green), and allele 2 has only one. Interruptions often keep a repeat stable, so their loss matters.

To see more detail, use the slider, or click **Bases** to read the sequence. Point at a block for its position. This is *FMR1* in HG002:

![Single bases of FMR1](images/bases.webp)

Further down, the **Interpretation** gives the numbers behind the colours:

![The interpretation table](images/interpretation.webp)

| Column | Meaning |
|---|---|
| Units | Size in copies of the disease motif, interruptions included, as in clinical reports |
| vs. threshold | Distance to the smallest pathogenic size |
| Longest pure run | Most copies in a row without an interruption |
| Purity | Share of the repeat that is the disease motif |
| Population | Percentile in gnomAD: p89 means longer than about 89 % of the alleles there |

> [!IMPORTANT]
> ProleTRact is for research. Confirm any finding with a validated test before it is used for a patient.

**What the colours mean:** green, amber and red always stand for normal, intermediate and pathogenic, or for quality. Motifs have their own colours, and purple marks what is selected.

### See the reads

An allele is a summary of many reads. To judge it yourself, open `test_vcfs/tt_v0.8.1/HG002_reads_v0.8.1.vcf.gz` from this repository, search for `HTT` and choose **Reads** above the locus.

![The reads of the HTT alleles](images/readview.webp)

The thick row is the allele, and each thin row below it is one read. Here nearly all reads agree with their allele, so the call is safe. Look closer when the lengths of the reads vary a lot, or when two groups of lengths share one allele. With ONT reads, the badge *Merged* at the top tells you that TandemTwister made two such groups one allele on purpose.

The last groups, if there are any, are reads that were not used, and reads that end inside the repeat. The true allele can be longer than a read that ends inside it.

For your own data, run TandemTwister (version 0.8.1 or later) with `-rs true`. The files get much larger, so do this for a panel of repeats, not for a whole genome.

## 6. Check the quality

Open **Sample QC** before you trust a surprising result. This is the real sample HG002:

![Quality of the HG002 sample](images/qc.webp)

- **Call rate:** the share of loci that could be measured.
- **Read support:** alleles with fewer than 8 reads are drawn in amber. Treat their sizes with care.
- **Sex check:** whether the data fit the sex given to TandemTwister. It needs enough loci on chrX or chrY.

## 7. Compare with a population

Is an allele unusual among people measured in the same way?

1. Click **Compare with a population** in the sidebar and choose the folder `sim_cohort/reads`.
2. Open *ATXN1* again and choose **Population** above the locus.

![ATXN1 of one sample among 59 others](images/population.webp)

Each dot is one allele of another person, and the black lines are your sample. The long allele (81) is longer than every other one; the next has 47. Your sample is left out of its own comparison.

The population must be measured at the same loci as your sample. The sidebar shows how many they share.

## 8. Explore a cohort

1. Choose **Cohort from reads** in the sidebar.
2. Pick the folder `sim_cohort/reads` and click **Load cohort**.
3. Search for `ATXN1`.

![ATXN1 in the whole cohort](images/cohort.webp)

You see every allele of the cohort. Click a dot to follow that person. **Rows** splits the plot by ancestry or sex, and below are the carriers, the unusual alleles and the motifs of every allele.

**Outlier scan** looks for unusual alleles at every catalog locus at once. It is the fastest way to find the people worth a closer look:

![The outlier scan](images/outliers.webp)

**Trios** compares children with their parents and lists the repeats that changed. In this family, a *DAB1* allele grew from 16 or 17 units to 45:

![Parent to child transmission](images/trios.webp)

## 9. Somatic changes

Some repeats keep growing during life, so cells of one person differ. If you ran `tandemtwister somatic`, ProleTRact finds its result files next to the VCF and adds a **Somatic** tab. To try it, open `test_vcfs/tt_v0.6.0/simulated/HG002_sim_v0.6.0.vcf.gz` from this repository (simulated values).

![Somatic mosaicism in one sample](images/somatic.webp)

Purple dots are repeats where more reads changed than sequencing errors explain. Click one to see the length in every read:

![Read lengths at HTT](images/reads.webp)

## 10. Save figures, tables and reports

Click **Figure** next to any allele plot.

![Saving a figure](images/figure.webp)

Choose the size (one column, full page or slide). **SVG** stays sharp and can be edited in Inkscape or Illustrator. **PNG** has 300 dpi. If you are zoomed in, you can save only that part.

### Many at once

**Export** at the top saves many files in one ZIP: figures, a table with all sizes and sequences, and reports.

![Exporting many figures](images/export.webp)

1. Choose the loci: everything outside the normal range, all disease loci, your bookmarks, or a list of genes such as `HTT, FMR1`.
2. In a cohort, choose the samples. **Only samples outside the normal range** leaves out everyone else.
3. Choose the files and click **Export**. If something could not be made, `left_out.txt` in the ZIP gives the reason.

### Other results

| You want | Where |
|---|---|
| A summary of one sample to print or save as PDF | Overview → **Report** |
| All loci of a sample as a table | Overview → **TSV** or **CSV** |
| One locus as text | Interpretation → **Copy summary** |
| The alleles of a cohort at one locus | Cohort → **CSV** or **Export** |

To come back later, save a **bookmark** (one locus) or a **session** (the open files and the locus) at the top. Both are kept in your browser. For evening work or a dark room, the moon at the top right switches to dark mode:

![The dark theme](images/dark.webp)

## 11. Use your own data

ProleTRact reads VCF files written by TandemTwister. They must be compressed and indexed:

```bash
bgzip my_sample.vcf
tabix -p vcf my_sample.vcf.gz
```

It also reads the VCF files of [TRGT](https://github.com/PacificBiosciences/trgt) (1.0 or newer), as TRGT writes them: no sorting or index is needed. Keep the `.spanning.bam` file next to the VCF to see the reads.

VCF files of LongTR, STRdust, ATaRVa, STRkit, TREAT, vamos, Straglr, inquiSTR (`call --vcf`), HipSTR, ExpansionHunter and GangSTR open the same way. For ExpansionHunter, keep `<prefix>_realigned.bam` next to `<prefix>.vcf` to see the reads. Not every tool writes the bases of the alleles: the locus page says what is missing, and the [README](../README.md#input-requirements) has a table.

| Data | What to choose |
|---|---|
| One file | **Single sample** |
| A folder with one file per person | **Cohort from reads** |
| A folder with `name_h1.vcf.gz` and `name_h2.vcf.gz` | **Cohort from assemblies** |

To split a cohort by ancestry or sex, or to analyse trios, put a tab-separated file `cohort.tsv` in the folder. Only `sample` is required:

```text
sample	vcf	superpopulation	sex	family	father	mother
child1	child1.vcf.gz	EUR	female	FAM1	dad1	mum1
dad1	dad1.vcf.gz	EUR	male	FAM1		
mum1	mum1.vcf.gz	EUR	female	FAM1		
```

## 12. When something does not work

| Problem | Solution |
|---|---|
| The file is not found | Type the full path, beginning with `/`. On a server, it is the path on the server. |
| The file cannot be loaded | It must end in `.vcf.gz` and have its index next to it (see [above](#11-use-your-own-data)). |
| A gene is “not in this data” | It is in the catalog, but was not measured in your file. Add its region to the BED file for TandemTwister. |
| A gene is not found at all | Names work for catalog loci only. Search other loci by position. |
| The population shows nothing | It was measured at other loci. Use the same BED file for both. |
| Port 8502 is in use | Start with `proletract --backend-port 8600`. |

Keyboard: <kbd>⌘K</kbd> or <kbd>/</kbd> searches, <kbd>←</kbd> and <kbd>→</kbd> move between loci, <kbd>?</kbd> shows all shortcuts.

Still stuck? [Open an issue](https://github.com/Lionward/ProleTRact/issues). The [README](../README.md) covers the details of every analysis.

---

If ProleTRact helps your research, please cite [Al Raei *et al.*, NAR Genomics and Bioinformatics 2026](https://doi.org/10.1093/nargab/lqag096).

<sub>The pictures are made by [`take_screenshots.mjs`](take_screenshots.mjs) from the example data.</sub>
