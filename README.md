<div align="center">
  <img src="https://raw.githubusercontent.com/bhagavadgitadu22/theBIGbam/master/thebigbam/static/LOGO.png" alt="image" width="400" />

</div>

TheBIGbam is a **genome browser** and **alignment viewer** designed for massive metagenomic and metatranscriptomic datasets. 

It enables compression and visualization of **large genomic annotation (GenBank)** and **alignment files (BAM)**. It supports the generation of alignments with **explicit circular-genome mapping**.

Built with **Rust** for fast BAM processing and **Python + Bokeh** for interactive visualization.

See the [changelog](CHANGELOG.md) for changes in each release.

---

# Table of contents

- [Installation](#installation)
  * [Check installation succeeded](#check-installation-succeeded)
- [Main usage](#main-usage)
  * [Quick usage with HK97 test data](#quick-usage-with-hk97-test-data)
  * [Database computation](#database-computation)
    + [What input files do I need?](#what-input-files-do-i-need)
      - [Alignment files](#alignment-files)
      - [Annotation files](#annotation-files)
    + [Which features can I calculate?](#which-features-can-i-calculate)
    + [Database compression](#database-compression)
    + [Metrics computed per contig/MAG and per sample](#metrics-computed-per-contigmag-and-per-sample)
  * [Parallelisation](#parallelisation)
  * [Visualization](#visualization)
    + [Serving from a remote server](#serving-from-a-remote-server)
    + [Web interface overview](#web-interface-overview)
      - [One Sample mode](#one-sample-mode)
      - [All Samples mode](#all-samples-mode)
      - [MAG view](#mag-view)
      - [Plotting](#plotting)
      - [Adaptive resolution rendering](#adaptive-resolution-rendering)
      - [Plotting reads alongside alignment summaries](#plotting-reads-alongside-alignment-summaries)
  * [Mapping](#mapping)
    + [Mapping with circular genome support](#mapping-with-circular-genome-support)
- [Additional utilities](#additional-utilities)
  * [Extending annotation files](#extending-annotation-files)
  * [Database maintenance](#database-maintenance)
  * [Exporting data](#exporting-data)
  * [Inspecting data](#inspecting-data)
  * [Analyse data](#analyse-data)
- [Getting help](#getting-help)
- [Citing theBIGbam](#citing-thebigbam)

---

# Installation

If you have conda installed on your computer, you can directly install theBIGbam with its dependencies (samtools, minimap2 and bwa-mem2 for mapping commands and blast for repeat detection):

```sh
conda create -n thebigbam -c conda-forge -c bioconda thebigbam
```

Alternatively, you can first install the dependencies in a python 3.10 environment before installing theBIGbam via pip:

```bash
conda create -n thebigbam -c conda-forge -c bioconda python=3.10 samtools=1.23 minimap2=2.30 bwa-mem2=2.3 blast=2.17
conda activate thebigbam
python3.10 -m pip install thebigbam
```

In the example we used conda, but the dependencies can be installed using any package manager (e.g. `apt` on Linux, `brew` on macOS) or from the binaries provided on their respective websites. If you do not plan to use the per-sample mapping command, `samtools`, `minimap2`, and `bwa-mem2` are optional. If you do not need to detect within-contig repeats (for instance to find DTR/ITR), `blast` is optional.

To install the latest version directly from GitHub, follow [the developer's guide](docs/DEVELOPERS_NOTE.md).

## Check installation succeeded

Check main command works:

```bash
thebigbam -h
```

You should see the list of commands available with theBIGbam appear. You can see the help for any function with `thebigbam <function_name> -h`.

Then you can download the tests directory from the git repository to assess your installation:

```bash
git clone --filter=blob:none --sparse https://github.com/bhagavadgitadu22/theBIGbam
cd theBIGbam
git sparse-checkout set tests
```

Then check the calculate command works:

```bash
thebigbam calculate \
 -g tests/HK97/HK97_GCF_000848825.1_pharokka.gbk \
 -b tests/HK97/ \
 -o tests/HK97/test.db
```

Finally visualize interactively the test data:

```bash
thebigbam serve --db tests/HK97/test.db --port 5006
```

Open browser to http://localhost:5006 to see the visualization. If working from a remote server, see the [Visualization](#visualization) section.

---

# Main usage

TheBIGbam consists of 3 main steps: 

- (optional) Generation of alignment files for your samples with or without circular-genome support
- Generation of a DuckDB database summarizing your genomic and mapping files with Rust
- Interactive visualization of the DuckDB database content using Python and Bokeh

## Quick usage with HK97 test data

```sh
# only available if you downloaded the mapping dependencies
thebigbam mapping-per-sample \
  -r1 tests/HK97/HK97_R1_illumina.fastq.gz \
  -r2 tests/HK97/HK97_R2_illumina.fastq.gz \
  -a tests/HK97/HK97_GCF_000848825.1.fasta \
  --circular -o tests/HK97/HK97_illumina_circular.bam

thebigbam calculate \
  -b tests/HK97 \
  -g tests/HK97/HK97_GCF_000848825.1_pharokka.gbk \
  -m coverage,misalignment \
  -o tests/HK97/HK97.db

thebigbam serve --db tests/HK97/HK97.db --port 5006
```

For more complex examples see [the usage page](docs/USAGE.md). It covers large-scale datasets, MAG collections and live databases that are regularly updated.

## Database computation

`thebigbam calculate` command converts large BAM files and associated annotated assemblies into a compact, queryable DuckDB database. The command can be performed either independently per contig or jointly across grouped contigs (e.g., MAGs, Metagenome-Assembled Genomes), allowing flexible analysis at different genomic aggregation levels.

Example command to compute the database for a single sample containing paired-end short reads mapped to the reference genome of phage HK97:

```sh
thebigbam calculate -t 4 \
-b tests/HK97 \
-g tests/HK97/HK97_GCF_000848825.1_pharokka.gbk \
-m coverage,misalignment \
-o tests/HK97/HK97.db
```

For more complex examples see [the usage page](docs/USAGE.md).

### What input files do I need?

You need to provide at least one of the following: 

- BAM mapping files (`-b`)

- GenBank annotation files (`-g`)

If only annotation files are provided, contig-level data (annotations, GC content, repeats) are calculated without any sample-level mapping features. 

If only BAM files are provided, assembly files of contigs (FASTA format) can be supplied with `-a` to allow the computation of sequence-dependent, mapping-derived features.

By default, `thebigbam calculate` is run independently per contig. When using `--view mag` with multiple MAGs, the path provided to `-g` or `-a` must be a directory containing one file per MAG; the contig membership of each MAG is inferred from these files. When using `--view mag` for a single organism, to visualize the entire organism on the same plot (see the [MAG track image](docs/USAGE.md#exploration)) and compute metrics at the MAG level, `-g` and `-a` can instead point directly to a single file describing that organism.

#### Alignment files

**Parameter:** --bam_files DIRECTORY, short-version -b

`theBIGbam calculate` **will use all the alignments provided: if you want to filter your mappings you should do it beforehand**. You can use the dedicated options if mapping in theBIGbam (see the [Mapping](README.md#mapping) section), or you can do it with any tool you like (samtools, `coverm filter`).

Your mapping files need to be **sorted BAM files with MD tags**. If you have mapping files but not in the right format, you can format them using `thebigbam format-mapping` utility or SAMtools:

```bash
# to convert a SAM/BAM file in a sorted BAM file
samtools view -bS example.sam | samtools sort -o example.sorted.bam

# to add an index file to your BAM file
samtools index example.sorted.bam

# to add MD tags to your BAM file 
# you also need the fasta file used during the mapping step
samtools calmd -b example.sorted.bam ref.fasta > example.sorted.md.bam
```

Is equivalent to:

```shell
thebigbam format-mapping -i example.sam -a ref.fasta -o example.sorted.md.bam
```

Alternatively, you can produce your alignment files directly in theBIGbam as specified in the [Mapping](#mapping) section.

#### Annotation files

**Parameter:** --genbank FILE or DIRECTORY, short-version -g

Annotation files should be in GenBank (`.gbk`, `.gbff`, `.gb`) or GFF3 (`.gff`, `.gff3`) format, made with the tool of your choice: bakta for bacteria, pharokka or phold for phages, eggnog-mapper for eukaryotes, etc.

Examples of commands to generate such annotations are available in [the usage page](docs/USAGE.md).

### Which features can I calculate?

**Parameter (optional):** --modules COMMA-SEPARATED LIST, short version -m

**When BAM files are provided**, theBIGbam performs fast Rust-based computations on them to extract relevant values. Individual read information is discarded in favor of lightweight per-position averages for each contig in each sample. 

Six mapping-derived modules are available:

- **Coverage**: computes per-position coverage for primary, secondary, and supplementary reads, as well as the mapping quality (MAPQ)
- **Misalignment:** computes per-position number of clippings, insertions, deletions and mismatches
- **RNA:**  computes per-position number of splicings (necessitates alignment files made with RNA-seq aligners like STAR or HISAT2)
- **Long-reads:** computes per-position average length of reads
- **Paired-reads:** computes per-position average insert size of reads along with the number of incorrect pair orientations (non-inward pairs, mates unmapped or mapping or another contig)
- **Phage termini:** compute per-position coverage for primary-reads starting with an exact match (a short clipping < 5 bp is tolerated). Among those reads, the number of mapped reads starting and ending is computed. **This module requires sequences** to be provided to find terminal repeats

Both `--view contig` and `--view mag` default to **coverage,misalignment**. Enable `rna`, `longreads`, `pairedreads`, or `phagetermini` explicitly with `-m`. An explicit module list replaces the defaults.

**Important precision:** Except for the Misalignment module, the RNA module and the read starts/ends of the Termini module, coverage tracks are not CIGAR/MD-aware: **we monitor "how many reads span this position" and not "how many reads truly match at this position"**. That means mismatches and deletions still count as covered. CIGAR N spans (splices) are subtracted though.

**When sequences are provided**, the **Genome** module is computed. It calculates GC content and GC skew. Blast can be allowed to find sequences shared within the references (`--blast none` by default). Annotations (e.g. positions of the coding sequences and their functions) are also saved when available (GenBank file provided).

A more detailed explanation of the modules and the features it contains is available in [the features section](docs/FEATURES.md).

General repeat/similarity analysis is optional and **off by default**: enable `--blast all` for global all-versus-all across the reference collection in either view. Use `--blast mag` for repeats and similarities only within each MAG. BLAST is not recommended for large datasets; if needed for a large MAG dataset, prefer `mag` to explicitly restrict the scope. This can be slow on large datasets and is unnecessary for coverage and misalignment. Use `--blast termini` for candidate terminal-repeat searches. The default `--blast none` launches no searches; compatible stored evidence can still be used. `--blast all` supplies terminal evidence from general results without additional candidate searches.

### Database compression

**Parameters (optional):** --min_aligned_fraction, --min_coverage_depth, --coverage_percentage, --min_occurrences, --variation_percentage

Discarding the reads to only keep the main features of the mappings (like the coverage per position) already allows the DuckDB database to be way lighter than the original BAM file. The database itself is also structured to be as light as possible. 

First, the database is organised per contig per sample (qualified as a contig/sample pair thereafter). Only pairs relative to a contig present in a sample are stored in the database. The definition of a presence can be tweaked via two parameters: 

- **--min_aligned_fraction** controls the minimum percentage of positions that received reads (default 50%, meaning a contig is considered present only if more than half of it received reads). In MAG view, **--min_aligned_fraction** applies to the MAG instead of each contig.

- **--min_coverage_depth** sets the minimum mean coverage depth required for contig inclusion (default 0, i.e. disabled — set to e.g. 5 to filter out contigs with very low depth that produce noisy signals). In MAG view, **--min_coverage_depth** applies to the MAG instead of each contig.

To further reduce the size of the database, values per feature are filtered rather than saving all positions. The type of compression depends on the type of plots:

- Only positions with values above a defined percentage of the local coverage are retained for Bar plots (Misalignment and Phage termini module except for "Coverage reduced" feature). For each position, values are compared to the local coverage and discarded if they fall below the **--coverage_percentage** threshold (default 10%), ensuring that only meaningful peaks are preserved. In addition, an event must occur more than **--min_occurrences** to be considered (default 2).

- Dense features (coverage, MAPQ, insert sizes, read lengths) can optionally be smoothed using **--variation_percentage** (default 0, disabled). Consecutive positions within this percentage of each other are collapsed to the same value, substantially reducing database size. The minimum and maximum values within each run are tracked, and a new entry is created when the range of values in the run exceeds a threshold relative to the smallest absolute value, defined as:
  
  $\text{max}(\text{run}) - \text{min}(\text{run}) > r \times \text{min}(\text{run})$
  
  Where r is the **--variation_percentage**. This mode produces significantly smaller databases at the cost of per-position precision, making it suitable for visualization and long-term storage when storage space is limited. In our experience, setting **--variation_percentage** to 50% reduces the database size by an additional factor of approximately two.

The output is a DuckDB database that is typically **10-100 times smaller** than the original BAM files while retaining the essential characteristics of the mapping data. When using **theBIGbam** only for annotation files, the main objective is visualization, as the output database is typically similar in size to the original file.

To understand better what is lost during `thebigbam calculate`, see [the compression section](docs/COMPRESSION.md). To understand how the resulting databases are organised, see [the database structure section](docs/DATABASE_STRUCTURE.md).

### Metrics computed per contig/MAG and per sample

In addition to per-position information, summary metrics are computed and stored in the database per contig, per sample and per contig–sample pair. In the MAG view, metrics relevant at the MAG level are computed twice: once at the contig level and once at the MAG level.

These metrics combine the per-position values into average values like the coverage mean to help identify informative contig–sample pairs without requiring specific hypotheses.

Metrics belong to several categories: 

- **Contig/MAG** metadata
- **Sample** metadata
- **Presence detection** (also available for MAGs)
- **Misassembly** (also available for MAGs)
- **Microdiversity** (also available for MAGs)
- **Side misassembly**
- **Topology**
- **Phage termini**

A description of all metrics is available in [the metrics section](docs/METRICS.md).

## Parallelisation

Using multiple threads during theBIGbam calculation (`--threads` option) substantially improves performance while read processing remains the main bottleneck. However, beyond a certain number of threads (around 16 in my experience), performance gains become limited because writing to the DuckDB database becomes the dominant bottleneck. Since database writing is currently single-threaded, we recommend using around 16 CPU cores. Additional cores are unlikely to provide substantial speed improvements.

## Visualization

Once the database has been computed, it can be visualized interactively using `thebigbam serve` command. This starts a local web server that hosts the interactive plots.

Example command:

```bash
thebigbam serve --db tests/HK97/HK97.db --port 5006
```

### Serving from a remote server

If calculating and serving the database from a remote machine without graphical interface, you can use SSH port forwarding to access the visualization on your local machine. 

For example, if your remote server is `remote.server.com` and you want to forward port `5006`, you can run the following command on your local machine:

```bash
ssh -N -L 5006:localhost:5006 user@remote.server.com
```

If running the job on a compute node, you first need to find which node your job is running on (e.g. node042) using `squeue -u $USER`, then tunnel through the login node to the compute node:

```bash
ssh -L 5006:node042:5006 user@cluster.address
```

### Web interface overview

When accessing the web server (http://localhost:5006), you will be presented with a web interface:  <img src="https://raw.githubusercontent.com/bhagavadgitadu22/theBIGbam/master/docs/images/VISUALIZATION.png" alt="image" width="800" />

</div>

#### One Sample mode

You are initially in the **One Sample** mode, which allows exploration of all computed features for a single sample. Several sections on the left panel control what is plotted:

- **Filtering**: Only pairs of contig/samples matching the selected filters are available in the **Contigs** and **Samples** sections. For instance, if the contig length filter is set to >10 kbp, only contigs longer than this threshold will appear in the **Contigs** section, and only samples containing at least one such contig will appear in the **Samples** section. To consult the list of filters available have a look at [the filtering page](docs/METRICS.md). The button **APPLY FILTERS** becomes available when adding filters: you can click it to update the available contig/samples pairs.

- **Contigs**: Select the contig you want to explore. If annotations were provided when creating the database, a gene map can be plotted: users can choose which features to include on the map and customize their colors and labels using information stored in the database (the gene category for instance). In addition, if sequence data was provided when creating the database, genomic features can be selected for plotting: repeats within contigs (and within MAGs in MAG view), GC content, GC skew

- **Samples**: Select the sample you want to explore

- **Variables**: Select the features to plot. You can either use the checkboxes to select all features from a module or click individual features within a module

- **Plotting parameters**: You can customize several aesthetic aspects of the plots: [adaptive resolution parameters](#adaptive-resolution-rendering), heights of the genomic feature tracks and mapping-derived plots, MAG and sample parameters to order the MAG contigs and sample plots

Finally, click **APPLY** to visualize the requested features for the selected contig and sample. 

#### All Samples mode

**All Samples** mode enables comparison of a specific feature across multiple samples. Compared to the **One Sample** mode, the **Samples** section is omitted, and only a single feature can be selected in the **Variables** section (e.g. mismatches on the figure above).

The order of plots (one plot per sample) can be customized in the **Plotting parameters** section under **Sample parameters**. Samples can be sorted by any sample-level metric.

#### MAG view

For a database computed with `--view mag`, a **MAGs** section is added to the visualization. Users can select a MAG of interest and then choose a contig from this MAG in the **Contigs** section.

The MAG and contig filters in the Filtering panel affect the list of MAGs displayed in the **MAGs** section. Only MAGs containing at least one contig passing the contig filters are included in the MAG list. Only contigs belonging to a MAG passing the MAG filters are included in the contig list.

Plots can be generated in the standard contig-based view or in **MAG view**, which displays an entire MAG at once. In **MAG view**, an additional MAG track is shown above the plots to indicate which contigs are currently being visualized (see [Use case 3](docs/USAGE.md#use-case-3-large-dataset-3000-mags-192-samples) for an example). Points can be added to the MAG track to mark the positions of specific genomic features, allowing them to remain visible even when the view is too zoomed out to display the gene map. For example, a coloring rule can be defined to display red points at the locations of defense proteins within the MAG, as shown below:

![image](https://raw.githubusercontent.com/bhagavadgitadu22/theBIGbam/master/docs/images/MAG_TRACK.png)

By default, contigs are ordered from longest to shortest. This ordering can be changed by selecting any contig-level metric in the **MAG parameters** section under **Plotting parameters**.

#### Plotting

Genomic tracks are plotted at the top and mapping-derived features below. On the figure for instance, you can see the gene map, the sequence track and the codon track. Below are displayed the mismatch track for the samples in display (All Samples mode).

All plots leverage the full capabilities of Bokeh: you can pan, zoom, and hover over specific points to inspect local values. For Misalignment tracks, the dominant alternative sequences among the misaligned reads is displayed, in addition with the potential replacement codon for mismatches (for example a Glycine on the figure above).

Buttons in the top-right section allow you to disable pan, zoom, or hover interactions, reset the plots to their original state, and **export the current view as a PNG image**. 

In addition, the green button **SHOW SUMMARY** opens a new html page showing the characteristics of the contig, MAG, sample(s) in display along with the metrics computed per contig per sample for the contig and samples in display. 

Users can download this data via the blue buttons:

- **DOWNLOAD CONTIG METRICS**: Downloads the metrics relative to the contig in all samples in display

- **DOWNLOAD MAG METRICS**: Downloads the metrics relative to the MAG in all samples in display (only available for MAG-aware databases)

- **DOWNLOAD DATA**: Generates the command required to download all plotted data. This command has to be executed outside the browser to avoid browser-side lag

#### Adaptive resolution rendering

Sequences and contig annotations are only informative at small scales. By default:

- Sequences are displayed for windows ≤ 1 kbp
- Gene maps are displayed for windows ≤ 100 kbp
- Genomic and mapping-derived features are shown at full resolution for windows ≤ 10 kbp

These three thresholds can be modified in the **Plotting parameters** section, under **Max window size for plotting**.

For windows larger than these thresholds, genomic and mapping-derived features are displayed using binned data:

- For curve plots, the average value within each bin is shown
- For bar plots, the maximum value within each bin is shown to highlight the most critical regions

The binning resolution depends on the window size:

- Up to 100 kbp: 100 bp bins
- Up to 1 Mbp: 1 kbp bins
- Above 1 Mbp: 10 kbp bins

When zooming or panning, you need to re-click **APPLY** to refresh the plots with the current window size. For more information consult [the visualization section](docs/VISUALIZATION.md).

#### Plotting reads alongside alignment summaries

The `serve` command accepts a BAM file or a directory containing BAM files via `-b / --bam_files`. This allows individual reads to be visualized alongside alignment summaries, similarly to [IGV](https://igv.org/), helping investigate unusual mapping patterns that are difficult to interpret from summary statistics alone. 

BAM files should be the same as those used to populate the database, or at least retain the same filenames to ensure that each sample is correctly associated with its BAM file. BAM files can also be provided when serving a database containing no samples. In this case, the **Samples** list is automatically populated from the provided BAM files.

When BAM files are provided, a **Read plotting** section appears below the **Variables** section. This section provides several filters to select which reads mapped to a given reference in a given sample should be displayed. For example, on the figure below, we selected only long reads between 24 and 27 kbp because they exhibited an unusual mapping pattern: many reads had this specific length and nearly all of them aligned to the same start and end positions without covering the entire phage genome. 

![image](https://raw.githubusercontent.com/bhagavadgitadu22/theBIGbam/master/docs/images/VISUALIZATION_READS.png)

As with the gene map, custom coloring rules can be defined for individual reads. In addition, discrepancies between reads and the reference sequence can be highlighted, including **deletions, insertions, mismatches, and soft/hard clippings**.

To avoid overcrowding the plots, a maximum of **1,000 reads** are randomly subsampled by default. This limit can be adjusted in the **Plotting parameters** section, along with the overall read plot height and individual read height.

Read plotting is also available in **All Samples** mode and **MAG view**.

Unlike theBIGbam databases, which are designed for compact storage and efficient querying, directly accessing BAM files is more computationally expensive. Each query requires reading and decompressing the relevant portions of the BAM file to retrieve reads aligned to the selected reference. Consequently, read plotting is best suited for smaller datasets, as large BAM files can substantially slow down the interface. For larger datasets, theBIGbam's precomputed, position-level alignment summaries provide a much faster alternative for exploring mapping patterns.

## Mapping

TheBIGbam is not a read aligner: it relies on [minimap2](https://github.com/lh3/minimap2) or [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2) for alignment, applying minimal modifications to generate output compatible with `thebigbam calculate` command. `thebigbam mapping-per-sample` command produces sorted, indexed BAM files with MD tags. 

Default mapping uses minimap2 for short reads while keeping secondary and supplementary reads. The mapper preset of settings can be changed with the `--mapper` option:

- **minimap2-sr**: minimap2 with short-reads preset

- **minimap2-sr-secondary**: minimap2 short-read preset, but retains secondary alignments (default)

- **bwa-mem2**: BWA-MEM2 for short reads

- **minimap2-ont**: minimap2 with Oxford Nanopore preset

- **minimap2-pb**: minimap2 with PacBio CLR preset

- **minimap2-hifi**: minimap2 with PacBio HiFi preset

- **minimap2-no-preset**: minimap2 with no preset (advanced users, parameters can be provided using `--minimap2-params` instead)

Additional parameters can be provided to minimap2 and bwa-mem2 using the `--minimap2-params` and  `--bwa-params` options. Those parameters take precedence over the presets parameters if different values for the same parameter are provided.

In addition, alignments can optionally be filtered to retain only reads meeting a minimum identity threshold with the reference (`--min-read-percent-identity`) and a minimum aligned coverage threshold (`--min-read-aligned-percent`).

### Mapping with circular genome support

The `--circular` flag is a specificity of theBIGbam mapping allowing explicit circular genome support. To do that, each contig is duplicated prior to alignment, enabling seamless mapping across the junction. Artificial secondary and supplementary alignments arising from the duplication are removed, and reads are reassigned to their correct positions before output. This approach preserves consistent coverage at contig ends of circular genomes. 

Example command: 

```sh
thebigbam mapping-per-sample \
-r1 tests/HK97/HK97_R1_illumina.fastq.gz \
-r2 tests/HK97/HK97_R2_illumina.fastq.gz \
-a tests/HK97/HK97_GCF_000848825.1.fasta \
--circular -o tests/HK97/HK97_illumina_circular.bam
```

For more details on theBIGbam circular genome support, you can consult [the circular mapping page](docs/CIRCULAR_MAPPING.md).

---

# Additional utilities

## Extending annotation files

All annotations provided through annotation files are stored in the database during its creation. Therefore, you may want to enrich your annotation files with additional metadata before computing the database. This is done via:

```bash
thebigbam add-contig-annotations -g tests/HK97/HK97_GCF_000848825.1_pharokka.gbk --csv new_qualifiers.csv --match-by feature_type,ID --prefix toolX_ -o annotations_enriched.gbk
```

Where new_qualifiers.csv contains:

- Columns specified in `--match-by`, used to identify the features to update
- Additional columns corresponding to new qualifier–value pairs to add to matching features

```tsv
feature_type,ID,new_qualifier,new_qualifier2
CDS,TTVDVOOI_CDS_0006,butter,butter2
CDS,TTVDVOOI_CDS_0010,,butter3
```

In this example, the new file annotations_enriched.gbk will contain new annotations:

- The feature `TTVDVOOI_CDS_0006` receives the qualifiers `toolX_new_qualifier=butter` and `toolX_new_qualifier2=butter2`
- The feature `TTVDVOOI_CDS_0010` receives only `toolX_new_qualifier2=butter3`, as empty values are ignored

We recommend using `--prefix` to prepend a string (here `toolX_`) to the new qualifier names. This makes the new qualifiers easy to identify and helps avoid naming conflicts with the original qualifiers.

## Database maintenance

Consult [DATABASE_STRUCTURE.md](docs/DATABASE_STRUCTURE.md) to understand how theBIGbam databases are organised, and [DATABASE.md](docs/DATABASE.md) for instructions on reading and modifying the database after it has been created. You can add, remove, or list samples, contigs, and variables. You can also design more complex queries using SQL.

## Exporting data

Export any metric as a TSV matrix (with contigs as rows and samples as columns):

```bash
thebigbam export -d tests/HK97/HK97.db --metric Coverage_mean -o tests/HK97/coverage.tsv
```

Rarefaction can be performed prior to export to enable meaningful comparisons between samples with different sequencing depths. A fixed number of reads, bases, or read pairs is subsampled from each sample, and the resulting values for the selected metric are exported in the final matrix. Samples containing fewer reads or bases are excluded. The `--replicates` option allows this operation to be repeated multiple times, with the arithmetic mean of the resulting metric values exported for each contig/MAG in each sample. 

Rarefaction requires the sample metadata to reflect the total number of reads, bases, or read pairs per sample rather than only its mapped fraction. Incorrect values may occur when theBIGbam databases are generated from BAM files produced without `thebigbam mapping-per-sample` and from which unmapped reads have been discarded. In such cases, these values must be updated in the `Sample` table using the `thebigbam add-sample-metadata` utility (columns `Number_of_reads`, `Number_of_bases` and `Number_of_pairs`, see [How to manipulate theBIGbam databases after their creation?](docs/DATABASE.md)).

Conventional count-based rarefaction methods, commonly used in microbial community analyses of amplicon sequencing data, rely exclusively on feature abundance tables. In shotgun metagenomics, however, the genomic distribution of mapped reads is also important for establishing the presence of a contig or MAG. For this reason, theBIGbam reassesses the presence of each contig/MAG following subsampling by applying minimum coverage depth and aligned fraction thresholds. Contigs/MAGs that fail to meet either threshold (minimum coverage depth or aligned fraction) after rarefaction are considered absent and assigned a value of zero in the exported matrix. Nonetheless, theBIGbam estimates coverage depth and aligned fraction after rarefaction from the summary statistics stored in the database. Users requiring exact values must instead subsample their original sequencing reads or BAM files and rerun thebigbam calculate for each rarefaction replicate.

Rarefaction command example:

```bash
thebigbam export -d my_database.db \
    --metric Coverage_mean \
    --rarefy-reads 10000000 \
    --replicates 100 \
    --min_aligned_fraction 50 \
    --min_coverage_depth 10 \
    --seed 42 \
    -o rarefied_coverage.tsv
```

Run `thebigbam export -h` for further information, including the list of available export metrics.

## Inspecting data

Any per-position feature stored in the database can be exported as a TSV file using the `inspect` command. Example:

```bash
thebigbam inspect -d tests/HK97/HK97.db --contig NC_002167.1 --sample HK97_illumina_circular --feature coverage,mismatches > output.tsv
```

The output is a TSV with one row per run of consecutive positions sharing the same value, with columns: contig, sample, feature, position_start, position_end, and value. 

You can query multiple features, contigs or samples at once by providing comma-separated names. For databases computed with `--view mag`, use `--mag` instead of `--contig` to export all contigs belonging to a MAG at once (adds a mag column to the output). Contig-level features (e.g. gc_content, gc_skew, repeats) do not require `--sample`.

To inspect features at a coarser resolution, use `--zoom` (0 = 100 bp bins, 1 = 1 kbp, 2 = 10 kbp). To restrict the output to a specific region, use `--region` (e.g. --region 1000-2000 to get data between positions 1 kbp and 2 kbp).

Run `thebigbam inspect -h` to see the full list of options.

## Analyse data

Databases computed by theBIGbam contains a wealth of information that can be used in downstream analysis. Generic analysis scripts are available via the `analysis` command.

At the moment both scripts available serve to export per-CDS (Coding DNA Sequences) summaries from the database for gene-level comparative analyses:

- `cds-annotations` to export annotation information for all coding sequences:

```bash
thebigbam analysis cds-annotations --db tests/HK97/HK97.db --output cds_annotations.tsv
```

The output contains one row per CDS with coordinates, strand, GC content, and all qualifier fields found in the annotation file (product, function, etc.). Each gene is assigned a unique name following the pattern <contig_name>\_tbb\_<N>, numbered sequentially by start position.

- `cds-mapping-patterns` to export per-CDS mapping signals for each sample: 

```bash
thebigbam analysis cds-mapping-patterns --db tests/HK97/HK97.db --output cds_patterns.tsv
```

The output contains one row per (sample, CDS) pair, with:

- CDS coverage metrics (aligned fraction, median depth, etc.), 

- CDS misalignment metrics for mismatches, insertions, deletions, clippings (number of concerned positions in the CDS, etc.) 

- Additional metrics for mismatches: number of synonymous/non-synonymous positions, dN/dS ratio

Run `thebigbam analysis -h` to display the list of available analysis scripts. Run `thebigbam analysis <script_name> -h` to view detailed documentation for a specific analysis script, including a description of its outputs.

---

# Getting help

If meeting any problem using theBIGbam, please open an issue with:

- A clear description of the problem
- Your OS, Python version, and theBIGbam version (`thebigbam --version`)
- Any relevant error messages or log output

If a functionality is missing for your use case, open an issue to explain what you want to do and what features you envisioned to bridge the gap! And if you are motivated to code it yourself, you can have a look at the [developer notes](docs/DEVELOPERS_NOTE.md).

---

# Citing theBIGbam

If you use theBIGbam in your research, please cite this paper:

> Boutroux, M., Thomas, E., Chin, W. H., & Peter, H. (2026). theBIGbam: Compression and interactive exploration of large-scale sequencing alignments with circular mapping support. *Bioinformatics*, *42*(Supplement_2), btag459. https://doi.org/10.1093/bioinformatics/btag459

In addition, if you use the gene map visualization, do not forget to cite the amazing tool [DNA Features Viewer](https://edinburgh-genome-foundry.github.io/DnaFeaturesViewer/).

---

# In-depth documentation

- [On mapping with circular genome support](docs/CIRCULAR_MAPPING.md)

- [What features can theBIGbam compute?](docs/FEATURES.md)

- [What summary metrics can theBIGbam compute per contig/MAG/sample?](docs/METRICS.md)

- [How is the phage packaging assignment done? (TECHNICAL)](docs/PHAGE_PACKAGING.md)

- [More details about theBIGbam compression](docs/COMPRESSION.md)

- [How are theBIGbam databases structured?](docs/DATABASE_STRUCTURE.md)

- [How to manipulate theBIGbam databases after their creation?](docs/DATABASE.md)

- [More details about theBIGbam visualization](docs/VISUALIZATION.md)

- [How can I contribute to theBIGbam?](docs/DEVELOPERS_NOTE.md)
