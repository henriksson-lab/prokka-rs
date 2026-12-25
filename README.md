# prokka-rs

Rapid prokaryotic genome annotation — [Prokka](https://github.com/tseemann/prokka) rewritten in Rust.

prokka-rs annotates bacterial, archaeal, viral, and mitochondrial genomes by identifying features
(tRNA, rRNA, ncRNA, CRISPRs, CDS) and assigning functional labels via hierarchical database searches.

* 2026-05-16: improved documentation. crate relies on BLAST which still needs more translation audit. **not ready for use!**

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

- **Native gene prediction** via [prodigal-rs](https://github.com/henriksson-lab/prodigal-rs) (no external Prodigal binary needed)
- **Native BLAST searches** via [blast-rs](https://github.com/henriksson-lab/blast-rs)
- **Native HMM searches** via [hmmer-pure-rs](https://github.com/henriksson-lab/hmmer-pure-rs)
- **Library API** — use prokka-rs as a crate in your Rust code with input/output via variables
- All output files match the original Perl Prokka format

## Installation

```bash
cargo install prokka-rs
```

Or build from source:
```bash
git clone https://github.com/henriksson-lab/prokka-rs
cd prokka-rs
cargo build --release
```

## Quick Start

### CLI Usage

```bash
# Basic annotation
prokka-rs contigs.fna

# With custom output directory and organism details
prokka-rs --outdir mydir --prefix mygenome --genus Escherichia --species coli contigs.fna

# Fast mode (BLAST only, skip HMM searches)
prokka-rs --fast --cpus 8 contigs.fna

# Specify database directory
prokka-rs --dbdir /path/to/prokka/db contigs.fna
```

### Library Usage

```rust
use prokka_rs::{ProkkaConfig, Contig, annotate};
use std::path::Path;

// Load your sequences
let contigs = vec![
    Contig::new("seq1".to_string(), b"ATGAAACCC...".to_vec()),
];

let config = ProkkaConfig {
    kingdom: prokka_rs::config::Kingdom::Bacteria,
    ..Default::default()
};

let result = annotate(contigs, &config, None).unwrap();

for contig in &result.contigs {
    for feature in &contig.features {
        println!("{}\t{}\t{}\t{}",
            feature.seq_id,
            feature.feature_type,
            feature.start,
            feature.get_tag("product").unwrap_or(""));
    }
}
```

## Output Files

| Extension | Description |
|-----------|-------------|
| `.gff`    | Master annotation in GFF3 format (features + sequences) |
| `.fna`    | Nucleotide FASTA of input contigs |
| `.faa`    | Protein FASTA of translated CDS |
| `.ffn`    | Nucleotide FASTA of predicted transcripts |
| `.tbl`    | NCBI feature table |
| `.tsv`    | Tab-separated feature summary |
| `.fsa`    | Annotated FASTA for GenBank submission |
| `.gbk`    | GenBank flat file (requires tbl2asn) |
| `.txt`    | Annotation statistics |
| `.log`    | Execution log |

## Benchmarks

Compared against Prokka 1.15.6 (Perl) on Linux x86_64.
Rust binary compiled with `RUSTFLAGS="-C target-cpu=native" cargo build --release`.

### CDS prediction only (`--noanno`, 1 CPU)

| Input | Perl Prokka | prokka-rs | Speedup | CDS found |
|-------|------------|-----------|---------|-----------|
| plasmid.fna (57 KB) | 3.6s | 0.35s | **10x** | 63 (both) |
| genome.fna (6.7 MB) | 41.3s | 15.9s | **2.6x** | 6048 vs 6059 |

prokka-rs uses prodigal-rs natively (no subprocess, no BioPerl overhead).

### With BLAST annotation (`--fast`)

| Input | CPUs | Perl Prokka | prokka-rs | Speedup | Annotations |
|-------|------|------------|-----------|---------|-------------|
| plasmid.fna (57 KB) | 1 | 12.8s | 13.8s | 0.9x | 10 vs 11 |
| plasmid.fna (57 KB) | 8 | 7.5s | **2.7s** | **2.8x** | 10 vs 11 |

blast-rs uses the NCBI BLAST+ two-hit algorithm with thick backbone lookup
tables and rolling hash. Per-query speed is ~1.7x NCBI on small queries.
With 8 CPUs, queries are parallelized across threads via rayon.

prokka-rs finds 1 extra annotation because blast-rs doesn't yet implement
NCBI's composition-based statistics adjustment (comp_based_stats mode 2).
This causes one false positive that NCBI would filter. See TODO.md.

## Command Line Options

```
prokka-rs [OPTIONS] <INPUT>

General:
  --quiet       No screen output
  --debug       Debug mode: keep temporary files

Setup:
  --dbdir       Prokka database root folder
  --listdb      List all configured databases
  --setupdb     Index all installed databases
  --cleandb     Remove all database indices

Outputs:
  --outdir      Output folder
  --force       Force overwriting existing output folder
  --prefix      Filename output prefix
  --addgenes    Add 'gene' features for each 'CDS' feature
  --locustag    Locus tag prefix
  --compliant   Force Genbank/ENA/DDJB compliance
  --centre      Sequencing centre ID

Organism:
  --genus       Genus name [default: Genus]
  --species     Species name [default: species]
  --strain      Strain name [default: strain]
  --kingdom     Bacteria|Archaea|Viruses|Mitochondria [default: Bacteria]
  --gcode       Genetic code / Translation table

Annotations:
  --proteins    FASTA file of trusted proteins (1st priority)
  --hmms        Trusted HMM file (1st priority)
  --usegenus    Use genus-specific BLAST databases
  --metagenome  Improve predictions for fragmented genomes
  --rawproduct  Do not clean up /product annotation
  --evalue      Similarity e-value cut-off [default: 1e-9]
  --coverage    Minimum query coverage [default: 80]

Computation:
  --cpus        Number of CPUs [default: 8]
  --fast        Fast mode — skip HMM searches
  --noanno      Skip all annotation searches
  --rfam        Enable ncRNA search with Infernal+Rfam (slow)
  --norrna      Skip rRNA search
  --notrna      Skip tRNA search
```

## Citation

Please cite the original Prokka paper:

> Seemann T. "Prokka: rapid prokaryotic genome annotation."
> Bioinformatics, 2014 Jul 15;30(14):2068-9.
> [DOI:10.1093/bioinformatics/btu153](https://doi.org/10.1093/bioinformatics/btu153)

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029


## License

GPL-3.0
