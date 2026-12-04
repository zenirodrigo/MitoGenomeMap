# MitoGenomeMap

**Circular mitochondrial genome visualization from MitoHiFi, GetOrganelle and other annotated mitogenomes.**

![Version](https://img.shields.io/badge/version-4.1.0-83B5D2) ![Python](https://img.shields.io/badge/Python-3.10%2B-8FC7A3)

MitoGenomeMap is a lightweight Python visualization tool for producing circular mitochondrial genome maps with strand-specific gene tracks, nucleotide composition profiles and an explanatory legend. It runs locally, including on headless Linux servers, and exports editable vector graphics and high-resolution raster images.

![MitoGenomeMap v4 circular map example](assets/demo_v4.svg)

*Figure 1. Vector preview of the v4 layout using the bundled synthetic sequence and annotations (16,500 bp). Gene arrows indicate strand orientation. The two inner composition tracks show centered GC content and GC skew. The SVG preview reproduces the v4 plotting geometry; run the quick demonstration below for the original Python-rendered PDF, SVG and PNG outputs. No biological sample data are included.*

The [previous v3 schematic](assets/demo.svg) remains available for comparison.

## Features

- Direct input from MitoHiFi's annotated GenBank output.
- Explicit GetOrganelle assembly input (`--getorganelle`), paired with an external GenBank, GFF3 or TSV annotation.
- Alternative input: any single-record nucleotide FASTA with GFF3 or a tab-separated annotation table.
- Separate forward (+) and reverse (−) gene tracks.
- Distinct colors for CDS, tRNA, rRNA and annotated control regions.
- Thick curved directional gene arrows, radial color-coded labels with angular spacing, and a compact four-track legend.
- Filled GC content and GC skew tracks and an internal coordinate scale.
- GC content and GC skew calculated directly from the input sequence.
- Configurable composition window, species label, output prefix and PNG resolution.
- PDF and SVG vector output, plus 600 DPI PNG by default.
- No online service, database download or container required for drawing.

## Installation

Python 3.10 or later is recommended. Git is needed only for cloning.

```bash
git clone https://github.com/zenirodrigo/MitoGenomeMap.git
cd MitoGenomeMap
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On an existing Conda environment, the dependencies can instead be installed with `python -m pip install -r requirements.txt`. Matplotlib uses the non-interactive Agg backend, so no graphical desktop is necessary.

## Workflow with MitoHiFi

![Workflow from MitoHiFi to MitoGenomeMap](assets/workflow.svg)

*The GenBank file is sufficient for visualization. The dashed arrow represents an optional matching FASTA for exact sequence comparison.*

[MitoHiFi](https://github.com/marcelauliano/MitoHiFi) is a separate pipeline for mitochondrial genome assembly from PacBio HiFi reads or assembled contigs. Its published workflow outputs a selected mitochondrial sequence (`final_mitogenome.fasta`) and corresponding annotated GenBank file (`final_mitogenome.gb`). The exact folder depends on the MitoHiFi run and version. MitoGenomeMap is a downstream visualization tool; it does not run MitoHiFi or replace assembly or annotation.

### Option A — Annotated GenBank (recommended)

A GenBank file contains both the nucleotide sequence and its features, so it is sufficient for plotting:

```bash
python mitogenome_map.py \
  --genbank /path/to/mitohifi_results/final_mitogenome.gb \
  --species "Genus species" \
  --source "MitoHiFi annotation" \
  --out-dir results \
  --prefix sample01
```

If you also have the corresponding FASTA, supply it for an exact sequence consistency check:

```bash
python mitogenome_map.py \
  --genbank /path/to/mitohifi_results/final_mitogenome.gb \
  --fasta /path/to/mitohifi_results/final_mitogenome.fasta \
  --source "MitoHiFi annotation" \
  --out-dir results \
  --prefix sample01
```

The program rejects sequence mismatches, including differences in orientation or coordinate origin. Without `--species`, the GenBank organism field is used if present.

### Option B — FASTA and annotation table

Use this route if you have a curated or reference-guided annotation in TSV format:

```bash
python mitogenome_map.py \
  --fasta /path/to/mitogenome.fasta \
  --table /path/to/genes.tsv \
  --species "Genus species" \
  --source "Reference-guided annotation" \
  --out-dir results \
  --prefix sample01
```

The TSV must have a header and these five tab-delimited columns (extra columns are ignored):

| Column | Description |
| --- | --- |
| `name` | Gene or feature name |
| `type` | `CDS`, `tRNA`, `rRNA` or `D-loop` |
| `start` | 1-based inclusive start on the plotted sequence |
| `end` | 1-based inclusive end on the plotted sequence |
| `strand` | `+` or `-` |

Illustrative rows (actual file must use tabs):

```tsv
name	type	start	end	strand
ND1	CDS	2800	3774	+
tRNA-Gln	tRNA	3900	3970	-
Control region	D-loop	15501	16500	+
```

Coordinates and strand must correspond to the supplied FASTA, not a different reference genome. Do not copy coordinates across genomes without checking homology, orientation, indels and gene boundaries. If MitoHiFi failed to produce a GenBank annotation, a candidate FASTA by itself is **not sufficient** for gene plotting. Obtain and validate an annotation separately, then use Option A or B. Reference-guided feature projection is not implemented here.

## Workflow with GetOrganelle

![GetOrganelle assembly and external annotation workflow](assets/workflow_getorganelle.svg)

[GetOrganelle](https://github.com/Kinggerm/GetOrganelle) assembles organellar genomes and exports candidate paths as FASTA files (for example, `animal_mt.K85.complete.graph1.1.path_sequence.fasta`). Its graph/contig labels are not a curated gene annotation. Select and validate the intended assembly, then annotate that exact sequence with a suitable external tool (e.g. MITOS2, MitoFinder or another mitochondrial annotator). For non-metazoan mitogenomes, select an annotator appropriate to the taxon. MitoGenomeMap does not run those tools or predict genes.

### GetOrganelle + GFF3

```bash
python mitogenome_map.py \
  --getorganelle /path/to/getorganelle/animal_mt.K85.complete.graph1.1.path_sequence.fasta \
  --gff3 /path/to/annotation.gff3 \
  --species "Genus species" \
  --source "GetOrganelle assembly; external annotation" \
  --out-dir results --prefix sample01
```

The GFF3 must use nine tab-separated columns, 1-based inclusive coordinates, explicit strand (+/-), and feature types CDS, tRNA, rRNA or an explicitly annotated control region. Gene/exon/transcript parent rows are not plotted. The FASTA record ID must exactly match the GFF3 sequence ID after percent decoding. If GFF3 contains embedded FASTA, that sequence is also compared exactly. Otherwise, matching sequence IDs and coordinate bounds are checked, but the sequence identity of the external annotation cannot be proven from coordinates alone. Keep the FASTA used by your annotator; do not rotate or reverse-complement the assembly afterward. Nonstandard annotation exports (e.g. BED, GTF, or exon-only GFF) must first be converted and reviewed as supported GFF3, GenBank or TSV. Multipart features require explicit manual review and TSV representation.

### GetOrganelle + annotated GenBank

```bash
python mitogenome_map.py \
  --getorganelle /path/to/getorganelle/animal_mt.K85.complete.graph1.1.path_sequence.fasta \
  --genbank /path/to/annotated_mitogenome.gb \
  --species "Genus species" \
  --out-dir results --prefix sample01
```

This route checks exact nucleotide sequence equality between the selected assembly and GenBank. A curated TSV can also be supplied instead with `--table /path/to/genes.tsv` (same coordinates as the selected FASTA).

You may pass a GetOrganelle output directory to `--getorganelle` if it contains exactly one `*.path_sequence.fasta` file at its top level. If multiple paths exist, explicitly select the reviewed candidate. Multi-record FASTA is rejected; do not concatenate scaffolds or assume a path is circular based only on its filename. If only an unannotated FASTA or assembly graph is available, obtain gene annotation first. The plot is not independent evidence of circularity.

## Quick demonstration

Both example routes are fully offline. The included files are artificial and contain no unpublished sample data.

```bash
python mitogenome_map.py \
  --genbank examples/synthetic.gb \
  --fasta examples/synthetic.fasta \
  --source "Synthetic demonstration; not biological data" \
  --out-dir results/demo --prefix demo --dpi 150
```

To exercise the TSV workflow instead:

```bash
python mitogenome_map.py \
  --fasta examples/synthetic.fasta --table examples/synthetic.tsv \
  --species "Synthetic example" \
  --source "Synthetic demonstration; not biological data" \
  --out-dir results/demo --prefix demo_tsv --dpi 150
```

Regenerate the artificial example using `python examples/generate_demo.py`.

## Understanding the circular map

The coordinate scale is shown in kilobases. The four data tracks, from outermost to innermost, are:

| Track | Interpretation |
| --- | --- |
| 1. Forward strand (+) | Features in the orientation of the supplied sequence |
| 2. Reverse strand (−) | Features in the opposite orientation |
| 3. GC content | Gray filled sectors show deviation from the genome-wide GC fraction |
| 4. GC skew | Green: positive (G > C); purple: negative (C > G) |

The two gene tracks share a pastel palette: blue = protein-coding genes; green = tRNAs; purple = rRNAs; orange = annotated control region. Strand is relative to the input sequence, not automatically assigned to heavy/light strands. Control regions are displayed on the annotated strand for graphical consistency; they are not protein-coding genes.

For each non-overlapping window (100 bp by default):

- **GC content** = (G + C) / (A + T + G + C). The genome-wide GC fraction is subtracted for plotting; outward sectors are above the mean and inward sectors are below it.
- **GC skew** = (G − C) / (G + C). Outward sectors are positive and inward sectors negative. Windows without G or C have undefined skew and are omitted.

Ambiguous bases are excluded from the GC-content denominator. The last window may be shorter than the chosen window size. These measures describe sequence composition, not read depth, gene expression or experimental evidence of circularity.

## Command-line options

| Option | Default / purpose |
| --- | --- |
| `--genbank` | Single-record annotated GenBank file |
| `--getorganelle` | GetOrganelle FASTA or output directory with exactly one path_sequence FASTA; replaces `--fasta` |
| `--gff3` | External GFF3 annotation with matching FASTA; alternative to GenBank or TSV |
| `--fasta` | FASTA input or optional consistency check with GenBank |
| `--table` | TSV feature annotation; requires FASTA |
| `--input-dir` | `.`; base directory for relative FASTA/TSV paths |
| `--species` | GenBank organism or generic label |
| `--source` | Annotation provenance shown in footer |
| `--window` | 100 bp |
| `--out-dir` | `results` |
| `--prefix` | `mitogenome_map` |
| `--dpi` | 600; PNG resolution |

Run `python mitogenome_map.py --help` for the complete CLI.

## Output files

For `--prefix sample01`, the output directory contains:

```text
sample01.pdf    # vector figure
sample01.svg    # editable vector figure
sample01.png    # high-resolution raster figure
```

The input files are not modified. PDF/SVG are preferred for editing and manuscript preparation.

## Scope and limitations

- Visualization only: no assembly, circularization, polishing, gene prediction, annotation transfer or validation of gene models.
- Supported GenBank feature types: CDS, tRNA, rRNA, D-loop and explicitly labeled regulatory control regions. Other feature types are not drawn. The software does not infer an unannotated control region.
- Requires a single sequence record. GenBank compound/joined features, fuzzy boundaries and unknown strands are rejected rather than silently misrepresented. Origin-spanning features require manual review and a TSV with separately represented segments; these segments receive separate labels.
- Input annotation quality determines the accuracy of the map. Review unusual strands, missing genes and coding sequence integrity before publication.
- The layout is designed for typical animal mitochondrial gene densities; unusually dense annotations, long names or unusual genome structures may require visual adjustments.
- A circular drawing does not prove a circular assembly or rule out nuclear mitochondrial insertions (NUMTs).
- Tested on the bundled artificial dataset through both input routes; broader biological validation is pending.

## Citation and acknowledgments

If you use this software, cite the repository (see `CITATION.cff`) and the upstream tools you used. This repository is not affiliated with MitoHiFi.

- Jin JJ, Yu WB, Yang JB, et al. (2020). GetOrganelle: a fast and versatile toolkit for accurate de novo assembly of organelle genomes. *Genome Biology* 21, 241. https://doi.org/10.1186/s13059-020-02154-5
- Uliano-Silva M, Ferreira JGRN, Krasheninnikova K, et al. (2023). MitoHiFi: a python pipeline for mitochondrial genome assembly from PacBio high fidelity reads. *BMC Bioinformatics* 24, 288. https://doi.org/10.1186/s12859-023-05385-y
- Cock PJA, et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25, 1422–1423. https://doi.org/10.1093/bioinformatics/btp163
- Hunter JD (2007). Matplotlib: A 2D Graphics Environment. *Computing in Science & Engineering* 9, 90–95. https://doi.org/10.1109/MCSE.2007.55
- Harris CR, et al. (2020). Array programming with NumPy. *Nature* 585, 357–362. https://doi.org/10.1038/s41586-020-2649-2

## Author

Rodrigo Zeni dos Santos — [@zenirodrigo](https://github.com/zenirodrigo)

## License

Released under the [MIT License](LICENSE).
