# xenium_probe_select

Select optimal **40 bp probe locations** for [10x Genomics Xenium](https://www.10xgenomics.com/products/xenium-in-situ) in situ assays. Uses melting temperature (Tm), RBD5/RBD3 arm and ligation-junction rules, and optional BLAST against a reference transcriptome to pick specific probes.

## Features

- **Sliding-window 40 bp probes** from a single input sequence (FASTA)
- **Tm filtering**: strict mode (full probe 68–82°C or arms 50–70°C) or simple mode (any Tm + ligation)
- **Ligation base check**: preferred junction pairs (e.g. AT, TA, GA, AG) at the RBD5–RBD3 boundary
- **Optional BLAST**: filter by minimum mismatches against e.g. `refseq_rna` to favor transcript-specific probes
- **TSV outputs**: pre-BLAST and post-BLAST tables with Probe, Tm, RBD5, RBD3, positions, and (post-BLAST) mismatch counts

## Install

Requires **Python 3.8+** (3.11 recommended). From the project root:

```bash
python3.11 -m venv .venv
source .venv/bin/activate   # or: .venv\Scripts\activate on Windows
pip install -e .
```

Or install dependencies only:

```bash
pip install -r requirements.txt
```

Then run the CLI (if installed as a package):

```bash
xenium-probe-select --help
```

Or as a module:

```bash
python -m xenium_probe_select.cli --help
```

## Usage

**Basic (pre-BLAST + BLAST):**

```bash
xenium-probe-select /path/to/sequence.fasta
```

By default all run outputs go under `output/` in a **timestamped run directory** (e.g. `output/2025-02-16T14-30-00Z_axicel_coding/`) containing:

- `invocation.txt` – exact command line used
- `config.json` – full run configuration
- `pre_blast_filtered_probes_<prefix>.txt`
- `post_blast_filtered_probes_<prefix>.txt`

Use `-o DIR` to change the parent directory (e.g. `-o .` for current directory).

**Pre-BLAST only (no BLAST):**

```bash
xenium-probe-select /path/to/sequence.fasta -o ./output --no-blast
```

**Simple Tm mode** (ligation only, no strict Tm bands):

```bash
xenium-probe-select /path/to/sequence.fasta --tm-mode simple
```

**Extended ligation set** (more junction pairs allowed):

```bash
xenium-probe-select /path/to/sequence.fasta --extended-ligation
```

**Custom ligation pairs** (comma-separated):

```bash
xenium-probe-select /path/to/sequence.fasta --ligation-pairs "AT,TA,GA,AG,TT"
```

**Other options:**

- `--prefix NAME` – output file prefix (default: FASTA stem)
- `--probe-length`, `--rbd-length` – probe and arm lengths (defaults 40, 20)
- `--tm-full-min`, `--tm-full-max`, `--tm-arm-min`, `--tm-arm-max` – Tm bounds in strict mode
- `--blast-db`, `--misalignment-threshold`, `--blast-batch-size` – BLAST settings
- `-v` / `--verbose` – verbose logging

## Output format

- **Pre-BLAST**: `Probe`, `Tm`, optionally `Tm_RBD5`/`Tm_RBD3`, `Ligation_Pair`, `RBD5`, `RBD3`, `Start_Base`, `End_Base` (1-based).
- **Post-BLAST**: same columns plus `Mismatches` (best-hit worst mismatch count; empty when `--no-blast`).

## Requirements

- Python ≥ 3.8
- Biopython, primer3-py (see `requirements.txt` / `pyproject.toml`)
- For BLAST: internet access (NCBI BLAST); batch size and rate limits apply.

## License

MIT.

## Repository

[https://github.com/noordenbos/xenium_probe_select](https://github.com/noordenbos/xenium_probe_select)
