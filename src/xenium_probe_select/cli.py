"""Command-line interface for xenium_probe_select."""

from __future__ import annotations

import argparse
import json
import logging
import sys
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from .run import run_full_pipeline


def _parse_ligation(s: str) -> list:
    """Parse comma-separated ligation pairs, e.g. AT,TA,GA,AG."""
    return [x.strip().upper() for x in s.split(",") if x.strip()]


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Select optimal 40 bp probe locations for Xenium in situ.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        "fasta",
        type=Path,
        help="Input FASTA file (single sequence).",
    )
    p.add_argument(
        "-o", "--output-dir",
        type=Path,
        default=Path("output"),
        help="Parent directory for run subdirs (each run: timestamp_prefix/).",
    )
    p.add_argument(
        "--prefix",
        type=str,
        default=None,
        help="Output file prefix (default: FASTA stem).",
    )
    p.add_argument(
        "--no-blast",
        action="store_true",
        help="Skip BLAST filtering; only run Tm and ligation filters.",
    )
    p.add_argument(
        "--tm-mode",
        choices=("strict", "simple"),
        default="strict",
        help="strict: full Tm 68–82°C or arms 50–70°C; simple: any Tm + ligation only.",
    )
    p.add_argument(
        "--extended-ligation",
        action="store_true",
        help="Use extended set of ligation pairs (AT,TA,GA,AG,TT,CT,...).",
    )
    p.add_argument(
        "--ligation-pairs",
        type=str,
        default=None,
        metavar="AT,TA,GA,AG",
        help="Comma-separated ligation pairs (overrides --extended-ligation).",
    )
    p.add_argument(
        "--probe-length",
        type=int,
        default=40,
        help="Probe length in bp.",
    )
    p.add_argument(
        "--rbd-length",
        type=int,
        default=20,
        help="RBD5/RBD3 arm length in bp.",
    )
    # Tm bounds (for strict mode)
    p.add_argument("--tm-full-min", type=float, default=68)
    p.add_argument("--tm-full-max", type=float, default=82)
    p.add_argument("--tm-arm-min", type=float, default=50)
    p.add_argument("--tm-arm-max", type=float, default=70)
    # BLAST
    p.add_argument("--blast-db", type=str, default="refseq_rna")
    p.add_argument(
        "--misalignment-threshold",
        type=int,
        default=4,
        help="Keep probes whose best hit has more than this many mismatches.",
    )
    p.add_argument("--blast-batch-size", type=int, default=50)
    p.add_argument("-v", "--verbose", action="store_true", help="Verbose logging.")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return p


def main() -> int:
    argv = list(sys.argv)
    parser = build_parser()
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    fasta = args.fasta.resolve()
    if not fasta.exists():
        logging.error("FASTA file not found: %s", fasta)
        return 1

    prefix = args.prefix or fasta.stem
    out_parent = args.output_dir.resolve()
    timestamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H-%M-%SZ")
    run_dir = out_parent / f"{timestamp}_{prefix}"
    run_dir.mkdir(parents=True, exist_ok=True)

    # Save invocation and config for reproducibility
    (run_dir / "invocation.txt").write_text(" ".join(argv) + "\n", encoding="utf-8")
    config = {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(args).items()}
    config["fasta_resolved"] = str(fasta)
    (run_dir / "config.json").write_text(
        json.dumps(config, indent=2, sort_keys=True), encoding="utf-8"
    )

    out_pre = run_dir / f"pre_blast_filtered_probes_{prefix}.txt"
    out_post = run_dir / f"post_blast_filtered_probes_{prefix}.txt"
    logging.info("Run directory: %s", run_dir)

    preferred_ligation = None
    if args.ligation_pairs:
        preferred_ligation = _parse_ligation(args.ligation_pairs)

    try:
        run_full_pipeline(
            fasta,
            out_pre,
            out_post,
            probe_len=args.probe_length,
            rbd_len=args.rbd_length,
            tm_mode=args.tm_mode,
            preferred_ligation=preferred_ligation,
            extended_ligation=args.extended_ligation,
            full_tm_min=args.tm_full_min,
            full_tm_max=args.tm_full_max,
            arm_tm_min=args.tm_arm_min,
            arm_tm_max=args.tm_arm_max,
            run_blast=not args.no_blast,
            blast_db=args.blast_db,
            misalignment_threshold=args.misalignment_threshold,
            blast_batch_size=args.blast_batch_size,
        )
    except FileNotFoundError as e:
        logging.error("%s", e)
        return 1
    except Exception as e:
        logging.exception("%s", e)
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
