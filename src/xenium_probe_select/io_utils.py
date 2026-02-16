"""Read FASTA and write probe TSVs."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import List, Tuple

from Bio import SeqIO

from .core import ProbeRecord

logger = logging.getLogger(__name__)


def read_sequence(path: Path) -> Tuple[str, str]:
    """Read first record from FASTA; return (id, sequence_uppercase)."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    record = SeqIO.read(path, "fasta")
    return record.id, str(record.seq).upper()


def write_pre_blast_tsv(path: Path, records: List[ProbeRecord]) -> None:
    """Write pre-BLAST table with or without Tm_RBD5/Tm_RBD3 columns."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    has_arms = records and records[0].has_arm_tm()
    with open(path, "w") as f:
        if has_arms:
            f.write(
                "Probe\tTm\tTm_RBD5\tTm_RBD3\tLigation_Pair\tRBD5\tRBD3\t"
                "Start_Base\tEnd_Base\n"
            )
            for r in records:
                f.write(
                    f"{r.probe}\t{r.tm}\t{r.tm_rbd5}\t{r.tm_rbd3}\t"
                    f"{r.ligation_pair}\t{r.rbd5}\t{r.rbd3}\t"
                    f"{r.start_base}\t{r.end_base}\n"
                )
        else:
            f.write(
                "Probe\tTm\tLigation_Pair\tRBD5\tRBD3\tStart_Base\tEnd_Base\n"
            )
            for r in records:
                f.write(
                    f"{r.probe}\t{r.tm}\t{r.ligation_pair}\t{r.rbd5}\t{r.rbd3}\t"
                    f"{r.start_base}\t{r.end_base}\n"
                )
    logger.info("Wrote %s pre-BLAST probes to %s", len(records), path)


def write_post_blast_tsv(path: Path, records: List[ProbeRecord]) -> None:
    """Write post-BLAST table (includes Mismatches column)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    has_arms = records and records[0].has_arm_tm()
    with open(path, "w") as f:
        if has_arms:
            f.write(
                "Probe\tTm\tTm_RBD5\tTm_RBD3\tLigation_Pair\tRBD5\tRBD3\t"
                "Start_Base\tEnd_Base\tMismatches\n"
            )
            for r in records:
                mm = "" if r.mismatches is None else r.mismatches
                f.write(
                    f"{r.probe}\t{r.tm}\t{r.tm_rbd5}\t{r.tm_rbd3}\t"
                    f"{r.ligation_pair}\t{r.rbd5}\t{r.rbd3}\t"
                    f"{r.start_base}\t{r.end_base}\t{mm}\n"
                )
        else:
            f.write(
                "Probe\tTm\tLigation_Pair\tRBD5\tRBD3\tStart_Base\tEnd_Base\t"
                "Mismatches\n"
            )
            for r in records:
                mm = "" if r.mismatches is None else r.mismatches
                f.write(
                    f"{r.probe}\t{r.tm}\t{r.ligation_pair}\t{r.rbd5}\t{r.rbd3}\t"
                    f"{r.start_base}\t{r.end_base}\t{mm}\n"
                )
    logger.info("Wrote %s post-BLAST probes to %s", len(records), path)
