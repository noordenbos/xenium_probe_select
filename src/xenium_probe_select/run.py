"""Orchestrate probe selection: FASTA -> pre-BLAST -> optional BLAST -> TSVs."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import List, Optional, Sequence

from .blast_filter import filter_by_blast_batch
from .core import (
    DEFAULT_LIGATION_EXTENDED,
    DEFAULT_LIGATION_STRICT,
    ProbeRecord,
    generate_candidates,
    filter_probes_tm_ligation,
)
from .io_utils import read_sequence, write_pre_blast_tsv, write_post_blast_tsv

logger = logging.getLogger(__name__)


def run_pre_blast(
    fasta_path: Path,
    out_pre_blast: Path,
    *,
    probe_len: int = 40,
    rbd_len: int = 20,
    tm_mode: str = "strict",
    preferred_ligation: Optional[Sequence[str]] = None,
    extended_ligation: bool = False,
    full_tm_min: float = 68,
    full_tm_max: float = 82,
    arm_tm_min: float = 50,
    arm_tm_max: float = 70,
) -> List[ProbeRecord]:
    """Load FASTA, run Tm+ligation filter, write pre-BLAST TSV. Returns list of records."""
    seq_id, sequence = read_sequence(fasta_path)
    logger.info("Loaded %s length %d", seq_id, len(sequence))

    preferred = preferred_ligation or (
        DEFAULT_LIGATION_EXTENDED if extended_ligation else DEFAULT_LIGATION_STRICT
    )
    candidates = generate_candidates(sequence, probe_len=probe_len)
    logger.info("Generated %d candidate probes", len(candidates))

    records = filter_probes_tm_ligation(
        candidates,
        probe_len=probe_len,
        rbd_len=rbd_len,
        tm_mode=tm_mode,
        preferred_ligation=preferred,
        full_tm_min=full_tm_min,
        full_tm_max=full_tm_max,
        arm_tm_min=arm_tm_min,
        arm_tm_max=arm_tm_max,
    )
    logger.info("Pre-BLAST filter: %d probes", len(records))

    write_pre_blast_tsv(out_pre_blast, records)
    return records


def run_full_pipeline(
    fasta_path: Path,
    out_pre_blast: Path,
    out_post_blast: Path,
    *,
    probe_len: int = 40,
    rbd_len: int = 20,
    tm_mode: str = "strict",
    preferred_ligation: Optional[Sequence[str]] = None,
    extended_ligation: bool = False,
    full_tm_min: float = 68,
    full_tm_max: float = 82,
    arm_tm_min: float = 50,
    arm_tm_max: float = 70,
    run_blast: bool = True,
    blast_db: str = "refseq_rna",
    misalignment_threshold: int = 4,
    blast_batch_size: int = 50,
) -> List[ProbeRecord]:
    """Run pre-BLAST filter, then optional BLAST filter; write both TSVs."""
    records = run_pre_blast(
        fasta_path,
        out_pre_blast,
        probe_len=probe_len,
        rbd_len=rbd_len,
        tm_mode=tm_mode,
        preferred_ligation=preferred_ligation,
        extended_ligation=extended_ligation,
        full_tm_min=full_tm_min,
        full_tm_max=full_tm_max,
        arm_tm_min=arm_tm_min,
        arm_tm_max=arm_tm_max,
    )

    if not run_blast:
        write_post_blast_tsv(out_post_blast, records)
        return records
    if not records:
        logger.warning("No probes to BLAST; skipping.")
        write_post_blast_tsv(out_post_blast, [])
        return []

    post: List[ProbeRecord] = []
    for i in range(0, len(records), blast_batch_size):
        batch = records[i : i + blast_batch_size]
        probe_seqs = [r.probe for r in batch]
        mismatches_list = filter_by_blast_batch(
            probe_seqs,
            db=blast_db,
            misalignment_threshold=misalignment_threshold,
        )
        for rec, mm in zip(batch, mismatches_list):
            if mm is not None:
                post.append(
                    ProbeRecord(
                        probe=rec.probe,
                        start_base=rec.start_base,
                        end_base=rec.end_base,
                        tm=rec.tm,
                        tm_rbd5=rec.tm_rbd5,
                        tm_rbd3=rec.tm_rbd3,
                        ligation_pair=rec.ligation_pair,
                        rbd5=rec.rbd5,
                        rbd3=rec.rbd3,
                        mismatches=mm,
                    )
                )
            else:
                logger.debug("BLAST rejected: %s", rec.probe[:20])

    write_post_blast_tsv(out_post_blast, post)
    logger.info("Post-BLAST: %d probes", len(post))
    return post
