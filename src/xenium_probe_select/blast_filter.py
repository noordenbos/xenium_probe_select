"""BLAST-based filtering against a reference DB (e.g. refseq_rna)."""

from __future__ import annotations

import logging
from typing import List, Optional

from Bio.Blast import NCBIWWW, NCBIXML

logger = logging.getLogger(__name__)


def _optional_ssl_patch() -> None:
    """Allow unverified SSL if needed in restricted environments."""
    try:
        import ssl
        ssl._create_default_https_context = ssl._create_unverified_context
    except Exception:
        pass


def filter_by_blast_batch(
    probe_batch: List[str],
    db: str = "refseq_rna",
    misalignment_threshold: int = 4,
    hitlist_size: int = 5,
) -> List[Optional[int]]:
    """
    BLAST-n each probe against db. Return per-probe: worst (max) mismatch count
    if that count is None or > misalignment_threshold (probe passes); else None (fails).
    """
    if not probe_batch:
        return []
    _optional_ssl_patch()
    batch_fasta = "\n".join(
        [f">probe_{i}\n{seq}" for i, seq in enumerate(probe_batch)]
    )
    try:
        result_handle = NCBIWWW.qblast(
            "blastn", db, batch_fasta, hitlist_size=hitlist_size
        )
        blast_records = NCBIXML.parse(result_handle)
        results: List[Optional[int]] = []
        for blast_record in blast_records:
            mismatches_list: List[int] = []
            for alignment in blast_record.alignments:
                for hsp in alignment.hsps:
                    mismatches_list.append(hsp.align_length - hsp.identities)
            worst = max(mismatches_list, default=None)
            if worst is None or worst > misalignment_threshold:
                results.append(worst)
            else:
                results.append(None)
        return results
    except Exception as e:
        logger.warning("BLAST batch failed: %s", e)
        return [None] * len(probe_batch)
