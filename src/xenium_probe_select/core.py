"""Core probe selection logic: Tm, RBD arms, ligation bases."""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import primer3

logger = logging.getLogger(__name__)

# Default primer3 Tm parameters (Xenium-relevant conditions)
DEFAULT_PRIMER3_CALCTM = {
    "mv_conc": 10,
    "dv_conc": 20,
    "dntp_conc": 10,
    "dna_conc": 5000,
    "salt_corrections_method": "schildkraut",
}

# Default preferred ligation pairs at RBD5-RBD3 junction (strict set from original)
DEFAULT_LIGATION_STRICT = ("AT", "TA", "GA", "AG")

# Extended set used in some scripts
DEFAULT_LIGATION_EXTENDED = (
    "AT", "TA", "GA", "AG", "TT", "CT", "CA", "TC", "AC", "CC", "TG", "AA"
)


@dataclass
class ProbeRecord:
    """A single candidate or selected probe with metadata."""

    probe: str
    start_base: int  # 1-based
    end_base: int    # 1-based
    tm: Optional[float] = None
    tm_rbd5: Optional[float] = None
    tm_rbd3: Optional[float] = None
    ligation_pair: str = ""
    rbd5: str = ""
    rbd3: str = ""
    mismatches: Optional[int] = None

    def has_arm_tm(self) -> bool:
        return self.tm_rbd5 is not None and self.tm_rbd3 is not None


def _calc_tm(seq: str, args: dict) -> Optional[float]:
    try:
        return primer3.calc_tm(seq.upper(), **args)
    except Exception as e:
        logger.debug("Tm calc failed for %s: %s", seq[:20], e)
        return None


def get_rbd5_rbd3(probe: str, rbd_len: int = 20) -> Tuple[str, str, str]:
    """Return (ligation_pair, rbd5, rbd3)."""
    rbd5 = probe[:rbd_len]
    rbd3 = probe[-rbd_len:]
    ligation_pair = rbd5[-1] + rbd3[0]
    return ligation_pair, rbd5, rbd3


def check_ligation_bases(
    ligation_pair: str,
    preferred: Sequence[str],
) -> bool:
    return ligation_pair in preferred


def check_tm_strict(
    tm_full: Optional[float],
    tm_rbd5: Optional[float],
    tm_rbd3: Optional[float],
    full_min: float = 68,
    full_max: float = 82,
    arm_min: float = 50,
    arm_max: float = 70,
) -> bool:
    """Strict: full Tm in [68,82] or both arms in [50,70]."""
    if tm_full is None:
        return False
    overall_ok = full_min <= tm_full <= full_max
    arms_ok = (
        tm_rbd5 is not None and tm_rbd3 is not None
        and arm_min <= tm_rbd5 <= arm_max
        and arm_min <= tm_rbd3 <= arm_max
    )
    return overall_ok or arms_ok


def generate_candidates(
    sequence: str,
    probe_len: int = 40,
) -> List[Tuple[int, str]]:
    """Generate (start_0based, 40bp probe) sliding window. sequence must be uppercase."""
    seq = sequence.upper()
    return [(i, seq[i : i + probe_len]) for i in range(len(seq) - probe_len + 1)]


def filter_probes_tm_ligation(
    candidates: List[Tuple[int, str]],
    *,
    probe_len: int = 40,
    rbd_len: int = 20,
    tm_mode: str = "strict",
    preferred_ligation: Sequence[str],
    tm_args: Optional[dict] = None,
    full_tm_min: float = 68,
    full_tm_max: float = 82,
    arm_tm_min: float = 50,
    arm_tm_max: float = 70,
) -> List[ProbeRecord]:
    """
    Filter candidates by Tm and ligation base rules.
    tm_mode: "strict" (full 68–82 or arms 50–70) or "simple" (any Tm + ligation only).
    """
    tm_args = tm_args or DEFAULT_PRIMER3_CALCTM
    preferred = tuple(preferred_ligation)
    out: List[ProbeRecord] = []

    for start_0, probe in candidates:
        if len(probe) != probe_len:
            continue
        ligation_pair, rbd5, rbd3 = get_rbd5_rbd3(probe, rbd_len)
        if not check_ligation_bases(ligation_pair, preferred):
            continue

        tm_full = _calc_tm(probe, tm_args)
        if tm_full is None:
            continue

        if tm_mode == "simple":
            rec = ProbeRecord(
                probe=probe,
                start_base=start_0 + 1,
                end_base=start_0 + probe_len,
                tm=tm_full,
                ligation_pair=ligation_pair,
                rbd5=rbd5,
                rbd3=rbd3,
            )
            out.append(rec)
            continue

        # strict: need arm Tms and criteria
        tm_rbd5 = _calc_tm(rbd5, tm_args)
        tm_rbd3 = _calc_tm(rbd3, tm_args)
        if not check_tm_strict(
            tm_full, tm_rbd5, tm_rbd3,
            full_min=full_tm_min, full_max=full_tm_max,
            arm_min=arm_tm_min, arm_max=arm_tm_max,
        ):
            continue
        rec = ProbeRecord(
            probe=probe,
            start_base=start_0 + 1,
            end_base=start_0 + probe_len,
            tm=tm_full,
            tm_rbd5=tm_rbd5,
            tm_rbd3=tm_rbd3,
            ligation_pair=ligation_pair,
            rbd5=rbd5,
            rbd3=rbd3,
        )
        out.append(rec)

    return out
