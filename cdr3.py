#!/usr/bin/env python3


__all__ = ["extract_cdr3", "cdr3_extract", "read_fasta", "select_record",
           "GermlineRef"]

import argparse
import glob
import math
import os
import re
import sys
from collections import Counter

import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq



LOCUS_END_RESIDUE = {
    "IGH": "W",
    "IGK": "F",
    "IGL": "F",
    "TRA": "F",
    "TRB": "F",
    "TRG": "F",
    "TRD": "F",
}


LOCUS_EXPECTED_LEN = {
    "IGH": 15,
    "IGK": 9,
    "IGL": 10,
    "TRA": 12,
    "TRB": 12,
    "TRG": 11,
    "TRD": 14,
}

DEFAULT_EXPECTED_LEN = 12


FR4_CONSENSUS = (
    (12, "TA"),        # 122
    (15, "LMKQTR"),    # 123
    (18, "VLI"),       # 124
    (21, "TVIE"),      # 125
)

FR4_MIN_SUPPORT = 2

EXPECTED_J_OFFSET = 7


QC_PASS = "pass"
QC_STOP = "stop_codon_present"
QC_LOW = "low_qual"


def fr4_support(frames, p_j):
    """How many FR4 consensus positions the J anchor at p_j agrees with."""
    hits = 0
    for offset, allowed in FR4_CONSENSUS:
        residue = frames.aa_at(p_j + offset)
        if residue and residue in allowed:
            hits += 1
    return hits



LOCUS_C_OFFSET = {
    "IGH": 10,
    "IGK": 23,
    "IGL": 28,
}

EXPECTED_C_OFFSET = 15          # fallback when the locus is unknown
C_OFFSET_SIGMA = 14.0



SEARCH_PASSES = [
    dict(name="anchored",      use_v=True,  use_j=True,
         c_lo=-48, c_hi=+9,  j_lo=-21, j_hi=+78,  requires="any"),
    dict(name="anchored_wide", use_v=True,  use_j=True,
         c_lo=-90, c_hi=+30, j_lo=-45, j_hi=+150, requires="any"),
    dict(name="v_anchored",    use_v=True,  use_j=False,
         c_lo=-60, c_hi=+15, j_lo=-21, j_hi=+78,  requires="both"),

    dict(name="global_canonical", use_v=False, use_j=False,
         c_lo=0,   c_hi=0,   j_lo=0,   j_hi=0,    requires="always",
         canonical_only=True),

    dict(name="rescue_nonproductive", use_v=True, use_j=True,
         c_lo=-48, c_hi=+9,  j_lo=-21, j_hi=+78,  requires="any", relaxed=True),

    dict(name="global_relaxed", use_v=False, use_j=False,
         c_lo=0,   c_hi=0,   j_lo=0,   j_hi=0,    requires="always",
         canonical_only=True, relaxed=True),
]



def locus_of(gene):
    """IGKV4-1_01 -> IGK.  Returns None if unrecognised."""
    g = str(gene).upper()
    for locus in LOCUS_END_RESIDUE:
        if locus in g:
            return locus
    return None


def to_int(value):
    """Parse a coordinate cell, tolerating NA / blank / float-ish values."""
    try:
        if value is None:
            return None
        text = str(value).strip()
        if text == "" or text.upper() in ("NA", "NAN", "NONE", "."):
            return None
        return int(float(text))
    except (TypeError, ValueError):
        return None


class Frames:
    """Codon-level view of one oriented sequence.

    aa_at(p) is the residue of the codon starting at nucleotide p, so the
    reading frame is simply p % 3 and no per-frame bookkeeping is needed at
    the call sites.
    """

    def __init__(self, seq):
        self.seq = seq
        self.length = len(seq)
        self.prots = []

        for frame in range(3):
            trimmed = seq[frame:]
            trimmed = trimmed[: len(trimmed) // 3 * 3]
            if len(trimmed) < 3:
                self.prots.append("")
            else:
                self.prots.append(str(Seq(trimmed).translate()))

    def aa_at(self, p):
        if p < 0 or p + 3 > self.length:
            return None
        prot = self.prots[p % 3]
        i = p // 3
        return prot[i] if i < len(prot) else None

    def has_stop_between(self, p_start, p_end):
        """Stop codon in any codon starting in [p_start, p_end)?"""
        for p in range(p_start, p_end, 3):
            if self.aa_at(p) == "*":
                return True
        return False



def find_cys(frames, lo, hi):
    """Codon starts of TGT/TGC within [lo, hi)."""
    lo = max(0, lo)
    hi = min(hi, frames.length - 2)
    return [p for p in range(lo, hi) if frames.aa_at(p) == "C"]


def find_j_motifs(frames, lo, hi, allow_weak=False):
    
    lo = max(0, lo)
    hi = min(hi, frames.length - 2)
    hits = []

    for p in range(lo, hi):
        a0 = frames.aa_at(p)
        if a0 not in ("W", "F"):
            continue

        a1 = frames.aa_at(p + 3)
        a2 = frames.aa_at(p + 6)
        a3 = frames.aa_at(p + 9)

        motif = "".join(x if x else "?" for x in (a0, a1, a2, a3))

        if "*" in motif:
            continue

        if a1 == "G" and a3 == "G":
            tier = 2
        elif a1 == "G" or a3 == "G":
            tier = 1
        else:
            tier = 0
            if not allow_weak:
                continue

        hits.append((p, tier, motif))

    return hits



def anchors_canonical(cand):
    """Both anchors carry the full signature: Y-x-C and [WF]G-x-G."""
    return (
        cand["start_motif"][0] == "Y"
        and len(cand["end_motif"]) == 4
        and cand["end_motif"][1] == "G"
        and cand["end_motif"][3] == "G"
    )


def is_canonical(cand):

    return cand["productive"] and anchors_canonical(cand)


def rank_key(cand):

    return (anchors_canonical(cand), cand["productive"], cand["score"])

def score_candidate(frames, p_c, p_j, j_tier, end_residue, expected_len,
                    v_end, j_start, j_end, c_offset=EXPECTED_C_OFFSET):

    score = 0.0

    # --- start motif context: the FR3 signature is Y-x-C ------------------
    m2 = frames.aa_at(p_c - 6)
    m1 = frames.aa_at(p_c - 3)
    start_motif = "".join(x if x else "?" for x in (m2, m1, "C"))

    if m2 == "Y":
        score += 3.0
   
        if m1 in ("Y", "F", "H", "V", "L", "C"):
            score += 0.7
    elif m2 in ("F", "H", "W"):
        score += 2.0
    elif m1 in ("Y", "F", "H", "V", "A", "L"):
        score += 1.0
    else:
        score += 0.3

    # --- end motif --------------------------------------------------------
    a0 = frames.aa_at(p_j)

    matched = True if end_residue is None else (a0 == end_residue)

    if j_tier == 2:
        score += 4.0 if matched else 2.8
    elif j_tier == 1:
        score += 1.5 if matched else 1.0
    else:
        score += 0.4 if matched else 0.2

    if frames.aa_at(p_j + 12) in ("T", "A"):
        score += 0.5

    if v_end is not None:
        delta = (v_end - p_c) - c_offset
        score += 3.0 * math.exp(-((delta / C_OFFSET_SIGMA) ** 2))

    if j_start is not None:

        if j_start - 9 <= p_j <= (j_end - 9 if j_end is not None else j_start + 90):
            score += 3.0
        else:
            score += max(0.0, 2.0 - abs(p_j - (j_start + 7)) / 20.0)

    n_aa = (p_j - p_c) // 3 - 1
    score -= 0.08 * abs(n_aa - expected_len)

    if frames.has_stop_between(max(0, p_c - 30), p_c):
        score -= 1.0
    if frames.has_stop_between(p_j, p_j + 15):
        score -= 1.0

    return score, start_motif


def longest_homopolymer_runs(seq, min_run=3):

    runs = []
    i = 0
    while i < len(seq):
        j = i
        while j + 1 < len(seq) and seq[j + 1] == seq[i]:
            j += 1
        if j - i + 1 >= min_run:
            runs.append((i, j - i + 1))
        i = j + 1
    return runs


def translate_frameshifted(frames, p_c, p_j):
 
    start = p_c + 3
    region = frames.seq[start:p_j]
    shift = len(region) % 3

    runs = longest_homopolymer_runs(region)

    if runs:
        run_start, run_len = max(runs, key=lambda r: r[1])
        split = start + run_start + run_len
    else:
        split = start + len(region) // 2

    left_end = start + ((split - start) // 3) * 3
    right_start = split + ((p_j - split) % 3)

    left = str(Seq(frames.seq[start:left_end]).translate()) if left_end > start else ""
    right = str(Seq(frames.seq[right_start:p_j]).translate()) if p_j > right_start else ""

    cdr_aa = left + right

    repair = "frameshift_%dnt@%d" % (shift, left_end - start)
    if runs:
        repair += "_homopolymer"

    confident = (
        len(runs) == 1
        and "*" not in cdr_aa
        and fr4_support(frames, p_j) >= 3
    )

    return cdr_aa, repair, confident


def rescue_by_position(frames, end_residue, v_end, j_start, j_end,
                       min_len, max_len, c_offset=EXPECTED_C_OFFSET,
                       expected_len=13):
 
    if v_end is None and j_start is None:
        return None

    c_real = find_cys(frames, v_end - 60, v_end + 15) if v_end is not None else []
    j_real = (find_j_motifs(frames, j_start - 30, j_start + 90, allow_weak=True)
              if j_start is not None else [])

    c_opts = [(p, True) for p in c_real]
    if not c_opts and v_end is not None:
        c_opts = [(v_end - c_offset, False)]   # v8: per-locus, was global 15

    j_opts = [(p, True, motif) for p, _tier, motif in j_real]
    if not j_opts and j_start is not None:
        j_opts = [(j_start + EXPECTED_J_OFFSET, False, "....")]

    if not c_opts or not j_opts:
        return None

    best = None

    for c_pos, c_is_real in c_opts:
        for j_pos, j_is_real, end_motif in j_opts:

            p_c, p_j = c_pos, j_pos
            if not c_is_real and j_is_real:
                p_c -= (p_c - p_j) % 3
            elif not j_is_real:
                p_j -= (p_j - p_c) % 3

            if p_j <= p_c or (p_j - p_c) % 3 != 0:
                continue
            if p_c < 0 or p_j + 3 > frames.length:
                continue

            n_aa = (p_j - p_c) // 3 - 1
            if n_aa < min_len or n_aa > max_len:
                continue

            cdr_ntseq = frames.seq[p_c + 3:p_j]
            cdr_aa = str(Seq(cdr_ntseq).translate())

            # Prefer real anchors, then a length close to the locus norm.
            rank = (c_is_real + j_is_real, -abs(n_aa - expected_len))
            if best is None or rank > best["rank"]:
                best = {
                    "rank": rank,
                    "p_c": p_c,
                    "p_j": p_j,
                    "frame": p_c % 3,
                    "nt_start": p_c + 3,
                    "nt_end": p_j,
                    "cdr_ntseq": cdr_ntseq,
                    "cdr_aa": cdr_aa,
                    "junction_ntseq": frames.seq[p_c:p_j + 3],
                    "junction_aa": str(Seq(frames.seq[p_c:p_j + 3]).translate()),
                    "score": 0.0,
                    "start_motif": "".join(
                        x if x else "?" for x in
                        (frames.aa_at(p_c - 6), frames.aa_at(p_c - 3),
                         frames.aa_at(p_c) or "?")
                    ),
                    "end_motif": end_motif,
                    "search_method": "position_%s%s" % (
                        "motif" if c_is_real else "inferred",
                        "_motif" if j_is_real else "_inferred",
                    ),
                    "anchor_inferred": not (c_is_real and j_is_real),
                    "repair": "none",
                    "repair_confident": False,
                    "frame_status": (
                        "stop_codon" if "*" in cdr_aa else "productive"
                    ),
                    "productive": "*" not in cdr_aa and "X" not in cdr_aa,
                }

    if best is not None:
        best.pop("rank", None)
    return best


def qc_of(cand):

    if cand["frame_status"] == "stop_codon" or "*" in cand["cdr_aa"]:
        return QC_STOP
    if cand.get("anchor_inferred") or not anchors_canonical(cand):
        return QC_LOW
    if cand["frame_status"] == "out_of_frame":
        return QC_PASS if cand.get("repair_confident") else QC_LOW
    if cand["frame_status"] == "productive":
        return QC_PASS
    return QC_LOW



def search_oriented(frames, end_residue, expected_len, v_end, j_start, j_end,
                    min_len, max_len, allow_weak=False,
                    c_offset=EXPECTED_C_OFFSET):

    best = None
    have_v = v_end is not None
    have_j = j_start is not None

    for pass_cfg in SEARCH_PASSES:

        requires = pass_cfg["requires"]
        if requires == "any" and not (have_v or have_j):
            continue
        if requires == "both" and not (have_v and have_j):
            continue

        if (
            pass_cfg.get("relaxed", False)
            and best is not None
            and anchors_canonical(best)
        ):
            continue

        eff_v_end = v_end if pass_cfg["use_v"] else None
        eff_j_start = j_start if pass_cfg["use_j"] else None
        eff_j_end = j_end if pass_cfg["use_j"] else None

        # With no positional evidence at all, scan the whole read.
        if eff_v_end is None and eff_j_start is None:
            c_lo, c_hi = 0, frames.length
            j_lo, j_hi = 0, frames.length
        else:
            if eff_v_end is not None:
                c_lo = eff_v_end + pass_cfg["c_lo"]
                c_hi = eff_v_end + pass_cfg["c_hi"]
            else:
                c_lo = eff_j_start + pass_cfg["j_lo"] - 3 * (max_len + 1)
                c_hi = eff_j_start + pass_cfg["j_hi"] - 3 * min_len

            if eff_j_start is not None:
                j_lo = eff_j_start + pass_cfg["j_lo"]
                j_hi = eff_j_start + pass_cfg["j_hi"]
            else:
                j_lo = c_lo + 3 * (min_len + 1)
                j_hi = c_hi + 3 * (max_len + 1)

        require_canonical = eff_v_end is None
        relaxed = pass_cfg.get("relaxed", False)
        canonical_only = pass_cfg.get("canonical_only", False)
        pass_best = None

        cys = find_cys(frames, c_lo, c_hi)
        if not cys:
            continue

        motifs = find_j_motifs(frames, j_lo, j_hi, allow_weak=allow_weak)
        if not motifs:
            continue

        if any(tier == 2 for _, tier, _ in motifs):
            motifs = [m for m in motifs if m[1] == 2]

        for p_c in cys:
            for p_j, j_tier, end_motif in motifs:

                if p_j <= p_c:
                    continue

                nt_len = p_j - p_c - 3
                n_aa = nt_len // 3
                if n_aa < min_len or n_aa > max_len:
                    continue

                in_frame = nt_len % 3 == 0
                has_stop = in_frame and frames.has_stop_between(p_c + 3, p_j)

                if relaxed:
                    if j_tier != 2 or frames.aa_at(p_c - 6) != "Y":
                        continue
                    if in_frame and not has_stop:
                        continue
                else:
                    if not in_frame or has_stop:
                        continue

                if require_canonical and (
                    j_tier != 2 or frames.aa_at(p_c - 6) != "Y"
                ):
                    continue

                if canonical_only:
                    t122 = frames.aa_at(p_j + 12)
                    if (
                        j_tier != 2
                        or frames.aa_at(p_c - 6) != "Y"
                        or not (t122 in ("T", "A")
                                or fr4_support(frames, p_j) >= FR4_MIN_SUPPORT)
                    ):
                        continue

                score, start_motif = score_candidate(
                    frames, p_c, p_j, j_tier, end_residue, expected_len,
                    eff_v_end, eff_j_start, eff_j_end, c_offset,
                )

                nt_start = p_c + 3
                nt_end = p_j
                cdr_ntseq = frames.seq[nt_start:nt_end]
                junction_ntseq = frames.seq[p_c:p_j + 3]

                repair = "none"
                repair_confident = False

                if in_frame:
                    cdr_aa = str(Seq(cdr_ntseq).translate())
                else:
                    cdr_aa, repair, repair_confident = translate_frameshifted(
                        frames, p_c, p_j
                    )

                junction_aa = str(
                    Seq(junction_ntseq[: len(junction_ntseq) // 3 * 3]).translate()
                )

                if "X" in cdr_aa:
                    score -= 1.0

                if not in_frame:
                    frame_status = "out_of_frame"
                elif has_stop or "*" in cdr_aa:
                    frame_status = "stop_codon"
                elif "X" in cdr_aa:
                    frame_status = "ambiguous"
                else:
                    frame_status = "productive"

                cand = {
                    "p_c": p_c,
                    "p_j": p_j,
                    "frame": p_c % 3,
                    "nt_start": nt_start,
                    "nt_end": nt_end,
                    "cdr_ntseq": cdr_ntseq,
                    "cdr_aa": cdr_aa,
                    "junction_ntseq": junction_ntseq,
                    "junction_aa": junction_aa,
                    "frame_status": frame_status,
                    "productive": frame_status == "productive",
                    "score": score,
                    "start_motif": start_motif,
                    "end_motif": end_motif,
                    "search_method": pass_cfg["name"],
                    "anchor_inferred": False,
                    "repair": repair,
                    "repair_confident": repair_confident,
                }

                if pass_best is None or score > pass_best["score"] or (
                    score == pass_best["score"] and p_c < pass_best["p_c"]
                ):
                    pass_best = cand

        if pass_best is None:
            continue

        if best is None or rank_key(pass_best) > rank_key(best):
            best = pass_best

        if is_canonical(best):
            return best

    return best


IMGT_CYS104_GAPPED = 309

V_SEG_UPSTREAM = 90

V_USABLE = dict(min_len=25, min_ident=0.75)
J_USABLE = dict(min_len=15, min_ident=0.75)
V_CLEAN = dict(min_len=40, min_ident=0.85)
J_CLEAN = dict(min_len=20, min_ident=0.85)

MAX_EXTRAPOLATION = 6


def _norm_gene(name):
    """'IGHV1-18*01' / 'IGHV1-18_01' / 'TRAV14/DV4*01' -> (gene, '01')."""
    s = re.split(r"[,; ]", str(name).strip().upper())[0]
    m = re.match(r"^(.*?)[*_](\d+)$", s)
    if m:
        gene, allele = m.group(1), m.group(2).zfill(2)
    else:
        gene, allele = s, None
    return re.sub(r"[^A-Z0-9-]", "", gene.replace("/", "-")), allele


def _is_na(value):
    return value is None or str(value).strip().upper() in (
        "", "NA", "NAN", "NONE", ".")


class GermlineRef:

    def __init__(self, ref_dir):
        self.ref_dir = ref_dir
        self.species = Counter()
        self.v, self.j = {}, {}
        self.v_by_gene, self.j_by_gene, self.j_by_locus = {}, {}, {}

        for path in sorted(glob.glob(os.path.join(ref_dir, "*V.fasta*"))):
            self._load_v(path)
        for path in sorted(glob.glob(os.path.join(ref_dir, "*J.fasta*"))):
            self._load_j(path)

        if not self.v or not self.j:
            raise ValueError("no IMGT V and J FASTA found in %s" % ref_dir)

    def _record_species(self, fields):
        if len(fields) > 2 and fields[2].strip():
            self.species[fields[2].strip().split("_")[0]] += 1

    @staticmethod
    def _records(path):
        header, buf = None, []
        with open(path) as handle:
            for line in handle:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if header is not None:
                        yield header, "".join(buf)
                    header, buf = line[1:], []
                else:
                    buf.append(line)
        if header is not None:
            yield header, "".join(buf)

    def _load_v(self, path):
        c = IMGT_CYS104_GAPPED
        for header, gapped in self._records(path):
            fields = header.split("|")
            name = fields[1] if len(fields) > 1 else fields[0]
            gapped = gapped.upper()
            # Partial V-REGIONs that stop before Cys104 carry no anchor.
            if len(gapped) < c + 3 or "." in gapped[c:c + 3]:
                continue
            key = _norm_gene(name)
            if key in self.v:
                continue
            self._record_species(fields)
            self.v[key] = (gapped.replace(".", ""), c - gapped[:c].count("."))
            self.v_by_gene.setdefault(key[0], []).append(key)

    def _load_j(self, path):
        for header, seq in self._records(path):
            fields = header.split("|")
            name = fields[1] if len(fields) > 1 else fields[0]
            seq = seq.upper().replace(".", "")
            frame = to_int(fields[7]) if len(fields) > 7 else None
            frames_try = [frame - 1] if frame else [0, 1, 2]

            anchor = None
            for pattern in (r"[WF]G.G", r"[WF]G..|[WF]..G"):
                for f in frames_try:
                    body = seq[f:]
                    body = body[: len(body) // 3 * 3]
                    m = re.search(pattern, str(Seq(body).translate()))
                    if m:
                        anchor = f + 3 * m.start()
                        break
                if anchor is not None:
                    break
            if anchor is None:
                continue

            key = _norm_gene(name)
            if key in self.j:
                continue
            self.j[key] = (seq, anchor)
            self.j_by_gene.setdefault(key[0], []).append(key)
            self.j_by_locus.setdefault(locus_of(key[0]), []).append(key)

    @staticmethod
    def _lookup(table, by_gene, name):
        if _is_na(name):
            return None
        gene, allele = _norm_gene(name)
        if (gene, allele) in table:
            return (gene, allele)
        # Allele absent from this reference: any allele of the same gene.
        cands = by_gene.get(gene)
        return sorted(cands)[0] if cands else None

    def v_key(self, name):
        return self._lookup(self.v, self.v_by_gene, name)

    def j_key(self, name):
        return self._lookup(self.j, self.j_by_gene, name)

    def j_keys_for_locus(self, locus):
        return list(self.j_by_locus.get(locus, []))


def default_germline_dir():
    here = os.path.dirname(os.path.abspath(__file__))
    for name in ("IMGT_gapped", "IMGT2025"):
        path = os.path.join(here, name)
        if os.path.isdir(path):
            return path
    return None


def load_germline(germline, verbose=False):

    if germline is None or isinstance(germline, GermlineRef):
        return germline
    path = str(germline)
    if not os.path.isdir(path):
        print(f"[cdr3] warning: germline reference {path} not found; "
              f"running without the germline fallback", file=sys.stderr)
        return None
    try:
        return GermlineRef(path)
    except ValueError as exc:
        print(f"[cdr3] warning: {exc}; running without the germline fallback",
              file=sys.stderr)
        return None


_ALIGNER = None


def _aligner():
    global _ALIGNER
    if _ALIGNER is None:
        a = PairwiseAligner()
        a.mode = "local"
        a.match_score = 2
        a.mismatch_score = -3
        a.open_gap_score = -5
        a.extend_gap_score = -2
        _ALIGNER = a
    return _ALIGNER


def map_anchor(read, lo, hi, ref, ref_pos):

    lo, hi = max(0, lo), min(len(read), hi)
    if hi - lo < 20 or not ref:
        return None
    target = read[lo:hi]
    try:
        aln = _aligner().align(target, ref)[0]
    except (IndexError, ValueError, OverflowError):
        return None

    t_blocks, r_blocks = aln.aligned
    if len(t_blocks) == 0:
        return None

    matches = aligned = 0
    pos = guess = best_dist = None
    for (ts, te), (rs, re_) in zip(t_blocks, r_blocks):
        ts, te, rs, re_ = int(ts), int(te), int(rs), int(re_)
        aligned += te - ts
        matches += sum(a == b for a, b in zip(target[ts:te], ref[rs:re_]))
        if rs <= ref_pos < re_:
            pos = ts + (ref_pos - rs)
        elif pos is None:
            d = rs - ref_pos if ref_pos < rs else ref_pos - re_ + 1
            if best_dist is None or d < best_dist:
                best_dist, guess = d, ts + (ref_pos - rs)

    exact = pos is not None
    if not exact:
        if best_dist is None or best_dist > MAX_EXTRAPOLATION:
            return None
        pos = guess

    return {
        "pos": lo + pos,
        "exact": exact,
        "score": float(aln.score),
        "identity": matches / aligned if aligned else 0.0,
        "aln_len": aligned,
    }


def _passes(m, rule):
    return (m is not None and m["aln_len"] >= rule["min_len"]
            and m["identity"] >= rule["min_ident"])


def _is_clean(m, rule):
    return _passes(m, rule) and m["exact"]


def _j_tier_at(frames, p):
    """Tier of a J motif starting exactly at p (-1 if none)."""
    hits = find_j_motifs(frames, p, p + 1, allow_weak=True)
    return hits[0][1] if hits else -1


def germline_locate(frames, ref, v_key, j_keys, locus_j_keys,
                    v_end, j_start, j_end, min_len, max_len):

    if ref is None or v_key is None or v_end is None:
        return None

    v_seq, v_cys = ref.v[v_key]
    seg_lo = max(0, v_cys - V_SEG_UPSTREAM)
    vmap = map_anchor(frames.seq, v_end - 150, v_end + 60,
                      v_seq[seg_lo:], v_cys - seg_lo)
    if not _passes(vmap, V_USABLE):
        return None

    p_c = vmap["pos"]
    if not vmap["exact"]:
        # Extrapolated: accept a real Cys one codon either side (same frame).
        for d in (0, -3, 3):
            if frames.aa_at(p_c + d) == "C":
                p_c += d
                break
    if p_c < 0:
        return None

    def j_try(lo, hi, keys):
        best = None
        for key in keys:
            j_seq, j_anchor = ref.j[key]
            m = map_anchor(frames.seq, lo, hi, j_seq, j_anchor)
            if not _passes(m, J_USABLE):
                continue
            n_aa = (m["pos"] - p_c) // 3 - 1
            if m["pos"] <= p_c or not (min_len <= n_aa <= max_len):
                continue
            if best is None or m["score"] > best["score"]:
                best = dict(m, key=key)
        return best

    jmap, j_window = None, None
    if j_start is not None and j_keys:
        hi = (j_end if j_end is not None else j_start + 60) + 60
        jmap = j_try(j_start - 60, hi, j_keys)
        j_window = "j_coord"
    if jmap is None:

        lo = p_c + 3 * (min_len + 1) - 30
        hi = p_c + 3 * (max_len + 1) + 80
        keys = j_keys or locus_j_keys
        jmap = j_try(lo, hi, keys)
        if jmap is None and j_keys and locus_j_keys:
            jmap = j_try(lo, hi, locus_j_keys)
        j_window = "cys_derived"

    p_j = None
    if jmap is not None:
        p_j = jmap["pos"]
        if not jmap["exact"]:
            for d in (0, -3, 3):
                if _j_tier_at(frames, p_j + d) >= 1:
                    p_j += d
                    break
        if p_j + 3 > frames.length:
            p_j = None

    return {
        "p_c": p_c, "p_j": p_j, "vmap": vmap, "jmap": jmap,
        "j_key": jmap["key"] if jmap else None, "j_window": j_window,
    }


def germline_call(frames, loc, end_residue, expected_len,
                  v_end, j_start, j_end, min_len, max_len, c_offset):
    """Build a candidate from germline-placed anchors (fallback steps 2-3)."""
    if loc is None or loc["p_j"] is None:
        return None

    p_c, p_j = loc["p_c"], loc["p_j"]
    nt_len = p_j - p_c - 3
    n_aa = nt_len // 3
    if p_j <= p_c or not (min_len <= n_aa <= max_len):
        return None

    c_found = frames.aa_at(p_c) == "C"
    j_tier = _j_tier_at(frames, p_j)
    j_found = j_tier >= 1
    n_found = int(c_found) + int(j_found)

    in_frame = nt_len % 3 == 0
    cdr_ntseq = frames.seq[p_c + 3:p_j]
    junction_ntseq = frames.seq[p_c:p_j + 3]

    repair, repair_confident = "none", False
    if in_frame:
        cdr_aa = str(Seq(cdr_ntseq).translate())
    else:
        cdr_aa, repair, repair_confident = translate_frameshifted(frames, p_c, p_j)
    junction_aa = str(Seq(junction_ntseq[: len(junction_ntseq) // 3 * 3]).translate())

    if not in_frame:
        frame_status = "out_of_frame"
    elif "*" in cdr_aa:
        frame_status = "stop_codon"
    elif "X" in cdr_aa:
        frame_status = "ambiguous"
    else:
        frame_status = "productive"
    productive = frame_status == "productive"

    score, start_motif = score_candidate(
        frames, p_c, p_j, max(j_tier, 0), end_residue, expected_len,
        v_end, j_start, j_end, c_offset,
    )
    end_motif = "".join(x if x else "?" for x in (
        frames.aa_at(p_j), frames.aa_at(p_j + 3),
        frames.aa_at(p_j + 6), frames.aa_at(p_j + 9)))

    vmap, jmap = loc["vmap"], loc["jmap"]
    clean = _is_clean(vmap, V_CLEAN) and _is_clean(jmap, J_CLEAN)

    if not productive:
        conf = "low"
    elif n_found >= 1:
        conf = "medium"
    else:
        conf = "medium" if clean else "low"

    method = {2: "germline_both_motif", 1: "germline_one_motif",
              0: "germline_no_motif"}[n_found]

    return {
        "p_c": p_c, "p_j": p_j, "frame": p_c % 3,
        "nt_start": p_c + 3, "nt_end": p_j,
        "cdr_ntseq": cdr_ntseq, "cdr_aa": cdr_aa,
        "junction_ntseq": junction_ntseq, "junction_aa": junction_aa,
        "frame_status": frame_status, "productive": productive,
        "score": score, "start_motif": start_motif, "end_motif": end_motif,
        "search_method": method,
        "anchor_inferred": n_found < 2,
        "repair": repair, "repair_confident": repair_confident,
        "conf_override": conf,
        "anchor_source": "germline",
        "germline_v_identity": round(vmap["identity"], 3),
        "germline_j_identity": round(jmap["identity"], 3),
        "germline_j": "%s*%s" % loc["j_key"] if loc["j_key"] else "NA",
        "germline_j_window": loc["j_window"],
    }


def germline_check(cand, loc):
    """Compare a call's anchors against the germline-derived positions."""
    if loc is None:
        return "na"
    c_ok = loc["p_c"] == cand["p_c"]
    if loc["p_j"] is None:
        return "agree_v_only" if c_ok else "disagree_c"
    j_ok = loc["p_j"] == cand["p_j"]
    if c_ok and j_ok:
        return "agree"
    if c_ok:
        return "disagree_j"
    if j_ok:
        return "disagree_c"
    return "disagree_both"


# ============================================================
# Confidence label
# ============================================================

def confidence_of(cand, v_end, j_start):

    if cand.get("conf_override"):
        return cand["conf_override"]
    if cand.get("anchor_inferred"):
        return "low"
    if not cand["productive"] or not is_canonical(cand):
        return "medium" if cand["score"] >= 6.0 else "low"

    both_coords = v_end is not None and j_start is not None

    if cand["search_method"] == "anchored" and both_coords:
        return "high"
    if cand["score"] >= 7.0:
        return "high"
    if cand["score"] >= 4.0:
        return "medium"
    return "low"



def read_fasta(path, wanted=None):

    seqs = {}
    seq_id = None
    buf = []

    def store():
        if seq_id is not None and (wanted is None or seq_id in wanted):
            seqs.setdefault(seq_id, []).append("".join(buf))

    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                store()
                seq_id = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)

    store()
    return seqs


def select_record(records, coords, v_seq=None):
 
    if len(records) == 1:
        return 0, records[0]

    need = max([c for c in coords if c is not None], default=0)
    fits = [(i, r) for i, r in enumerate(records) if len(r) >= need]
    if not fits:
        fits = list(enumerate(records))

    probe = "" if v_seq is None else str(v_seq).strip().upper().replace("-", "")
    if probe and probe not in ("NA", "NAN", "NONE", "."):
        for i, r in fits:
            up = r.upper()
            if probe in up or probe in str(Seq(up).reverse_complement()):
                return i, r

    return max(fits, key=lambda ir: len(ir[1]))



REQUIRED_COLUMNS = ("Query",)

COORDINATE_COLUMNS = (
    "v_querystart", "v_queryend", "j_querystart", "j_queryend",
)


def _load_table(table, sep):
    """Accept a path, a file-like object, or a DataFrame."""
    if isinstance(table, pd.DataFrame):
        frame = table.copy()
    else:
        frame = pd.read_csv(table, sep=sep)

    frame.columns = frame.columns.str.strip()

    missing = [c for c in REQUIRED_COLUMNS if c not in frame.columns]
    if missing:
        raise ValueError(
            "annotation table is missing required column(s): %s; got %s"
            % (", ".join(missing), ", ".join(map(str, frame.columns)))
        )

    return frame


def _load_fasta(fasta, wanted):
    """Accept a path or an already-loaded {id: seq} / {id: [seq, ...]} dict."""
    if isinstance(fasta, dict):
        loaded = {}
        for key, value in fasta.items():
            key = str(key)
            if wanted is not None and key not in wanted:
                continue
            loaded[key] = [value] if isinstance(value, str) else list(value)
        return loaded

    return read_fasta(fasta, wanted=wanted)


# ============================================================
# Main entry point
# ============================================================

def extract_cdr3(table=None, fasta=None, out_tsv=None, out_bed=None, sep="\t",
                 min_len=3, max_len=45, min_score=None, allow_weak_j=False,
                 verbose=False, germline=None, germline_check_all=True):
 
    if table is None:
        # No annotation at all: take every read in the FASTA and rely purely
        # on the canonical Y-x-C ... [WF]G-x-G signature.
        fasta_dict = _load_fasta(fasta, wanted=None)
        table = pd.DataFrame({"Query": sorted(fasta_dict)})
        queries = set(table["Query"])
    else:
        table = _load_table(table, sep)
        queries = set(table["Query"].astype(str))
        fasta_dict = _load_fasta(fasta, wanted=queries)

    if verbose and not any(c in table.columns for c in COORDINATE_COLUMNS):
        print(
            "[cdr3] note: no V/J coordinate columns found; falling back to a "
            "whole-read canonical scan (lower recall)",
            file=sys.stderr,
        )

    if verbose:
        print(
            f"[cdr3] {len(table)} rows, "
            f"{len(fasta_dict)}/{len(queries)} sequences found in FASTA"
            f" ({sum(len(v) for v in fasta_dict.values()) - len(fasta_dict)}"
            f" duplicate records)",
            file=sys.stderr,
        )

    ref = load_germline(germline)
    if verbose:
        if ref is None:
            print("[cdr3] germline fallback disabled (no reference)",
                  file=sys.stderr)
        else:
            species = ", ".join(s for s, _ in ref.species.most_common()) or "?"
            print(f"[cdr3] germline: {len(ref.v)} V / {len(ref.j)} J alleles "
                  f"({species}) from {ref.ref_dir}", file=sys.stderr)

    cdr3_results = []
    bed_data = []
    stats = Counter()

    # Orientation is a property of (query, strand); cache the translation.
    frame_cache = {}

    def get_frames(query, seq, reverse, rec_idx=0):
        key = (query, rec_idx, reverse)
        if key not in frame_cache:
            oriented = str(Seq(seq).reverse_complement()) if reverse else seq
            frame_cache[key] = Frames(oriented)
        return frame_cache[key]

    for _, row in table.iterrows():

        query = str(row["Query"])
        v_gene = str(row.get("v_gene", "NA"))
        j_gene = str(row.get("j_gene", "NA"))
        strand = str(row.get("strand", "NA")).strip()

        if query not in fasta_dict:
            stats["no_fasta"] += 1
            if verbose:
                print(f"WARNING: {query} not found in FASTA", file=sys.stderr)
            continue

        # --- plus-strand alignment coordinates (1-based inclusive) --------
        v_qs, v_qe = to_int(row.get("v_querystart")), to_int(row.get("v_queryend"))
        j_qs, j_qe = to_int(row.get("j_querystart")), to_int(row.get("j_queryend"))

        records = fasta_dict[query]
        rec_idx, nt_seq = select_record(
            records, (v_qs, v_qe, j_qs, j_qe), row.get("v_seq"),
        )
        nt_seq = nt_seq.upper()
        seq_len = len(nt_seq)

        if len(records) > 1:
            stats["duplicate_read_id"] += 1

        locus = locus_of(v_gene) or locus_of(j_gene)

        if locus is None:
            stats["locus_unknown"] += 1
            end_residue = None            # no basis to prefer W over F
            expected_len = DEFAULT_EXPECTED_LEN
            c_offset = EXPECTED_C_OFFSET
        else:
            end_residue = LOCUS_END_RESIDUE[locus]
            expected_len = LOCUS_EXPECTED_LEN.get(locus, DEFAULT_EXPECTED_LEN)
            c_offset = LOCUS_C_OFFSET.get(locus, EXPECTED_C_OFFSET)

        # --- which orientations to try -------------------------------------
        if strand == "Plus/Plus":
            orientations = [False]
        elif strand == "Plus/Minus":
            orientations = [True]
        else:
            orientations = [False, True]

        v_key = j_key = None
        locus_j_keys = []
        if ref is not None:
            v_key = ref.v_key(v_gene)
            j_key = ref.j_key(j_gene)
            locus_j_keys = ref.j_keys_for_locus(locus) if locus else []
        j_keys = [j_key] if j_key else []

        best = None
        best_meta = None
        best_rank = None

        for reverse in orientations:

            frames = get_frames(query, nt_seq, reverse, rec_idx)

            # Map plus-strand [start-1, end) onto the oriented sequence.
            if reverse:
                v_end = seq_len - v_qs + 1 if v_qs is not None else None
                j_start = seq_len - j_qe if j_qe is not None else None
                j_end = seq_len - j_qs + 1 if j_qs is not None else None
            else:
                v_end = v_qe if v_qe is not None else None
                j_start = j_qs - 1 if j_qs is not None else None
                j_end = j_qe if j_qe is not None else None

            cand = search_oriented(
                frames, end_residue, expected_len,
                v_end, j_start, j_end, min_len, max_len,
                allow_weak=allow_weak_j, c_offset=c_offset,
            )

            canonical = cand is not None and anchors_canonical(cand)
            loc = None
            if ref is not None and (not canonical or germline_check_all):
                loc = germline_locate(
                    frames, ref, v_key, j_keys, locus_j_keys,
                    v_end, j_start, j_end, min_len, max_len,
                )

            if canonical:
                # Step 1: both anchors found by motif -- v7 call as is.
                cand["anchor_source"] = "motif"
                tier = 4
            else:
                # Steps 2-3: place the missing side(s) from the germline.
                g = germline_call(
                    frames, loc, end_residue, expected_len,
                    v_end, j_start, j_end, min_len, max_len, c_offset,
                )
                if g is not None and (g["conf_override"] == "medium"
                                      or cand is None):
                    cand, tier = g, (3 if g["conf_override"] == "medium" else 1)
                elif cand is not None:
                    cand["anchor_source"] = "motif_noncanonical"
                    tier = 2
                else:
                    cand = rescue_by_position(
                        frames, end_residue, v_end, j_start, j_end,
                        min_len, max_len, c_offset=c_offset,
                        expected_len=expected_len,
                    )
                    if cand is not None:
                        cand["anchor_source"] = "offset"
                        cand["conf_override"] = "low"
                    tier = 0

            if cand is None:
                continue

            rank = (tier, cand["score"])
            if best is None or rank > best_rank:
                best, best_rank = cand, rank
                best_meta = (reverse, frames, v_end, j_start, loc)

        if best is None:
            stats["not_found"] += 1
            if verbose:
                print(f"WARNING: no CDR3 found for {query}", file=sys.stderr)
            continue

        if min_score is not None and best["score"] < min_score:
            stats["below_min_score"] += 1
            continue

        reverse, frames, v_end, j_start, loc = best_meta
        confidence = confidence_of(best, v_end, j_start)
        qc = qc_of(best)
        g_check = germline_check(best, loc) if ref is not None else "na"
        if (best.get("anchor_source") == "motif_noncanonical"
                and g_check.startswith("disagree")):
            # Degenerate anchors AND the germline puts them elsewhere.
            confidence = "low"
        stats[f"source_{best.get('anchor_source', 'motif')}"] += 1
        stats[f"germline_check_{g_check}"] += 1

        stats["found"] += 1
        stats[f"qc_{qc}"] += 1
        stats[f"method_{best['search_method']}"] += 1
        stats[f"conf_{confidence}"] += 1
        stats[f"status_{best['frame_status']}"] += 1

        if reverse:
            q_start = seq_len - best["nt_end"]
            q_end = seq_len - best["nt_start"]
            bed_strand = "-"
        else:
            q_start = best["nt_start"]
            q_end = best["nt_end"]
            bed_strand = "+"

        resolved_strand = strand
        if strand not in ("Plus/Plus", "Plus/Minus"):
            resolved_strand = "Plus/Minus" if reverse else "Plus/Plus"

        cdr3_results.append({
            "Query": query,
            "cdr_ntseq": best["cdr_ntseq"],
            "cdr_aa": best["cdr_aa"],
            "strand": resolved_strand,
            "frame": best["frame"],
            "search_method": best["search_method"],
            "locus": locus or "unknown",
            "v_gene": v_gene,
            "j_gene": j_gene,
            "cdr3_len": len(best["cdr_ntseq"]) // 3,
            "frame_status": best["frame_status"],
            "productive": best["productive"],
            "qc": qc,
            "anchor_inferred": best.get("anchor_inferred", False),
            "repair": best.get("repair", "none"),
            "junction_aa": best["junction_aa"],
            "junction_ntseq": best["junction_ntseq"],
            "score": round(best["score"], 3),
            "confidence": confidence,
            "start_motif": best["start_motif"],
            "end_motif": best["end_motif"],
            "cdr_start": q_start,
            "cdr_end": q_end,
            "anchor_source": best.get("anchor_source", "motif"),
            "germline_check": g_check,
            "germline_v_identity": best.get("germline_v_identity"),
            "germline_j_identity": best.get("germline_j_identity"),
            "germline_j": best.get("germline_j"),
        })

        bed_data.append({
            "chrom": query,
            "start": q_start,
            "end": q_end,
            "name": best["cdr_aa"],
            "score": int(max(0, min(1000, round(best["score"] * 50)))),
            "strand": bed_strand,
        })

    cdr3_df = pd.DataFrame(cdr3_results, columns=[
        "Query", "cdr_ntseq", "cdr_aa", "strand", "frame", "search_method",
        "locus", "v_gene", "j_gene", "cdr3_len", "frame_status", "productive",
        "qc", "anchor_inferred", "repair",
        "junction_aa", "junction_ntseq", "score", "confidence",
        "start_motif", "end_motif", "cdr_start", "cdr_end",
        "anchor_source", "germline_check", "germline_v_identity",
        "germline_j_identity", "germline_j",
    ])

    bed_df = pd.DataFrame(bed_data, columns=[
        "chrom", "start", "end", "name", "score", "strand",
    ])

    cdr3_df.attrs["stats"] = dict(stats)

    if out_tsv is not None:
        cdr3_df.to_csv(out_tsv, sep="\t", index=False)

    if out_bed is not None:
        bed_df.to_csv(out_bed, sep="\t", index=False, header=False)

    if verbose:
        total = len(table)
        found = stats["found"]
        print(
            f"[cdr3] CDR3 called for {found}/{total} rows "
            f"({100.0 * found / total:.1f}%)",
            file=sys.stderr,
        )
        for key in sorted(stats):
            if key != "found":
                print(f"[cdr3]   {key}: {stats[key]}", file=sys.stderr)

    return cdr3_df


def cdr3_extract(df, fasta_file, output_bed=None, output_cdr3=None, **kwargs):
    """Backward-compatible alias for v4/v5 callers."""
    return extract_cdr3(
        table=df, fasta=fasta_file,
        out_tsv=output_cdr3, out_bed=output_bed,
        **kwargs
    )


def main():
    parser = argparse.ArgumentParser(
        description="Extract CDR3 sequences using V/J alignment anchors.",
    )
    parser.add_argument("--table", "-t", default=None,
                        help="TSV with Query and, optionally, v_gene/j_gene/"
                             "strand and v_querystart/v_queryend/j_querystart/"
                             "j_queryend.  Omit to scan every read in the FASTA "
                             "with no annotation at all.")
    parser.add_argument("--fasta", "-f", required=True)
    parser.add_argument("--out-cdr3", "-o", default=None)
    parser.add_argument("--out-bed", "-b", default=None)
    parser.add_argument("--min-len", type=int, default=3,
                        help="minimum CDR3-IMGT length in aa (default 3)")
    parser.add_argument("--max-len", type=int, default=45,
                        help="maximum CDR3-IMGT length in aa (default 45)")
    parser.add_argument("--min-score", type=float, default=None,
                        help="drop calls scoring below this (default: keep all; "
                             "filter on the score/confidence columns instead)")
    parser.add_argument("--allow-weak-j", action="store_true",
                        help="also accept J anchors with no glycine in [WF]G.G "
                             "(raises recall, lowers precision)")
    parser.add_argument("--germline-dir", default=None,
                        help="IMGT V (gapped) / J FASTA directory for the "
                             "germline fallback; must match the species "
                             "(default: IMGT_gapped/ or IMGT2025/ next to "
                             "this script, i.e. human)")
    parser.add_argument("--no-germline", action="store_true",
                        help="disable the germline fallback (v7 behaviour)")
    parser.add_argument("--no-germline-check", action="store_true",
                        help="skip cross-checking motif calls against germline")
    parser.add_argument("--quiet", action="store_true")

    args = parser.parse_args()

    extract_cdr3(
        table=args.table,
        fasta=args.fasta,
        out_bed=args.out_bed,
        out_tsv=args.out_cdr3,
        min_len=args.min_len,
        max_len=args.max_len,
        min_score=args.min_score,
        allow_weak_j=args.allow_weak_j,
        verbose=not args.quiet,
        germline=(None if args.no_germline
                  else args.germline_dir or default_germline_dir()),
        germline_check_all=not args.no_germline_check,
    )


if __name__ == "__main__":
    main()
