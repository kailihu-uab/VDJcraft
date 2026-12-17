"""CDR1 / CDR2 extraction by IMGT unique numbering.
"""
import functools
import re

from error_correct import align, rc
from shm import load_germline

CDR_NT = {"cdr1": (79, 114), "cdr2": (166, 195)}   # 1-based, inclusive, gapped
MIN_IDENTITY = 0.70      

CODON = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")
}


def translate(nt):
    if not nt or len(nt) % 3:
        return ""
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt), 3))


class GappedRef:

    def __init__(self, path):
#        self.gapped, is_gapped = load_germline(path)
        gapped, is_gapped = load_germline(path)
        self.gapped = {k.replace("*", "_"): v for k, v in gapped.items()}
        if not is_gapped:
            raise SystemExit(f"{path}: reference is not IMGT-gapped")
        self.by_gene = {}
        for name in sorted(self.gapped):
            self.by_gene.setdefault(re.sub(r"_\d+$", "", name), name)

    def resolve(self, v_gene):
        """Exact allele if present, else the lowest-numbered allele of the gene."""
        name = str(v_gene).replace("*", "_")
        if name in self.gapped:
            return name
        return self.by_gene.get(re.sub(r"_\d+$", "", name))

    @functools.lru_cache(maxsize=None)
    def germline(self, allele):
        """(ungapped germline, gapped 1-based nt position of each ungapped base)."""
        g = self.gapped[allele]
        pos = [k + 1 for k, ch in enumerate(g) if ch != "."]
        return g.replace(".", "").upper(), pos


def _identity(germ, al):
    s, e = al["span"]
    cols = al["cols"]
    match = sum(1 for i in range(s, e) if cols.get(i) == germ[i])
    return match / max(e - s, 1)


@functools.lru_cache(maxsize=200000)
def _call(ref, allele, seq, strand):
    germ, gpos = ref.germline(allele)

    candidates = [rc(seq), seq] if strand == "Plus/Minus" else [seq, rc(seq)]

    best = None
    for read in candidates:
        al = align(germ, read)
        if al is None:
            continue
        ident = _identity(germ, al)
        if best is None or ident > best[0]:
            best = (ident, al)
        if best[0] >= MIN_IDENTITY and strand in ("Plus/Plus", "Plus/Minus"):
            break
    if best is None or best[0] < MIN_IDENTITY:
        return {k: "no_alignment" for k in CDR_NT}

    al = best[1]
    s, e = al["span"]
    out = {}
    for name, (lo, hi) in CDR_NT.items():
        idx = [i for i, p in enumerate(gpos) if lo <= p <= hi]
        if not idx:
            out[name] = "NA"
            continue
        first, last = idx[0], idx[-1]
        if first < s or last >= e:
            out[name] = "partial"          # read does not cover the whole CDR
            continue
        parts = []
        for i in idx:
            if i != first and i in al["ins"]:
                parts.append(al["ins"][i])
            parts.append(al["cols"].get(i, ""))
        out[name] = "".join(parts)
    return out


def extract_cdr12(df, ref, v_col="v_gene", seq_col="v_seq", strand_col="strand",
                  query_col="Query"):

    import pandas as pd

    if not isinstance(ref, GappedRef):
        ref = GappedRef(ref)
    rows = []
    for _, row in df.iterrows():
        v_gene = str(row[v_col])
        strand = str(row[strand_col]) if strand_col in df.columns else ""
        seq = re.sub(r"[^ACGTN]", "", str(row[seq_col]).upper())
        allele = ref.resolve(v_gene)
        if allele is None:
            res = {k: "no_germline" for k in CDR_NT}
        elif len(seq) < 50:
            res = {k: "no_v_seq" for k in CDR_NT}
        else:
            res = _call(ref, allele, seq, strand)
#        rec = {"Query": row[query_col], "v_gene": v_gene, "allele": allele or ".",
#               "strand": strand}
        rec = {"Query": row[query_col], "v_gene": v_gene, "allele": re.sub(r"_(\d+)$", r"*\1", allele) if allele else ".",
                "strand": strand}
        for k in CDR_NT:
            nt = res[k]
            rec[f"{k}_nt"] = nt
            rec[f"{k}_aa"] = translate(nt) if re.fullmatch(r"[ACGTN]+", nt) else ""
            if rec[f"{k}_aa"] == "" and re.fullmatch(r"[ACGTN]+", nt):
                rec[f"{k}_aa"] = "out_of_frame"
        rows.append(rec)
    cols = ["Query", "v_gene", "allele", "strand",
            "cdr1_nt", "cdr1_aa", "cdr2_nt", "cdr2_aa"]
    return pd.DataFrame(rows, columns=cols)
