"""Homology fallback of the in-silico PCR: the region of a primer pair found by similarity to the H37Rv product.

In-silico PCR (`insilico.py`) needs both primers to bind with at most 3 substitutions and no gaps. Genomes outside the
primers' scope often miss that (Corynebacterium durum: 4 substitutions under Mbak259r, a 2-nt indel under Mbak264r)
although the lab PCR amplifies them and their reads then find no reference. For amplicons marked `fallback=homology`
in `amplicons.tsv` (16S species identification only: no paralogs), a genome without a primer product gets the
homologous region instead:

1. seeds: exact 16-mers of the H37Rv product (the *template*, primers included) on both strands of every contig,
   clustered by diagonal into loci (one per rRNA operon copy);
2. anchors: at each locus each primer, extended by 20 template bases inward, is aligned with gaps (edit distance,
   IUPAC codes of the primer honoured) within ANCHOR_SLACK bases of its expected place; the primer part may carry
   at most MAX_PRIMER_EDITS and the whole anchor at most MAX_ANCHOR_EDITS edits per base (the inner bases are
   often a variable region, so the anchors only place the primer sites);
3. the genome bases from the forward to the reverse primer site are the product if their length is within
   LENGTH_TOLERANCE of the template's and their banded alignment to the template has at least MIN_REGION_IDENTITY:
   this is the homology check.

The products carry `method="homology"`; their mismatch counts are the edits (substitutions and gaps) of each primer.
"""
from __future__ import annotations

from .insilico import IUPAC, Product, revcomp

SEED_K = 16
SEED_STEP = 8
MIN_SEEDS = 3
CLUSTER_GAP = 50           # diagonals within this many bases are one locus
ANCHOR_INNER = 20          # template bases added to a primer on its inner side
ANCHOR_SLACK = 150         # search window around the expected primer site
MAX_PRIMER_EDITS = 0.5     # edits (gaps count) under one primer, per primer base: the site, not the binding, matters
MAX_ANCHOR_EDITS = 0.35    # edits per anchor base (random placement in the window gives about 0.4)
LENGTH_TOLERANCE = 0.25
MIN_REGION_IDENTITY = 0.7
BAND = 80                  # half-width of the band of the region alignment

_ALLOWED = {code: frozenset(bases) for code, bases in IUPAC.items()}


def _occurrences(seq: str, kmer: str) -> list[int]:
    found: list[int] = []
    pos = seq.find(kmer)
    while pos >= 0:
        found.append(pos)
        pos = seq.find(kmer, pos + 1)
    return found


def _loci(seq: str, template: str) -> list[int]:
    """Diagonals (sequence position of template position 0) where the template is seeded on `seq`."""
    diagonals: list[int] = []
    for t in range(0, len(template) - SEED_K + 1, SEED_STEP):
        kmer = template[t:t + SEED_K]
        if set(kmer) <= set("ACGT"):
            diagonals += [pos - t for pos in _occurrences(seq, kmer)]
    loci: list[int] = []
    cluster: list[int] = []
    for diagonal in sorted(diagonals):
        if cluster and diagonal - cluster[-1] > CLUSTER_GAP:
            if len(cluster) >= MIN_SEEDS:
                loci.append(cluster[len(cluster) // 2])
            cluster = []
        cluster.append(diagonal)
    if len(cluster) >= MIN_SEEDS:
        loci.append(cluster[len(cluster) // 2])
    return loci


def align_anchor(anchor: str, window: str, primer_rows: range, expected: int) -> tuple[int, int, int, int] | None:
    """Semiglobal edit-distance alignment of `anchor` (IUPAC) inside `window` (free window ends).

    Returns (window start, window end, total edits, edits on the anchor rows in `primer_rows`) of the best placement,
    ties broken by closeness of the end to `expected` + anchor length; None if the window is empty.
    """
    m, n = len(anchor), len(window)
    if n == 0:
        return None
    allowed = [_ALLOWED.get(c, frozenset()) for c in anchor]
    # dp[i][j]: edits aligning anchor[:i] to a suffix of window[:j]; move 0 diag, 1 up (anchor base unmatched), 2 left
    dp = [[0] * (n + 1)]
    moves = [[0] * (n + 1)]
    for i in range(1, m + 1):
        prev = dp[-1]
        row = [i] + [0] * n
        move = [1] + [0] * n
        bases = allowed[i - 1]
        for j in range(1, n + 1):
            best = prev[j - 1] + (0 if window[j - 1] in bases else 1)
            how = 0
            if prev[j] + 1 < best:
                best, how = prev[j] + 1, 1
            if row[j - 1] + 1 < best:
                best, how = row[j - 1] + 1, 2
            row[j] = best
            move[j] = how
        dp.append(row)
        moves.append(move)
    last = dp[m]
    end = min(range(n + 1), key=lambda j: (last[j], abs(j - m - expected)))
    i, k, edits_primer = m, end, 0
    while i > 0:
        how = moves[i][k]
        if how == 0:
            if window[k - 1] not in allowed[i - 1] and i - 1 in primer_rows:
                edits_primer += 1
            i, k = i - 1, k - 1
        elif how == 1:
            if i - 1 in primer_rows:
                edits_primer += 1
            i -= 1
        else:
            if i - 1 in primer_rows and i in primer_rows:  # a base inserted inside the primer
                edits_primer += 1
            k -= 1
    start, total = k, last[end]
    return start, end, total, edits_primer


def banded_edits(a: str, b: str, band: int = BAND) -> int:
    """Global edit distance of a and b within a diagonal band (large if the band is too narrow)."""
    big = len(a) + len(b)
    if abs(len(a) - len(b)) > band:
        return big
    prev = {j: j for j in range(0, min(len(b), band) + 1)}
    for i in range(1, len(a) + 1):
        row: dict[int, int] = {}
        for j in range(max(0, i - band), min(len(b), i + band) + 1):
            if j == 0:
                row[j] = i
                continue
            best = prev.get(j - 1, big) + (0 if a[i - 1] == b[j - 1] else 1)
            best = min(best, prev.get(j, big) + 1, row.get(j - 1, big) + 1)
            row[j] = best
        prev = row
    return prev.get(len(b), big)


def _region(seq: str, diagonal: int, template: str, forward: str, reverse: str) -> tuple[int, int, int, int] | None:
    """(start, end, forward edits, reverse edits) of the region at one locus of `seq`, or None."""
    lf, lr = len(forward), len(reverse)
    inner = min(ANCHOR_INNER, max(0, len(template) - lf - lr))
    # forward anchor: primer + inner template bases, expected at the diagonal
    f_anchor = forward + template[lf:lf + inner]
    f_lo = max(0, diagonal - ANCHOR_SLACK)
    f_window = seq[f_lo:max(f_lo, diagonal + len(f_anchor) + ANCHOR_SLACK)]
    found_f = align_anchor(f_anchor, f_window, range(lf), diagonal - f_lo)
    # reverse anchor: inner template bases + reverse complement of the primer, ending at diagonal + template length
    r_primer = revcomp(reverse)
    r_anchor = template[len(template) - lr - inner:len(template) - lr] + r_primer
    r_expected = diagonal + len(template) - len(r_anchor)
    r_lo = max(0, r_expected - ANCHOR_SLACK)
    r_window = seq[r_lo:max(r_lo, r_expected + len(r_anchor) + ANCHOR_SLACK)]
    found_r = align_anchor(r_anchor, r_window, range(inner, inner + lr), r_expected - r_lo)
    if found_f is None or found_r is None:
        return None
    for (_, _, total, primer_edits), anchor, primer in ((found_f, f_anchor, forward), (found_r, r_anchor, reverse)):
        if primer_edits > MAX_PRIMER_EDITS * len(primer) or total > MAX_ANCHOR_EDITS * len(anchor):
            return None
    start, end = f_lo + found_f[0], r_lo + found_r[1]
    length = end - start
    if not (1 - LENGTH_TOLERANCE) * len(template) <= length <= (1 + LENGTH_TOLERANCE) * len(template):
        return None
    if banded_edits(seq[start:end].upper(), template) > (1 - MIN_REGION_IDENTITY) * len(template):
        return None
    return start, end, found_f[3], found_r[3]


def homology_products(contigs: dict[str, str], template: str, forward: str, reverse: str) -> list[Product]:
    """Regions of the genome homologous to the H37Rv product `template` of the primer pair (forward, reverse)."""
    template = template.upper()
    found: dict[tuple[str, int, int], Product] = {}
    for contig, raw in contigs.items():
        plus = raw.upper()
        minus = revcomp(plus)
        length = len(plus)
        for strand, seq in (("+", plus), ("-", minus)):
            for diagonal in _loci(seq, template):
                region = _region(seq, diagonal, template, forward, reverse)
                if region is None:
                    continue
                start, end, edits_f, edits_r = region
                if strand == "+":
                    key = (contig, start, end)
                else:
                    key = (contig, length - end, length - start)
                found.setdefault(key, Product(contig, key[1], key[2], strand, edits_f, edits_r, seq[start:end], "homology"))
    products = list(found.values())
    if not products:
        return []
    fewest = min(p.mismatches_forward + p.mismatches_reverse for p in products)
    return [p for p in products if p.mismatches_forward + p.mismatches_reverse == fewest]
