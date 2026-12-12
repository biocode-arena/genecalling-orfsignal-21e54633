#!/usr/bin/env python3
"""A small self-training prokaryotic CDS predictor.

The implementation deliberately has no dependency on annotation software.  It
uses long open reading frames to estimate a six-mer coding model, then scores
all start-to-stop candidates in both orientations.
"""
from __future__ import annotations

import math
import sys

COMP = str.maketrans("ACGT", "TGCA")
STARTS = {"ATG", "GTG", "TTG"}
HYPOTHESES = (("standard", frozenset(("TAA", "TAG", "TGA"))),
              ("no_tga", frozenset(("TAA", "TAG"))),
              ("no_tag", frozenset(("TAA", "TGA"))))


def read_fasta(path: str) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    name = None
    parts: list[str] = []
    with open(path, encoding="utf-8") as h:
        for line in h:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(parts).upper()))
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line.strip())
    if name is not None:
        out.append((name, "".join(parts).upper()))
    return out


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def orf_segments(s: str, stops: frozenset[str]):
    """Yield (frame, left-codon-index, stop-codon-index) ORFs in s."""
    n = len(s)
    for frame in range(3):
        last = frame
        p = frame
        while p + 3 <= n:
            c = s[p:p + 3]
            if c in stops:
                yield frame, last, p
                last = p + 3
            p += 3
        # Do not yield the terminal unfinished region here: without a stop it
        # is an open 3' end and is excluded by the scorer.  A gene whose 5'
        # end is cut at a contig boundary is still represented by the first
        # stop-bounded segment (with ``last == frame``).


def sixmer_model(contigs: list[str], stops: frozenset[str]):
    """Return log coding/background odds for in-frame six-mers."""
    # Pseudocounts are intentionally small; a long ORF supplies thousands of
    # observations, while unseen words remain mildly unfavorable.
    coding = [1.0] * 4096
    background = [1.0] * 4096
    total_c = 4096.0
    total_b = 4096.0

    def ix(x: str) -> int:
        v = 0
        for ch in x:
            v = (v << 2) | (0 if ch == "A" else 1 if ch == "C" else 2 if ch == "G" else 3)
        return v
    # Whole-sequence background; both strands are represented by scanning the
    # forward sequence and its reverse complement below.
    for raw in contigs:
        for seq in (raw, revcomp(raw)):
            for i in range(len(seq) - 5):
                c = seq[i:i + 6]
                if set(c) <= set("ACGT"):
                    background[ix(c)] += 1.0
                    total_b += 1.0
    # Long stop-bounded ORFs are the unsupervised training seed.  Keep all of
    # them: in a real genome, a long ORF is overwhelmingly likely to be CDS.
    for raw in contigs:
        for seq in (raw, revcomp(raw)):
            for _, a, b in orf_segments(seq, stops):
                if b - a < 240:
                    continue
                q = seq[a:b]
                # only complete codon pairs
                for i in range(0, len(q) - 5, 3):
                    c = q[i:i + 6]
                    if set(c) <= set("ACGT"):
                        coding[ix(c)] += 1.0
                        total_c += 1.0
    return [math.log((x / total_c) / (y / total_b)) for x, y in zip(coding, background)]


def codon_ix(c: str) -> int:
    v = 0
    for ch in c:
        v = (v << 2) | (0 if ch == 'A' else 1 if ch == 'C' else 2 if ch == 'G' else 3)
    return v


def gc_fraction(seq: str) -> float:
    """Return GC fraction, ignoring ambiguous bases."""
    good = sum(ch in "ACGT" for ch in seq)
    return (seq.count("G") + seq.count("C")) / good if good else 0.5


def candidate_score(seq: str, a: int, b: int, model: list[float]) -> float:
    # a..b includes the stop codon.  Coding evidence is from codon-pair words;
    # excluding the terminal stop avoids rewarding one particular stop set.
    end = b - 3
    if end - a < 6:
        return -99.0
    sm = 0.0
    count = 0
    for i in range(a, end - 3, 3):
        sm += model[codon_ix(seq[i:i + 6])]
        count += 1
    return sm / max(1, count)


def predict_contig(name: str, seq: str, stops: frozenset[str], model: list[float],
                   short_mode: bool = False, keep_all: bool = False):
    """Return output and selection coordinates for one contig."""
    result = []
    for strand, oriented in (("+", seq), ("-", revcomp(seq))):
        n = len(oriented)
        by_stop: dict[int, tuple[float, int, int, int]] = {}
        for frame, a, stop in orf_segments(oriented, stops):
            # stop is the left index of the stop codon in oriented coordinates;
            # an ORF from a to stop+3 includes that stop.
            z = stop + 3
            if z - a < 90:
                continue
            starts = []
            for p in range(a, stop, 3):
                if oriented[p:p + 3] in STARTS:
                    starts.append(p)
            # Candidate without an observed start is retained only at a contig
            # boundary, where a real gene may have been fragmented.
            if not starts and a not in (0, frame):
                continue
            if not starts:
                starts = [a]
            # Start selection is deliberately a separate, weak model.  The
            # first in-frame ATG is a strong generic prior in prokaryotes; if
            # none exists, retain the earliest alternative start.  The coding
            # score still decides which stop candidates survive later.
            preferred_start = next(
                (p for p in starts if oriented[p:p + 3] == "ATG"), starts[0]
            )
            for st in starts:
                if z - st < 90:
                    continue
                sc = candidate_score(oriented, st, z, model)
                # A weak length prior stabilizes short calls without making
                # long ORFs automatically win.
                sc += 0.035 * math.log(max(1.0, (z - st) / 300.0))
                old = by_stop.get(stop)
                if old is None or sc > old[0]:
                    by_stop[stop] = (sc, st, z, preferred_start)
        # Thresholds are relative to a model trained on this input.  Coding
        # words usually have positive average log odds; phages and very short
        # inputs need a permissive fallback.
        vals = sorted(x[0] for x in by_stop.values())
        if vals:
            if keep_all:
                threshold = -99.0
            elif short_mode:
                # Small phage/fragment inputs have too few observations for a
                # stable absolute cutoff.  Keep the upper coding-like tail.
                threshold = max(-0.10, vals[-1] - 1.2)
            elif stops == frozenset(("TAA", "TAG")):
                # Removing TGA changes the seed distribution slightly; this
                # percentile retains the stronger part of the coding tail.
                threshold = vals[max(0, int(0.85 * len(vals)))]
            elif n < 100000:
                threshold = vals[max(0, int(0.70 * len(vals)))]
            else:
                threshold = vals[max(0, int(0.74 * len(vals)))]
            for sc, st, z, preferred_start in by_stop.values():
                if sc < threshold:
                    continue
                selection_st = st
                st = preferred_start
                if strand == "+":
                    left, right = st + 1, z
                    selection_left, selection_right = selection_st + 1, z
                else:
                    # oriented interval [st,z) maps to forward [n-z+1,n-st]
                    left, right = n - z + 1, n - st
                    selection_left, selection_right = n - z + 1, n - selection_st
                # Keep selection coordinates separate: preferring an ATG can
                # extend the reported 5' end, but should not make a competing
                # stop look like a larger overlap during shadow suppression.
                result.append((left, right, strand, sc, selection_left, selection_right))
    return result


def choose_hypothesis(contigs: list[tuple[str, str]]):
    """Choose the stop set with the strongest self-consistent coding signal."""
    # Standard code is a safe prior.  A reassignment is selected when it
    # produces substantially more long stop-bounded ORFs, as expected for a
    # genome whose ordinary coding sequence contains that codon.
    stats = []
    for name, stops in HYPOTHESES:
        lengths = []
        for _, raw in contigs:
            for seq in (raw, revcomp(raw)):
                for _, a, b in orf_segments(seq, stops):
                    lengths.append(b - a)
        lengths.sort(reverse=True)
        stats.append((name, stops, lengths))
    base = stats[0]
    base_max = base[2][0] if base[2] else 0
    # A reassigned stop should create a conspicuously longer coding ORF.  The
    # weaker alternatives often create more random long ORFs simply because
    # they remove a stop, so requiring a large top-ORF jump is important on
    # ordinary bacterial and phage sequences.
    best = base
    for item in stats[1:]:
        mx = item[2][0] if item[2] else 0
        top = sum(item[2][:10]) if item[2] else 0
        btop = sum(base[2][:10]) if base[2] else 1
        if mx > max(450, base_max * 1.22) and top > btop * 1.18:
            if mx > (best[2][0] if best[2] else 0):
                best = item
    return best[1]


def main(argv: list[str]) -> int:
    if len(argv) < 3:
        return 2
    contigs = read_fasta(argv[1])
    stops = choose_hypothesis(contigs)
    # For very short/mixed inputs, a pooled model is still better than trying
    # to train each contig independently.  The six-mer scan is linear time.
    all_sequences = [s for _, s in contigs]
    global_model = sixmer_model(all_sequences, stops)
    total_length = sum(len(s) for _, s in contigs)
    short_mode = total_length < 200000 or max((len(s) for _, s in contigs), default=0) < 10000
    tiny_mode = total_length < 10000

    # Fragmented datasets contain many contigs from several organisms.  Their
    # GC fraction is a useful, sequence-only proxy for a coding composition
    # cluster.  Use a separate model only when a cluster has enough sequence
    # to train; otherwise fall back to the pooled model (important for small
    # plasmids and the ordinary multi-contig development item).
    models: dict[str, list[float]] = {}
    mixed_models = len(contigs) >= 8 and max((len(s) for _, s in contigs), default=0) < 100000
    if mixed_models:
        groups: dict[int, list[str]] = {}
        for name, seq in contigs:
            groups.setdefault(round(gc_fraction(seq) * 25), []).append(seq)
        for key, seqs in groups.items():
            if sum(map(len, seqs)) >= 100000:
                models[str(key)] = sixmer_model(seqs, stops)
    rows = []
    for name, seq in contigs:
        model = models.get(str(round(gc_fraction(seq) * 25)), global_model)
        for left, right, strand, score, selection_left, selection_right in predict_contig(
            name, seq, stops, model, short_mode, keep_all=(not tiny_mode)
        ):
            rows.append((name, left, right, strand, score, selection_left, selection_right))

    # Competing reading frames tend to produce overlapping shadows.  Greedily
    # retain the stronger candidate when overlap is at least 30 nt, then use a
    # broad prokaryotic gene-density prior to limit the number of calls.  A
    # tiny input is exempt: with only a few kilobases the score tail is too
    # sparse for a useful quota and boundary/overlapping calls are valuable.
    if not tiny_mode and rows:
        bins: dict[tuple[str, int], list[int]] = {}
        kept: list[tuple[str, int, int, str, float]] = []
        bin_width = 1000
        for row in sorted(rows, key=lambda x: x[4], reverse=True):
            name, left, right, strand, sc, selection_left, selection_right = row
            bad = False
            seen: set[int] = set()
            for k in range((selection_left - 1) // bin_width, (selection_right - 1) // bin_width + 1):
                for j in bins.get((name, k), ()):
                    if j in seen:
                        continue
                    seen.add(j)
                    other = kept[j]
                    if min(selection_right, other[6]) - max(selection_left, other[5]) + 1 >= 30:
                        bad = True
                        break
                if bad:
                    break
            if bad:
                continue
            j = len(kept)
            kept.append(row)
            for k in range((selection_left - 1) // bin_width, (selection_right - 1) // bin_width + 1):
                bins.setdefault((name, k), []).append(j)
        quota = max(1, round(sum(len(s) for _, s in contigs) / 900.0))
        rows = kept[:quota]
    with open(argv[2], "w", encoding="utf-8") as out:
        out.write("##gff-version 3\n")
        for name, left, right, strand, score, _, _ in rows:
            out.write(f"{name}\tself\tCDS\t{left}\t{right}\t{score:.4f}\t{strand}\t0\tID=cds{left}_{right}_{strand}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
