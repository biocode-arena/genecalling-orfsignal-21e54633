# OrfSignal

## Algorithm

OrfSignal scans both DNA orientations and all three reading frames. It tests
the standard stop set, TGA-nonstop, and TAG-nonstop hypotheses. A reassigned
code is selected only when it creates a large, self-consistent long-ORF jump;
this prevents simple stop removal from winning on ordinary genomes.
Long stop-bounded ORFs seed a six-mer, in-frame coding log-odds model against a
whole-sequence background. Every start-codon-to-stop candidate (ATG, GTG, or
TTG) is scored by mean six-mer log odds plus a small length prior. At most one
candidate is retained for each stop. The reported start uses the first in-frame
ATG when one is available, otherwise the earliest alternative start; this start
choice is separate from the coding score used to rank stops.

For inputs with many short contigs, contigs are grouped by GC fraction and a
separate model is trained for a sufficiently large GC group; small groups use
the pooled model. Candidate intervals are greedily shadow-suppressed when they
overlap a stronger candidate by at least 30 bases. A quota of approximately one
call per 900 input bases limits weak alternatives; inputs below 10 kb retain
the permissive short-input set. ORFs without a start are allowed at a contig
boundary, which handles 5-prime fragments. All reported lengths are complete
codons and include the stop codon.

## Workflow

`run.sh` receives `genome.fna`, `out.gff3`, and a thread argument and invokes
`predict.py`. The Python program reads the FASTA, chooses a stop set, trains
input-only six-mer model(s), predicts CDS rows, suppresses overlapping shadows,
and writes GFF3. Source files are `run.sh`, `predict.py`, and `tool.json`.
`tool.json` declares the CPU/DNA profile. The thread argument is accepted for
interface compatibility; this version is single-process and uses no GPU.

## References

No external software, database, annotation, or pretrained model was used. The
method uses the coding periodicity and long-ORF self-training principles
described in the task prompt.

## Development results

Using only the supplied `dev/mini` inputs and truth files, the final local run
measured mean F1 0.7644, precision 0.7315, recall 0.8323, and start accuracy
0.8687 over the five items. Per-item F1 was 0.885 (i01), 0.826 (i02), 0.760
(i03, TGA-nonstop), 0.828 (i04), and 0.522 (i05). These are development
measurements, not hidden-set results.

Exact commands used for the final measurement were:

    mkdir -p selfscore10
    for d in ../dev/mini/*; do b=$(basename "$d"); mkdir -p selfscore10/$b; genecaller/run.sh "$d/genome.fna" selfscore10/$b/out.gff3 8; done
    python3 - <<'PY'
    from pathlib import Path
    import sys, json
    sys.path.insert(0, '..')
    import score
    print(json.dumps(score.score_run('../dev/mini', 'selfscore10', '../dev/mini', None), indent=2))
    PY

The final commands were run from the writable work directory. No hidden data,
network service, external package, GPU, or competing gene-finding program was
used or measured. Peak RAM and hidden-set runtime were not measured because
the supplied development scorer reports quality only and the benchmark
profiler is not available in this workspace; the tool is nevertheless linear
in total input length apart from small candidate-ranking structures.

## Limits

This implementation is CPU-only, has no explicit operon or translation-start
model beyond the three common start codons, and can be less reliable on very
short or strongly mixed contig sets. Genetic-code hypotheses are limited to
standard, TGA-nonstop, and TAG-nonstop alternatives.
