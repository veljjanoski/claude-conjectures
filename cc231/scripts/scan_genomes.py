"""Scan genomes for GUN4-type gene ends, the 16-letter motif and Y1 genes.

For every genome in LIST.tsv (column `accession`, file DATA_DIR/genomes/<acc>/*_genomic.fna.gz)
writes DATA_DIR/scan/<acc>.json with

  motifs  every copy of the page's motif (at most two mismatches, both strands), each with
          the Y1-profile and reverse-transcriptase-profile hits in the DNA around it
  loci    every GUN4-type gene end: a match of the page's protein signature in any of the six
          reading frames, followed in the same frame to its stop codon (of several matches
          that reach the same stop codon, the one nearest the stop). Each has the GUN4
          profile score of its reading frame, the motif copies and Y1-profile hits downstream,
          the best match of the conserved gene tail (my reading, see gun4lib.find_tail),
          and a window of sequence (up to 1,000 letters before the end of the signature and
          2,000 after the stop codon) on the gene's strand.
  controls  ends of other genes, for a base rate: stop-to-stop reading frames of at least 300
          codons, picked by a hash of their own sequence (so that the same gene is picked in
          every genome that carries the same letters). They get the same fields; the place
          240 letters before the stop codon stands in for the end of the signature.

No gene annotation is read. Proteins are the stop-to-stop reading frames of the DNA itself.

Usage:
    python -I scan_genomes.py LIST.tsv DATA_DIR [workers=6]
"""
import csv
import glob
import hashlib
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pyhmmer

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gun4lib as g  # noqa: E402

LEFT, RIGHT = 1000, 2000        # window kept around each locus
Y1_FROM = -150                  # Y1 search starts this far before the end of the stop codon
MOTIF_Y1_FLANK = 1500           # Y1 search around a motif copy
MOTIF_RT_FLANK = 10000          # reverse transcriptase search around a motif copy
MIN_ORF_AA = 25
MIN_SCORE = 8.0                 # keep weak profile hits; cut-offs are applied in the summary
TAIL_FROM, TAIL_TO = -80, 40    # the conserved tail is sought this far around the end of the stop codon
CONTROL_MIN_CODONS = 300
CONTROL_MIDDLE = 240            # control loci: stand-in for the distance from signature end to stop codon
CONTROL_ONE_IN = 200            # share of long reading frames picked as control loci

_ABC = pyhmmer.easel.Alphabet.amino()
_HMM = {}


def _load(data_dir):
    if not _HMM:
        for key, acc in (("y1", "PF01797"), ("gun4", "PF05419"), ("rt", "PF00078")):
            with pyhmmer.plan7.HMMFile(str(Path(data_dir) / "pfam" / f"{acc}.hmm")) as fh:
                _HMM[key] = fh.read()
    return _HMM


def domain_hits(hmm, proteins):
    """Profile hits per protein: {index: [(score, hmm_from, hmm_to, aa_from, aa_to), ...]} (1-based, inclusive)."""
    seqs = [pyhmmer.easel.TextSequence(name=str(i).encode(), sequence=p).digitize(_ABC)
            for i, p in enumerate(proteins)]
    out = {}
    if not seqs:
        return out
    block = pyhmmer.easel.DigitalSequenceBlock(_ABC, seqs)
    # Z and domZ fixed so scores and reported domains do not depend on what else is searched;
    # cpus=1 keeps each call in this process (a thread pool per call stalls on a busy machine)
    for hits in pyhmmer.hmmsearch([hmm], block, cpus=1, E=1e6, domE=1e6, Z=1.0, domZ=1.0, T=MIN_SCORE,
                                   domT=MIN_SCORE):
        for hit in hits:
            for d in hit.domains:
                if d.score >= MIN_SCORE:
                    a = d.alignment
                    out.setdefault(int(hit.name), []).append(
                        (round(d.score, 2), a.hmm_from, a.hmm_to, a.target_from, a.target_to))
    return out


def profile_scan(hmm, seq, min_aa=MIN_ORF_AA):
    """Search the six-frame stop-to-stop reading frames of `seq` with a profile.

    Returns one dict per domain hit, in coordinates of `seq`'s forward strand:
      strand, orf_start, orf_end (the reading frame, stop codon excluded), dom_start, dom_end,
      score, hmm_from, hmm_to, orf_aa, left_open/right_open (frame cut by the edge of `seq`,
      seen along the hit's own strand), start_before (a start codon ATG/GTG/TTG lies in the
      frame at or before the domain), gene_aa (codons from the first such start to the stop).
    """
    orfs = g.orfs_six_frame(seq, min_aa)
    found = domain_hits(hmm, [o["prot"] for o in orfs])
    n = len(seq)
    out = []
    for k, doms in found.items():
        o = orfs[k]
        own = seq if o["strand"] == "+" else g.revcomp(seq)
        for score, h1, h2, a1, a2 in doms:
            first_start = None
            for c in range(o["start"], o["start"] + 3 * a1, 3):
                if own[c:c + 3] in ("ATG", "GTG", "TTG"):
                    first_start = c
                    break
            d1, d2 = o["start"] + 3 * (a1 - 1), o["start"] + 3 * a2
            if o["strand"] == "+":
                coords = dict(orf_start=o["start"], orf_end=o["end"], dom_start=d1, dom_end=d2)
            else:
                coords = dict(orf_start=n - o["end"], orf_end=n - o["start"], dom_start=n - d2, dom_end=n - d1)
            out.append(dict(strand=o["strand"], score=score, hmm_from=h1, hmm_to=h2, orf_aa=len(o["prot"]),
                            left_open=o["left_open"], right_open=o["right_open"],
                            start_before=first_start is not None,
                            gene_aa=(o["end"] - first_start) // 3 if first_start is not None else 0, **coords))
    out.sort(key=lambda h: (h["orf_start"], h["dom_start"]))
    return out


def describe(s, n, strand, sig_end, stop, contig_motifs, hmm):
    """Window, motif copies, Y1-profile hits and conserved tail of one locus.

    `s` is the contig on the locus's strand; sig_end and stop are positions on it. Offsets in
    the result count from the end of the stop codon; strand '+' = the strand of the locus.
    """
    after = stop + 3
    w0, w1 = max(0, sig_end - LEFT), min(n, after + RIGHT)
    near = []
    for pos, mstrand, mism in contig_motifs:
        opos = pos if strand == "+" else n - pos - 16
        if w0 <= opos and opos + 16 <= w1:
            near.append(dict(offset=opos - after, strand="+" if mstrand == strand else "-", mismatches=mism))
    near.sort(key=lambda m: (m["offset"], m["strand"]))
    y0 = max(0, after + Y1_FROM)
    y1 = []
    for hit in profile_scan(hmm["y1"], s[y0:w1]):
        for key in ("orf_start", "orf_end", "dom_start", "dom_end"):
            hit[key] += y0 - after
        y1.append(hit)
    t0 = max(0, after + TAIL_FROM)
    tail = g.find_tail(s[t0:min(n, after + TAIL_TO)])
    return dict(window=s[w0:w1], left_avail=sig_end - w0, right_avail=w1 - after, motifs=near, y1=y1,
                y1_search_from=y0 - after,
                tail=dict(start=tail[0] + t0 - after, end=tail[1] + t0 - after, mismatches=tail[2]) if tail else None)


def scan_genome(acc, data_dir):
    hmm = _load(data_dir)
    files = glob.glob(str(Path(data_dir) / "genomes" / acc / "*_genomic.fna.gz"))
    if len(files) != 1:
        return acc, "no-file"
    motifs, loci, controls = [], [], []
    n_contigs = total = n_matches = 0
    for name, seq in g.read_fasta(files[0]):
        n_contigs += 1
        total += len(seq)
        n = len(seq)
        contig_motifs = g.find_motif(seq)
        for pos, strand, mism in contig_motifs:
            a, b = max(0, pos - MOTIF_Y1_FLANK), min(n, pos + 16 + MOTIF_Y1_FLANK)
            y1 = [dict(h, orf_start=h["orf_start"] + a, orf_end=h["orf_end"] + a,
                       dom_start=h["dom_start"] + a, dom_end=h["dom_end"] + a)
                  for h in profile_scan(hmm["y1"], seq[a:b])]
            a, b = max(0, pos - MOTIF_RT_FLANK), min(n, pos + 16 + MOTIF_RT_FLANK)
            rt = [dict(h, orf_start=h["orf_start"] + a, orf_end=h["orf_end"] + a,
                       dom_start=h["dom_start"] + a, dom_end=h["dom_end"] + a)
                  for h in profile_scan(hmm["rt"], seq[a:b], min_aa=60)]
            motifs.append(dict(contig=name, contig_len=n, pos=pos, strand=strand, mismatches=mism,
                               seq=seq[pos:pos + 16] if strand == "+" else g.revcomp(seq[pos:pos + 16]),
                               y1=y1, rt=rt))
        all_hits = g.find_signature(seq)
        n_matches += len(all_hits)
        hits = g.gene_ends(all_hits)
        gun = domain_hits(hmm["gun4"], [h["orf_prot"] for h in hits]) if hits else {}
        rc = g.revcomp(seq)
        taken = set()
        for i, h in enumerate(hits):
            best = max(gun.get(i, []), default=None)
            row = dict(kind="gun4", contig=name, contig_len=n, strand=h["strand"], sig_start=h["sig_start"],
                       sig_end=h["sig_end"], stop=h["stop"], orf_start=h["orf_start"], orf_aa=h["orf_aa"],
                       sig_aa=h["sig_aa"], sig_contig_pos=g.to_contig(h["sig_start"], h["strand"], n),
                       n_signatures=h["n_signatures"],
                       gun4_score=best[0] if best else None,
                       gun4_hmm=[best[1], best[2]] if best else None,
                       gun4_aa=[best[3], best[4]] if best else None)
            if h["stop"] is None:
                row.update(window=None, left_avail=min(LEFT, h["sig_end"]), right_avail=0, motifs=[], y1=[],
                           tail=None)
            else:
                taken.add((h["strand"], h["stop"]))
                row.update(describe(seq if h["strand"] == "+" else rc, n, h["strand"], h["sig_end"], h["stop"],
                                    contig_motifs, hmm))
            loci.append(row)
        for strand, s in (("+", seq), ("-", rc)):
            for frame in range(3):
                prot = g.translate(s, frame)
                pos = 0
                pieces = prot.split("*")
                for k, piece in enumerate(pieces[:-1]):          # the last piece has no stop codon
                    stop = frame + 3 * (pos + len(piece))
                    pos += len(piece) + 1
                    anchor = stop - CONTROL_MIDDLE
                    if len(piece) < CONTROL_MIN_CODONS or (strand, stop) in taken:
                        continue
                    word = s[anchor - 30:anchor]
                    if int(hashlib.md5(word.encode()).hexdigest()[:8], 16) % CONTROL_ONE_IN:
                        continue
                    row = dict(kind="control", contig=name, contig_len=n, strand=strand, sig_start=anchor - 42,
                               sig_end=anchor, stop=stop, orf_start=stop - 3 * len(piece), orf_aa=len(piece),
                               sig_aa="", sig_contig_pos=g.to_contig(anchor - 42, strand, n),
                               gun4_score=None, gun4_hmm=None, gun4_aa=None)
                    row.update(describe(s, n, strand, anchor, stop, contig_motifs, hmm))
                    controls.append(row)
    out = Path(data_dir) / "scan"
    out.mkdir(exist_ok=True)
    tmp = out / f"{acc}.json.part"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(dict(accession=acc, n_contigs=n_contigs, total_len=total, signature_matches=n_matches,
                       motifs=motifs, loci=loci,
                       controls=controls), fh)
    tmp.replace(out / f"{acc}.json")
    return acc, "ok"


def _job(args):
    try:
        return scan_genome(*args)
    except Exception as e:  # report, keep going
        return args[0], f"error:{type(e).__name__}:{e}"


def main():
    listing, data_dir = sys.argv[1], sys.argv[2]
    workers = 6
    for a in sys.argv[3:]:
        if a.startswith("workers="):
            workers = int(a.split("=")[1])
    for acc in ("PF01797", "PF05419", "PF00078"):
        if not (Path(data_dir) / "pfam" / f"{acc}.hmm").exists():
            sys.exit(f"missing profile {acc}: run fetch_pfam.py first")
    with open(listing, newline="") as fh:
        accs = sorted({r["accession"] for r in csv.DictReader(fh, delimiter="\t")})
    todo = [a for a in accs if not (Path(data_dir) / "scan" / f"{a}.json").exists()]
    print(f"{len(accs)} genomes, {len(todo)} to scan", flush=True)
    bad = 0
    with ProcessPoolExecutor(workers) as ex:
        for k, (acc, status) in enumerate(ex.map(_job, [(a, data_dir) for a in todo], chunksize=4), 1):
            if status != "ok":
                bad += 1
                print("  FAILED", acc, status, flush=True)
            if k % 500 == 0:
                print(f"  {k} of {len(todo)}", flush=True)
    print(f"done, {bad} failed")


if __name__ == "__main__":
    main()
