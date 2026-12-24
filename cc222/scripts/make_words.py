"""Choose the genome windows to look for in sequencing reads, and the short
DNA words used to pull candidate reads out of a run.

Windows (one per hairpin, PAD letters on each side of it):
  - every insert locus under the main rule (class "main");
  - every further locus under the loosest variants of the rule ("loose");
  - "one-sided" hairpins: a hit of at least ONE_SIDED_BITS to a gene that has
    a main-rule insert somewhere (or to a thioredoxin-type protein) runs up to
    the hairpin on one side, stops inside the protein, and has no partner on
    the other side. These are where the page's thioredoxin-gene inserts sit.

The words are all WORD-letter stretches of every window, every STEP letters,
on both strands. They only decide which reads are kept from a run; the
counting is done afterwards (count_reads.py) and uses its own rule.

Writes OUT_PREFIX.windows.tsv and OUT_PREFIX.words.txt.

Usage:
    python -I make_words.py SCAN_DIR LIST.tsv GENES.tsv DATA_DIR OUT_PREFIX [LETTER]

LETTER (default L) starts the locus names, so that tables of several genome
sets can be joined.
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import call_loci  # noqa: E402
import hairpin  # noqa: E402

PAD = 100
WORD = 20
STEP = 5
ONE_SIDED_BITS = 30.0
NEAR_SAME = 60            # a second hairpin this close to one that has a window gets none
MIN_MISSING = 15
LOOSE = [dict(max_gap_aa=20, min_insert=20, max_insert=60), dict(min_bits=15.0, max_gap_aa=20)]
THIOREDOXIN_TYPE = ("thioredoxin", "TlpA", "DsbE", "disulfide")


def genome_seqs(data_dir, acc):
    f = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))[0]
    return dict(hairpin.read_fasta(f))


def main():
    scan_dir, listing, genes_path, data_dir, prefix = sys.argv[1:6]
    tag = sys.argv[6] if len(sys.argv) > 6 else "L"       # first letter of the locus names
    scan_dir = Path(scan_dir)
    with open(listing, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(genes_path, newline="", encoding="utf-8") as fh:
        genes = {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}

    scans = {}
    for r in rows:
        f = scan_dir / f"{r['accession']}.tsv"
        if f.exists():
            scans[r["accession"]] = call_loci.read_scan(f)[1]

    picked = {}                                   # (genome, contig, a, b) -> (class, gene, insert, strand)
    insert_genes = set()
    for acc, hps in scans.items():
        for h, p in call_loci.call(hps, **call_loci.MAIN):
            picked[(acc, h.contig, h.a, h.b)] = ("main", p.prot, p.insert, p.strand)
            insert_genes.add(p.prot)
    def taken(acc, h):
        """Is there already a window for a hairpin within NEAR_SAME letters of this one?"""
        return any(k[0] == acc and k[1] == h.contig and h.a <= k[3] + NEAR_SAME and k[2] <= h.b + NEAR_SAME
                   for k in picked)

    for acc, hps in scans.items():
        for change in LOOSE:
            for h, p in call_loci.call(hps, **{**call_loci.MAIN, **change}):
                if not taken(acc, h):
                    picked[(acc, h.contig, h.a, h.b)] = ("loose", p.prot, p.insert, p.strand)
    thio = {g for g, r in genes.items() if any(t.lower() in r["refseq_product"].lower()
                                              for t in THIOREDOXIN_TYPE)}
    for acc, hps in scans.items():
        for h in hps:
            if taken(acc, h):
                continue
            paired = {p.prot for p in h.pairs}
            for s in h.singles:
                if s.bits < ONE_SIDED_BITS or s.prot in paired:
                    continue
                if s.prot not in insert_genes and s.prot not in thio:
                    continue
                plen = int(genes[s.prot]["aa"])
                c_end_faces = (s.side == "L") == (s.strand == 1)
                missing = plen - s.q_to if c_end_faces else s.q_from - 1
                if missing >= MIN_MISSING:
                    picked[(acc, h.contig, h.a, h.b)] = ("one-sided", s.prot, "", s.strand)
                    break

    words = set()
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".windows.tsv", "w", newline="\n", encoding="utf-8") as out:
        out.write("locus\tclass\tgenome\tcontig\thairpin_start\thairpin_end\tgene\tinsert\t"
                  "window_start\twindow_end\twindow\tgene_strand\n")
        cache = {}
        for n, key in enumerate(sorted(picked), 1):
            acc, contig, a, b = key
            cls, gene, ins, gstrand = picked[key]
            if acc not in cache:
                cache = {acc: genome_seqs(data_dir, acc)}
            seq = cache[acc][contig]
            lo, hi = max(0, a - PAD), min(len(seq), b + 1 + PAD)
            win = seq[lo:hi]
            out.write("\t".join(map(str, (f"{tag}{n:04d}", cls, acc, contig, a + 1, b + 1, gene, ins,
                                          lo + 1, hi, win, "+" if gstrand == 1 else "-"))) + "\n")
            for text in (win, hairpin.revcomp(win)):
                for i in range(0, len(text) - WORD + 1, STEP):
                    w = text[i:i + WORD]
                    if set(w) <= set("ACGT"):
                        words.add(w)
    with open(prefix + ".words.txt", "w", newline="\n") as fh:
        for w in sorted(words):
            fh.write(w + "\n")
    classes = [v[0] for v in picked.values()]
    print(f"{len(picked)} windows ({classes.count('main')} main, {classes.count('loose')} loose, "
          f"{classes.count('one-sided')} one-sided); {len(words)} words")


if __name__ == "__main__":
    main()
