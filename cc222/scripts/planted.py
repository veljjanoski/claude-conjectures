"""Known-answer control: plant inserts into real genomes and see which the
search finds, and whether it reports anything that was not planted.

    make   Take N genomes in which the search called nothing. Predict their
           genes (pyrodigal), find which genes have a counterpart among the
           reference proteins (phmmer, E <= 1e-5), and paste real insert
           sequences (taken from INSERTS.tsv, the DNA-level insert sequences
           of boundaries.py) into
               PER genes that have a counterpart      ("homolog")
               OTHER genes that have none             ("no_homolog")
               OTHER places between genes             ("between")
           at a random letter and in a random direction, never within SPACING
           letters of another planted insert. Writes the changed genomes, a
           list of them and the truth table.

    score  Compare the calls made on the changed genomes with the truth.

Usage:
    python -I planted.py make LIST.tsv GENOME_COUNTS.tsv DATA_DIR INSERTS.tsv QUERIES.faa OUT_DIR
                         [n=40] [per=20] [other=5] [seed=222]
    python -I planted.py score OUT_DIR LOCI.tsv OUT.tsv
"""
import csv
import gzip
import random
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))   # -I leaves the script folder off the path
import hairpin  # noqa: E402

SPACING = 1500
MIN_GENE_AA = 60
MIN_BETWEEN = 80          # a place between genes needs this much room without a gene
E_HOMOLOG = 1e-5
BINS = [(0, 9), (10, 19), (20, 39), (40, 99), (100, 10 ** 9)]


def predict_genes(contigs):
    import pyrodigal
    finder = pyrodigal.GeneFinder(meta=True)
    genes = []
    for name, seq in contigs:
        for n, g in enumerate(finder.find_genes(seq.encode()), 1):
            if g.partial_begin or g.partial_end:
                continue
            aa = g.translate().rstrip("*")
            genes.append(dict(id=f"{name}_{n}", contig=name, begin=g.begin, end=g.end,
                              strand=g.strand, aa=aa))
    return genes


def homologs(genes, queries):
    """gene id -> (reference protein, bits) for the best phmmer hit with E <= E_HOMOLOG."""
    import pyhmmer
    abc = pyhmmer.easel.Alphabet.amino()
    qs = [pyhmmer.easel.TextSequence(name=n.encode(), sequence=s).digitize(abc) for n, s in queries]
    ts = pyhmmer.easel.DigitalSequenceBlock(abc, [
        pyhmmer.easel.TextSequence(name=g["id"].encode(), sequence=g["aa"]).digitize(abc) for g in genes])
    best = {}
    for top in pyhmmer.hmmer.phmmer(qs, ts, cpus=1, E=E_HOMOLOG):
        q = top.query.name
        q = q.decode() if isinstance(q, bytes) else q
        for hit in top:
            if hit.evalue > E_HOMOLOG:
                continue
            t = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
            if t not in best or hit.score > best[t][1]:
                best[t] = (q, float(hit.score))
    return best


def make(argv):
    listing, counts_path, data_dir, inserts_path, queries_path, out_dir = argv[:6]
    opt = {"n": "40", "per": "20", "other": "5", "seed": "222"}
    for arg in argv[6:]:
        k, v = arg.split("=", 1)
        if k not in opt:
            sys.exit(f"unknown option {k}")
        opt[k] = v
    out_dir = Path(out_dir)
    rng = random.Random(int(opt["seed"]))
    with open(listing, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(counts_path, newline="", encoding="utf-8") as fh:
        called = {r["genome"] for r in csv.DictReader(fh, delimiter="\t") if int(r["inserts"]) > 0}
    with open(inserts_path, newline="", encoding="utf-8") as fh:
        ins_seqs = sorted({r["insert_seq"] for r in csv.DictReader(fh, delimiter="\t")
                           if r["class"] == "main" and r["insert_seq"]
                           and set(r["insert_seq"]) <= set("ACGT")})
    queries = list(hairpin.read_fasta(queries_path))
    pool = sorted(r["accession"] for r in rows
                  if r.get("is_rep") == "1" and r.get("page_named") != "1" and r["accession"] not in called)
    chosen = sorted(rng.sample(pool, int(opt["n"])))

    truth, new_rows = [], []
    for acc in chosen:
        src = sorted((Path(data_dir) / "genomes" / acc).glob("*_genomic.fna.gz"))[0]
        contigs = list(hairpin.read_fasta(src))
        genes = predict_genes(contigs)
        hom = homologs(genes, queries)
        by_contig = defaultdict(list)
        for g in genes:
            by_contig[g["contig"]].append(g)
        lengths = dict((n, len(s)) for n, s in contigs)

        # places between genes: the middle of every gene-free stretch of MIN_BETWEEN or more
        between = []
        for name, gs in by_contig.items():
            gs = sorted(gs, key=lambda g: g["begin"])
            for g1, g2 in zip(gs, gs[1:]):
                if g2["begin"] - g1["end"] - 1 >= MIN_BETWEEN:
                    between.append((name, (g1["end"] + g2["begin"]) // 2))
        big = [g for g in genes if len(g["aa"]) >= MIN_GENE_AA]
        with_h = [g for g in big if g["id"] in hom]
        without = [g for g in big if g["id"] not in hom]
        for lst in (with_h, without, between):
            rng.shuffle(lst)

        placed = defaultdict(list)      # contig -> [(position, insert, row)]

        def free(contig, pos):
            return (SPACING <= pos <= lengths[contig] - SPACING
                    and all(abs(pos - p) >= SPACING for p, _, _ in placed[contig]))

        def plant(kind, contig, pos, gene):
            seq = rng.choice(ins_seqs)
            flip = rng.random() < 0.5
            if flip:
                seq = hairpin.revcomp(seq)
            row = dict(genome=acc, contig=contig, kind=kind, insert_len=len(seq), flipped=int(flip),
                       gene=gene["id"] if gene else "", gene_strand=gene["strand"] if gene else "",
                       ref_gene="", ref_bits="", aa_before="", aa_after="")
            if gene:
                # pos = number of gene letters left of the insert on the contig's + strand
                left = pos - (gene["begin"] - 1)
                right = gene["end"] - pos
                before, after = (left, right) if gene["strand"] == 1 else (right, left)
                row["aa_before"], row["aa_after"] = before // 3, after // 3
                if gene["id"] in hom:
                    row["ref_gene"], row["ref_bits"] = hom[gene["id"]][0], f"{hom[gene['id']][1]:.1f}"
            placed[contig].append((pos, seq, row))

        for kind, items, want in (("homolog", with_h, int(opt["per"])),
                                  ("no_homolog", without, int(opt["other"]))):
            done = 0
            for g in items:
                if done == want:
                    break
                pos = rng.randint(g["begin"] + 2, g["end"] - 3)     # insert goes after letter `pos` (1-based)
                if free(g["contig"], pos):
                    plant(kind, g["contig"], pos, g)
                    done += 1
        done = 0
        for contig, pos in between:
            if done == int(opt["other"]):
                break
            if free(contig, pos):
                plant("between", contig, pos, None)
                done += 1

        new_acc = acc + "_planted"
        dest = out_dir / "genomes" / new_acc
        dest.mkdir(parents=True, exist_ok=True)
        with gzip.open(dest / f"{new_acc}_genomic.fna.gz", "wt", newline="\n") as fh:
            for name, seq in contigs:
                shift = 0
                parts, last = [], 0
                for pos, ins, row in sorted(placed[name], key=lambda t: t[0]):
                    parts.append(seq[last:pos])
                    parts.append(ins)
                    row["start"] = pos + shift + 1            # 1-based, in the changed contig
                    row["end"] = pos + shift + len(ins)
                    row["genome"] = new_acc
                    shift += len(ins)
                    last = pos
                    truth.append(row)
                parts.append(seq[last:])
                fh.write(f">{name}\n{''.join(parts)}\n")
        base = next(r for r in rows if r["accession"] == acc)
        new_rows.append({**base, "accession": new_acc, "role": "planted"})
        print(f"  {acc}: {sum(len(v) for v in placed.values())} planted "
              f"({len(with_h)} genes with a counterpart of {len(big)})", flush=True)

    with open(out_dir / "planted.tsv", "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(new_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(new_rows)
    cols = ["genome", "contig", "start", "end", "kind", "insert_len", "flipped", "gene", "gene_strand",
            "ref_gene", "ref_bits", "aa_before", "aa_after"]
    with open(out_dir / "truth.tsv", "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(truth, key=lambda r: (r["genome"], r["contig"], r["start"])))
    print(f"{len(new_rows)} genomes, {len(truth)} planted inserts, {len(ins_seqs)} insert sequences used")


def score(argv):
    out_dir, loci_path, out_path = argv[:3]
    with open(Path(out_dir) / "truth.tsv", newline="", encoding="utf-8") as fh:
        truth = list(csv.DictReader(fh, delimiter="\t"))
    with open(loci_path, newline="", encoding="utf-8") as fh:
        loci = list(csv.DictReader(fh, delimiter="\t"))
    used = set()
    for t in truth:
        t["found"], t["called_insert"] = 0, ""
        for i, r in enumerate(loci):
            if (r["genome"] == t["genome"] and r["contig"] == t["contig"]
                    and int(r["hairpin_start"]) >= int(t["start"]) - 5
                    and int(r["hairpin_end"]) <= int(t["end"]) + 5):
                t["found"], t["called_insert"] = 1, r["insert"]
                used.add(i)
    extra = [r for i, r in enumerate(loci) if i not in used]

    lines = [("group", "planted", "found", "found_with_right_length")]

    def add(label, ts):
        lines.append((label, len(ts), sum(t["found"] for t in ts),
                      sum(t["found"] and abs(int(t["called_insert"]) - int(t["insert_len"])) <= 3
                          for t in ts)))

    add("in a gene with a counterpart", [t for t in truth if t["kind"] == "homolog"])
    for lo, hi in BINS:
        label = f"  nearer gene end {lo}-{hi} amino acids away" if hi < 10 ** 9 else \
            f"  nearer gene end {lo} or more amino acids away"
        add(label, [t for t in truth if t["kind"] == "homolog"
                    and lo <= min(int(t["aa_before"]), int(t["aa_after"])) <= hi])
    for lo, hi in ((0, 49.99), (50, 99.99), (100, 199.99), (200, 10 ** 9)):
        label = f"  whole gene scores {lo:.0f}-{hi:.0f} bits" if hi < 10 ** 9 else \
            f"  whole gene scores {lo:.0f} bits or more"
        add(label, [t for t in truth if t["kind"] == "homolog" and lo <= float(t["ref_bits"]) <= hi])
    add("in a gene without a counterpart", [t for t in truth if t["kind"] == "no_homolog"])
    add("between genes", [t for t in truth if t["kind"] == "between"])
    lines.append(("calls at places where nothing was planted", "", len(extra), ""))
    with open(out_path, "w", newline="\n", encoding="utf-8") as fh:
        for ln in lines:
            fh.write("\t".join(map(str, ln)) + "\n")
            print("\t".join(map(str, ln)))
    cols = list(truth[0].keys())
    with open(str(out_path).replace(".tsv", "_each.tsv"), "w", newline="\n", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(truth)
    for r in extra:
        print("  not planted:", r["genome"], r["contig"], r["hairpin_start"], r["gene"], r["insert"], r["frame"])


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("make", "score"):
        sys.exit(__doc__)
    (make if sys.argv[1] == "make" else score)(sys.argv[2:])
