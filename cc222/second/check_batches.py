"""Does batching change the hits?  Genomes in one tblastn call versus one each.

Usage: python -I check_batches.py REF.faa TBLASTN_EXE GENOME_DIR WORK_DIR ACC [ACC ...]

Every raw hit line is compared (no bit-score cut), with each flank identified
by its sequence.  As a control the same comparison is repeated with
-searchsp removed from the call.
"""
import argparse
import collections
import os
import subprocess
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import second as s


def run(groups, args, work):
    hits, loci = collections.Counter(), []
    os.makedirs(os.path.join(work, "per_genome"), exist_ok=True)
    args.out = work
    for group in groups:
        s.run_batch(group, args, work)
        flanks = dict(s.read_fasta(os.path.join(work, "flanks.fna")))
        with open(os.path.join(work, "hits.tsv")) as handle:
            for line in handle:
                cols = line.rstrip("\n").split("\t")
                cols[1] = flanks[cols[1].lower()] if cols[1].lower() in flanks else flanks[cols[1]]
                hits[tuple(cols)] += 1
        for acc in group:
            with open(os.path.join(work, "per_genome", acc + ".tsv")) as handle:
                loci.extend(handle.read().splitlines())
    return hits, sorted(loci)


def compare(label, accessions, args, work):
    together, loci_t = run([accessions], args, os.path.join(work, label, "together"))
    single, loci_s = run([[a] for a in accessions], args, os.path.join(work, label, "single"))
    strong = lambda c: collections.Counter({k: v for k, v in c.items() if float(k[2]) >= 20})
    print("%s: hits together %d, one per call %d, differing %d (of them >= 20 bits: %d); "
          "loci %d and %d, identical: %s" % (
              label, sum(together.values()), sum(single.values()),
              sum(((together - single) + (single - together)).values()),
              sum(((strong(together) - strong(single))
                   + (strong(single) - strong(together))).values()),
              len(loci_t), len(loci_s), loci_t == loci_s))


def main():
    ref, tblastn, genomes, work, *accessions = sys.argv[1:]
    args = argparse.Namespace(genomes=genomes, ref=ref, tblastn=tblastn, out=None)
    compare("with_searchsp", accessions, args, work)

    real = subprocess.run

    def without(cmd, **kwargs):
        i = cmd.index("-searchsp")
        return real(cmd[:i] + cmd[i + 2:], **kwargs)

    s.subprocess.run = without
    compare("control_without_searchsp", accessions, args, work)


if __name__ == "__main__":
    main()
