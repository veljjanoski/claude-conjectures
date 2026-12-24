"""Search every GTDB representative proteome for the gene, without storing it.

Streams gtdb_proteins_aa_reps_r232.tar.gz (123 GB), unpacks it on the fly and
scores every protein file with the same profiles and the same rules as
find_gene.py. Only the matching proteins are kept.

Usage:
    python -I census_stream.py SOURCE DATA_DIR PROFILE_DIR OUT_DIR WORKERS [BYTES]
SOURCE is the URL of the archive, or a local file holding the archive or its
first part (for testing). With BYTES, a local file is taken to be still
downloading: the program waits for more until BYTES have been read, so the
search can run alongside the download.

Writes OUT_DIR/census_hits.tsv (the columns of gene_hits.tsv, preceded by the
genome accession) and OUT_DIR/census_genomes.tsv (every genome seen, with its
number of proteins). A dropped connection is resumed in place; if the program
itself stops, it has to start again from the beginning, and genomes already in
census_genomes.tsv are then skipped.
"""
import gzip
import os
import sys
import time
import urllib.request
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import find_gene  # noqa: E402

CHUNK = 1 << 20
MAX_PENDING = 48
_hmms = None


def raw_chunks(source, expected=None):
    """Yield the archive's bytes; for a URL, reconnect with a Range request
    whenever the connection drops; for a local file that is still growing,
    wait until `expected` bytes have been read."""
    if not source.startswith("http"):
        pos, idle = 0, 0
        with open(source, "rb") as fh:
            while True:
                block = fh.read(CHUNK)
                if block:
                    pos += len(block)
                    idle = 0
                    yield block
                elif expected is None or pos >= expected:
                    return
                else:
                    idle += 1
                    if idle > 720:                      # an hour without new data
                        raise IOError(f"download stalled at byte {pos}")
                    time.sleep(5)
        return
    pos, failures = 0, 0
    while True:
        try:
            req = urllib.request.Request(source, headers={"User-Agent": "python-urllib",
                                                          "Range": f"bytes={pos}-"})
            with urllib.request.urlopen(req, timeout=120) as r:
                if pos and r.status != 206:
                    raise IOError("server ignored the Range request")
                while True:
                    block = r.read(CHUNK)
                    if not block:
                        return
                    pos += len(block)
                    failures = 0
                    yield block
        except Exception as e:  # network errors: wait and resume at the same byte
            failures += 1
            if failures > 200:
                raise
            print(f"  connection lost at byte {pos}: {type(e).__name__}; retry {failures}",
                  file=sys.stderr, flush=True)
            time.sleep(min(300, 5 * failures))


def tar_members(chunks):
    """Yield (name, bytes) for every regular file in a .tar.gz byte stream."""
    inflate = zlib.decompressobj(31)
    buf = bytearray()
    need, name, size = 512, None, 0
    for chunk in chunks:
        buf += inflate.decompress(chunk)
        while len(buf) >= need:
            if name is None:
                header = bytes(buf[:512])
                del buf[:512]
                if header == b"\0" * 512:
                    continue
                fname = header[:100].rstrip(b"\0").decode()
                prefix = header[345:500].rstrip(b"\0").decode()
                size = int(header[124:136].rstrip(b"\0 ") or b"0", 8)
                kind = header[156:157]
                padded = (size + 511) // 512 * 512
                if kind in (b"0", b"\0") and size:
                    name, need = (prefix + "/" + fname if prefix else fname), padded
                elif padded:
                    name, need = "", padded          # skip other entries that carry data
            else:
                body = bytes(buf[:size])
                del buf[:need]
                if name:
                    yield name, body
                name, need = None, 512


def accession_of(member):
    base = member.rsplit("/", 1)[-1]
    if not base.endswith("_protein.faa.gz"):
        return None
    return base[:-len("_protein.faa.gz")].split("_", 1)[1]      # drop RS_ / GB_


def parse_faa(data):
    proteins, name, parts = [], None, []
    for line in gzip.decompress(data).decode().splitlines():
        if line.startswith(">"):
            if name is not None:
                proteins.append((name, "".join(parts)))
            f = line[1:].split(" # ")
            # Prodigal header: id # begin # end # strand # ...
            name = "|".join(x.strip() for x in f[:4]) if len(f) >= 4 else line[1:].split()[0]
            parts = []
        else:
            parts.append(line.strip())
    if name is not None:
        proteins.append((name, "".join(parts)))
    return [(n, s.rstrip("*")) for n, s in proteins]


def work(job):
    global _hmms
    acc, data, data_dir, profile_dir = job
    if _hmms is None:
        _hmms = find_gene.load_profiles(data_dir, profile_dir)
    proteins = parse_faa(data)
    seq = dict(proteins)
    scores = find_gene.score_proteins(_hmms, proteins) if proteins else {}
    rows = []
    for name in sorted(scores):
        row = [acc, name, len(seq[name])]
        for p in find_gene.PROFILES:
            row += list(scores[name].get(p, ("", "", "")))
        row.append(seq[name])
        rows.append("\t".join(str(x) for x in row))
    return acc, len(proteins), rows


def main():
    source, data_dir, profile_dir, out_dir, workers = sys.argv[1:6]
    expected = int(sys.argv[6]) if len(sys.argv) > 6 else None
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    genomes_path, hits_path = out_dir / "census_genomes.tsv", out_dir / "census_hits.tsv"
    done = set()
    if genomes_path.exists():
        done = {ln.split("\t")[0] for ln in genomes_path.read_text().splitlines()[1:]}
    new = not genomes_path.exists()
    columns = ["accession", "protein", "aa"] + \
              [f"{p}_{x}" for p in find_gene.PROFILES for x in ("score", "from", "to")] + ["sequence"]
    t0, seen, pending = time.time(), 0, []
    with open(genomes_path, "a", newline="\n") as fg, open(hits_path, "a", newline="\n") as fh, \
            ProcessPoolExecutor(int(workers)) as ex:
        if new:
            fg.write("accession\tmember\tproteins\n")
            fh.write("\t".join(columns) + "\n")

        def drain(limit):
            while len(pending) > limit:
                member, fut = pending.pop(0)
                acc, n, rows = fut.result()
                fg.write(f"{acc}\t{member}\t{n}\n")
                for r in rows:
                    fh.write(r + "\n")
            fg.flush()
            fh.flush()

        for member, data in tar_members(raw_chunks(source, expected)):
            acc = accession_of(member)
            if acc is None:
                continue
            seen += 1
            if acc not in done:
                pending.append((member, ex.submit(work, (acc, data, data_dir, profile_dir))))
                drain(MAX_PENDING)
            if seen % 2000 == 0:
                print(f"  {seen} genomes, {(time.time() - t0) / 60:.0f} min", file=sys.stderr, flush=True)
        drain(0)
    print(f"done: {seen} protein files seen, {seen - len(done)} searched now")


if __name__ == "__main__":
    main()
