"""The rules this re-run fixes where the page gives none, in one place.

Each function takes one locus record (a line of loci.jsonl) and keyword cut-offs, so the
summary can re-apply the same rule with other cut-offs.
"""
GUN4_GA = 29.2      # Pfam gathering cut-off of PF05419 (GUN4)
Y1_GA = 23.0        # Pfam gathering cut-off of PF01797 (Y1_Tnp)
Y1_MODEL_LEN = 121


def is_gun4(locus, need_profile=True, min_score=GUN4_GA):
    """GUN4-type gene end: the page's signature, in a reading frame that reaches a stop codon
    on the contig, and (unless need_profile is False) whose frame matches the Pfam GUN4 profile."""
    if locus["stop"] is None or locus.get("kind", "gun4") != "gun4":
        return False
    if not need_profile:
        return True
    return locus["gun4_score"] is not None and locus["gun4_score"] >= min_score


def y1_state(locus, min_score=Y1_GA, min_cov=100, max_dist=500, remnant_score=15.0, remnant_dist=1000):
    """State of the Y1 gene just downstream of a GUN4-type gene end.

    Distances are counted from the end of the GUN4 stop codon, on the GUN4 strand.

      intact   a Y1-profile match on the opposite strand (the two genes point at each other)
               scoring at least `min_score` bits and covering at least `min_cov` of the profile's
               121 positions, in a reading frame that has a start codon (ATG, GTG or TTG) at or
               before the match and is not cut by the end of the contig or of the searched
               stretch, and whose near end lies at most `max_dist` letters after the GUN4 stop
      cut      the same, but the reading frame runs off the searched stretch (in practice a
               contig end): the gene may or may not be whole
      remnant  any other Y1-profile match of at least `remnant_score` bits, on either strand,
               whose reading frame begins at most `remnant_dist` letters after the GUN4 stop
      none     nothing of the above
    """
    state = "none"
    for h in locus["y1"]:
        cov = h["hmm_to"] - h["hmm_from"] + 1
        good = (h["strand"] == "-" and h["score"] >= min_score and cov >= min_cov
                and h["orf_start"] <= max_dist)
        if good and h["start_before"] and not h["left_open"] and not h["right_open"]:
            return "intact"
        if good and (h["left_open"] or h["right_open"]):
            state = "cut"
        elif state == "none" and h["score"] >= remnant_score and h["orf_start"] <= remnant_dist:
            state = "remnant"
    return state


def has_motif(locus, max_mismatch=2, max_offset=500, strand=None):
    """A complete copy of the 16-letter motif (at most `max_mismatch` mismatches) that starts in
    the `max_offset` letters after the GUN4 stop codon (or up to 16 letters before its end)."""
    return any(m["mismatches"] <= max_mismatch and -16 <= m["offset"] <= max_offset
               and (strand is None or m["strand"] == strand) for m in locus["motifs"])


def has_tail(locus, max_mismatch=2):
    """The conserved gene tail (my reading of the page's "conserved sequence that follows variable
    segments": TCTYGC, 2 to 5 letters, AGACTTGT) lies around the stop codon with at most
    `max_mismatch` mismatches in its 14 fixed letters."""
    return locus.get("tail") is not None and locus["tail"]["mismatches"] <= max_mismatch


def pair_class(state_a, motif_a, state_b, motif_b):
    """Class of a pair of loci, from the more complete of the two:
    intact > cut > remnant > motif (motif and no Y1 match) > none."""
    for want in ("intact", "cut", "remnant"):
        if want in (state_a, state_b):
            return want
    return "motif" if (motif_a or motif_b) else "none"
