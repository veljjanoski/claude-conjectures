"""Compare two copies of a GUN4-type gene end and decide whether one is a "replacement".

The page's rule: "at least 12 unrelated nucleotides between 600-nt flanks that each had at
most two differences". The page does not say how the flanks are placed or what "unrelated"
means, so this file fixes one reading and keeps every number needed to try others.

Two sequences are first laid side by side through their shared exact words (`chain`), which
gives a list of matched stretches and, between them, "events": places where the two differ
(a single letter, an insertion, or two stretches that share nothing). `classify` then asks:

  middle       from the end of the signature codons to the end of the GUN4 stop codon (the part
               of the gene after the signature); an event that crosses one of these two
               boundaries belongs to the middle
  candidate    an event in the middle with at least 12 letters on both sides that are unrelated:
               their best local alignment (+1 match, -1 mismatch, -2 per gap letter) scores
               under half the length of the shorter side. An event that holds a letter other
               than A, C, G or T (an assembly gap) is never a candidate.
  replacement  a candidate whose own flanks are near-identical: the 600 letters right before it
               and the 600 right after it are fully laid side by side and each holds at most 2
               differences (a flank is 600 letters in each of the two sequences; a difference
               counts when it lies within the flank of either one)
  comparable   a pair in which a replacement could have been seen: either it has one, or the
               600 letters before the middle and the 600 after it are near-identical by the
               same test
"""
import numpy as np

K = 12            # word length for laying two sequences side by side
ED_CELL_LIMIT = 4_000_000


def exact_matches(a, b, k=K):
    """Maximal exact matches of at least k letters: list of (i, j, length), a[i:i+length] == b[j:j+length]."""
    index = {}
    for j in range(len(b) - k + 1):
        index.setdefault(b[j:j + k], []).append(j)
    diagonals = {}
    for i in range(len(a) - k + 1):
        for j in index.get(a[i:i + k], ()):
            diagonals.setdefault(j - i, []).append(i)
    out = []
    for d, starts in diagonals.items():
        run_start = prev = starts[0]
        for i in starts[1:]:
            if i != prev + 1:
                out.append((run_start, run_start + d, prev - run_start + k))
                run_start = i
            prev = i
        out.append((run_start, run_start + d, prev - run_start + k))
    out.sort()
    return out


def chain(a, b, k=K, max_matches=4000):
    """Best colinear set of exact matches (most letters matched), overlaps trimmed.

    Returns a list of (i, j, length) with strictly increasing, non-overlapping spans in both
    sequences, or [] when nothing matches. Ties are broken towards the earlier match.
    """
    ms = exact_matches(a, b, k)
    if not ms:
        return []
    if len(ms) > max_matches:                      # repeats: keep the longest matches
        ms = sorted(sorted(ms, key=lambda m: (-m[2], m))[:max_matches])
    n = len(ms)
    ii = np.array([m[0] for m in ms])
    jj = np.array([m[1] for m in ms])
    ll = np.array([m[2] for m in ms])
    ei, ej = ii + ll, jj + ll
    score = ll.astype(np.int64).copy()
    back = np.full(n, -1)
    for s in range(1, n):
        ok = (ii[:s] < ii[s]) & (jj[:s] < jj[s]) & (ei[:s] < ei[s]) & (ej[:s] < ej[s])
        if not ok.any():
            continue
        overlap = np.maximum(0, np.maximum(ei[:s] - ii[s], ej[:s] - jj[s]))
        gain = np.where(ok & (overlap < ll[s]), score[:s] + ll[s] - overlap, -1)
        t = int(np.argmax(gain))
        if gain[t] > score[s]:
            score[s], back[s] = gain[t], t
    s = int(np.argmax(score))
    picked = []
    while s >= 0:
        picked.append(s)
        s = int(back[s])
    picked.reverse()
    out = []
    for s in picked:
        i, j, length = int(ii[s]), int(jj[s]), int(ll[s])
        if out:
            pi, pj, pl = out[-1]
            o = max(0, pi + pl - i, pj + pl - j)
            i, j, length = i + o, j + o, length - o
        if length > 0:
            out.append((i, j, length))
    return out


def edit_distance(x, y):
    """Number of single-letter changes, insertions and deletions that turn x into y."""
    if not x or not y:
        return len(x) + len(y)
    if len(x) * len(y) > ED_CELL_LIMIT:
        return max(len(x), len(y))                 # far too long to be a small difference
    ya = np.frombuffer(y.encode(), dtype=np.uint8)
    cols = np.arange(len(y) + 1)
    row = cols.copy()
    for i, ch in enumerate(x, 1):
        t = np.empty(len(y) + 1, dtype=np.int64)
        t[0] = i
        t[1:] = np.minimum(row[:-1] + (ya != ord(ch)), row[1:] + 1)
        row = np.minimum.accumulate(t - cols) + cols
    return int(row[-1])


def local_score(x, y, match=1, mismatch=-1, gap=-2):
    """Best local alignment score (Smith-Waterman, linear gap cost)."""
    if not x or not y:
        return 0
    if len(x) * len(y) > ED_CELL_LIMIT:
        x, y = x[:2000], y[:2000]
    ya = np.frombuffer(y.encode(), dtype=np.uint8)
    cols = np.arange(len(y) + 1) * (-gap)
    row = np.zeros(len(y) + 1, dtype=np.int64)
    best = 0
    for ch in x:
        t = np.zeros(len(y) + 1, dtype=np.int64)
        t[1:] = np.maximum(0, np.maximum(row[:-1] + np.where(ya == ord(ch), match, mismatch), row[1:] + gap))
        row = np.maximum.accumulate(t + cols) - cols
        m = int(row.max())
        if m > best:
            best = m
    return best


_COMP = str.maketrans("ACGT", "TGCA")


def _revcomp(seq):
    return seq.translate(_COMP)[::-1]


def _other(letters):
    """Number of letters that are not A, C, G or T."""
    return sum(1 for c in letters if c not in "ACGT")


def compare(a, b, k=K):
    """Lay two sequences side by side. Returns None when they share no chain, else a dict:

      span     [a_start, a_end, b_start, b_end] of the part laid side by side
      matched  letters in exact matches
      events   [a_pos, a_len, b_pos, b_len, edit_distance, local_score, other_letters,
               inverted_score] for every place where the two differ inside the span, in order
               (other_letters: how many of its letters are not A, C, G or T, such as the N of an
               assembly gap; inverted_score: local alignment score of one side against the
               reverse complement of the other, for events of at least 12 letters on both sides)
    """
    ch = chain(a, b, k)
    if not ch:
        return None
    events = []
    for (i1, j1, l1), (i2, j2, _) in zip(ch, ch[1:]):
        a0, b0 = i1 + l1, j1 + l1
        xa, xb = a[a0:i2], b[b0:j2]
        if len(xa) == len(xb) == 1:
            events.append([a0, 1, b0, 1, 1, 0, _other(xa + xb), 0])
            continue
        ed = edit_distance(xa, xb)
        if len(xa) == len(xb) and sum(p != q for p, q in zip(xa, xb)) == ed and ed < len(xa) / 2:
            # a few single-letter changes close together: one event per changed letter
            for off, (p, q) in enumerate(zip(xa, xb)):
                if p != q:
                    events.append([a0 + off, 1, b0 + off, 1, 1, 0, _other(p + q), 0])
            continue
        events.append([a0, len(xa), b0, len(xb), ed,
                       local_score(xa, xb) if min(len(xa), len(xb)) >= 4 else 0, _other(xa + xb),
                       local_score(xa, _revcomp(xb)) if min(len(xa), len(xb)) >= 12 else 0])
    last = ch[-1]
    return dict(span=[ch[0][0], last[0] + last[2], ch[0][1], last[1] + last[2]],
                matched=sum(m[2] for m in ch), events=events)


def _flank_diffs(rec, a_lo, a_hi, b_lo, b_hi, flank, skip=None, indel_as_one=False):
    """Differences in the `flank` letters before (a_lo, b_lo) and after (a_hi, b_hi).

    Returns (left, right); a side is None when the chained span does not reach `flank` letters
    out in both sequences. Events between the two boundaries are ignored.
    """
    sa, ea, sb, eb = rec["span"]
    left = 0 if (a_lo - flank >= sa and b_lo - flank >= sb) else None
    right = 0 if (a_hi + flank <= ea and b_hi + flank <= eb) else None
    for e in rec["events"]:
        if e is skip:
            continue
        a0, al, b0, bl, ed = e[:5]
        if indel_as_one and (al == 0 or bl == 0):
            ed = 1                                  # a run of inserted or deleted letters as one difference
        a1, b1 = a0 + al, b0 + bl
        if a1 <= a_lo and b1 <= b_lo and not (a0 >= a_lo and b0 >= b_lo):
            if left is not None and (a1 > a_lo - flank or b1 > b_lo - flank):
                left += ed
        elif a0 >= a_hi and b0 >= b_hi and not (a1 <= a_lo and b1 <= b_lo):
            if right is not None and (a0 < a_hi + flank or b0 < b_hi + flank):
                right += ed
    return left, right


def classify(rec, anchors, flank=600, max_diff=2, min_len=12, unrelated=0.5, indel_as_one=False):
    """Apply the replacement rule to one stored comparison.

    rec      output of `compare`
    anchors  (a_sig_end, a_after_stop, b_sig_end, b_after_stop): positions in the two sequences

    Returns a dict:
      anchor_ok     the flanks around the middle are covered and near-identical
      anchor_left, anchor_right   their differences (None = not covered)
      n_middle_events, middle_diff
      candidates    unrelated events in the middle of at least min_len letters on both sides
      best          the candidate with near-identical flanks that has the longest shorter side,
                    as [a_pos, a_len, b_pos, b_len, edit, local, left_diff, right_diff, inverted]
      best_any      the longest candidate whatever its own flanks (same layout, with the
                    differences of the flanks around the middle)
      replacement   best is not None
      comparable    replacement or anchor_ok
      longest       the middle event with the longest shorter side, related or not
    """
    out = dict(comparable=False, replacement=False, anchor_ok=False, anchor_left=None, anchor_right=None,
               n_middle_events=0, middle_diff=0, candidates=0, best=None, best_any=None, longest=None)
    if rec is None:
        return out
    a_sig, a_after, b_sig, b_after = anchors
    ev = rec["events"]
    left_a, left_b = min(a_sig, _map(rec, b_sig, 1, 0, "start")), min(b_sig, _map(rec, a_sig, 0, 1, "start"))
    right_a, right_b = max(a_after, _map(rec, b_after, 1, 0, "end")), max(b_after, _map(rec, a_after, 0, 1, "end"))
    changed = True
    while changed:                                  # events that cross a boundary join the middle
        changed = False
        for e in ev:
            a0, al, b0, bl = e[:4]
            a1, b1 = a0 + al, b0 + bl
            touches = (a0 < right_a and a1 > left_a) or (b0 < right_b and b1 > left_b)
            if touches and (a0 < left_a or b0 < left_b or a1 > right_a or b1 > right_b):
                left_a, left_b = min(left_a, a0), min(left_b, b0)
                right_a, right_b = max(right_a, a1), max(right_b, b1)
                changed = True
    middle = [e for e in ev if e[0] >= left_a and e[0] + e[1] <= right_a
              and e[2] >= left_b and e[2] + e[3] <= right_b]
    al_, ar_ = _flank_diffs(rec, left_a, right_a, left_b, right_b, flank, indel_as_one=indel_as_one)
    out.update(anchor_left=al_, anchor_right=ar_, n_middle_events=len(middle),
               middle_diff=sum(e[4] for e in middle),
               anchor_ok=al_ is not None and ar_ is not None and al_ <= max_diff and ar_ <= max_diff)
    for e in middle:
        short = min(e[1], e[3])
        if out["longest"] is None or short > min(out["longest"][1], out["longest"][3]):
            out["longest"] = e
        if short >= min_len and e[5] < unrelated * short and e[6] == 0:
            out["candidates"] += 1
            if out["best_any"] is None or short > min(out["best_any"][1], out["best_any"][3]):
                out["best_any"] = list(e[:6]) + [al_, ar_, e[7]]
            fl, fr = _flank_diffs(rec, e[0], e[0] + e[1], e[2], e[2] + e[3], flank, skip=e,
                                   indel_as_one=indel_as_one)
            if fl is not None and fr is not None and fl <= max_diff and fr <= max_diff:
                if out["best"] is None or short > min(out["best"][1], out["best"][3]):
                    out["best"] = list(e[:6]) + [fl, fr, e[7]]
    out["replacement"] = out["best"] is not None
    out["comparable"] = out["replacement"] or out["anchor_ok"]
    return out


def _map(rec, pos, src, dst, side):
    """Position in one sequence -> the position laid beside it in the other.

    src/dst: 0 for sequence a, 1 for b. Inside an event the answer is the event's start
    (side="start") or end (side="end") in the other sequence. Outside the chained span the
    position is carried over at the span's edge offset.
    """
    sa, ea, sb, eb = rec["span"]
    s_src, s_dst = (sa, sb) if src == 0 else (sb, sa)
    cur_src, cur_dst = s_src, s_dst
    if pos <= s_src:
        return s_dst + (pos - s_src)
    for e in rec["events"]:
        e_src, l_src, e_dst, l_dst = (e[0], e[1], e[2], e[3]) if src == 0 else (e[2], e[3], e[0], e[1])
        if pos <= e_src:
            return cur_dst + (pos - cur_src)
        if pos < e_src + l_src:
            return e_dst if side == "start" else e_dst + l_dst
        cur_src, cur_dst = e_src + l_src, e_dst + l_dst
    return cur_dst + (pos - cur_src)
