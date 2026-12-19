import struct, bisect, numpy as np
SEQ = "=ACMGRSVTWYHKDBN"
def pileup(txt, ri, positions, minmq=30, minbq=30):
    """positions: sorted 0-based. Returns counts (n,5) for A,C,G,T,other and number of reads overlapping."""
    P = list(positions); n = len(P); cnt = np.zeros((n, 5), np.int32); nreads = 0
    p = 0; N = len(txt)
    while p + 8 <= N:
        bs = struct.unpack_from("<i", txt, p)[0]
        if p + 4 + bs > N: break
        refID, pos, lrn, mapq, _bin, ncig, flag, lseq = struct.unpack_from("<iiBBHHHi", txt, p + 4)
        rec = p + 4; p += 4 + bs
        if refID != ri or pos >= (P[-1] + 1): break
        if flag & 0xF04 or mapq < minmq: continue
        k = bisect.bisect_left(P, pos)
        if k >= n or P[k] > pos + lseq + 60: continue
        nreads += 1
        q = rec + 32 + lrn
        cig = struct.unpack_from("<%dI" % ncig, txt, q); q += 4 * ncig
        seqo = q; qualo = q + (lseq + 1) // 2
        rpos = pos; qpos = 0
        for cv in cig:
            op = cv & 15; L = cv >> 4
            if op in (0, 7, 8):
                kk = bisect.bisect_left(P, rpos)
                while kk < n and P[kk] < rpos + L:
                    qi = qpos + (P[kk] - rpos)
                    if txt[qualo + qi] >= minbq:
                        bb = txt[seqo + (qi >> 1)]; code = (bb >> 4) if (qi & 1) == 0 else (bb & 15)
                        b = SEQ[code]
                        cnt[kk, "ACGT".index(b) if b in "ACGT" else 4] += 1
                    kk += 1
                rpos += L; qpos += L
            elif op in (2, 3): rpos += L
            elif op in (1, 4): qpos += L
    return cnt, nreads
