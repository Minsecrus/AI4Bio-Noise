"""Read fixed columns from pinned, processed GSE224836 coverage tables."""
import gzip
import re
from struct import pack, unpack_from


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def layout(path):
    # Restricted to these archived XDR tables. Never execute R code or load objects.
    b = gzip.decompress(gzip.decompress(path.read_bytes()))
    n = unpack_from(">I", b, 35)[0]
    fields = b"chr gencoor strand gene txcoor refSeq cov start_5p end_3p".split()
    names = b"".join(pack(">II", 0x40009, len(x)) + x for x in fields)
    require(b[:6] == b"X\n\x00\x00\x00\x03" and b.endswith(names + pack(">I", 254)), path)
    offsets, levels = {}, {}
    start = 31
    for field, kind in zip(fields, (781, 13, 781, 781, 13, 16, 13, 13, 13)):
        require(unpack_from(">II", b, start) == (kind, n), (path, field))
        offsets[field] = start + 8
        # Skip the unused character column and the two unused count columns.
        start += 8 + (9 if kind == 16 else 4) * n
        if kind == 781:
            at = start + (26 if field == b"chr" else 12)
            size = unpack_from(">I", b, at)[0]
            at += 4
            lev = levels[field] = {}
            for i in range(1, size + 1):
                tag, length = unpack_from(">II", b, at)
                require(tag == 0x40009 and 0 < length < 200, "factor label")
                lev[b[at + 8:at + 8 + length].decode()] = i
                at += 8 + length
            if field == b"chr":
                at += 13  # first class attribute is written in full
            require(b[at + 24:at + 30] == b"factor" and len(lev) == size, "factor")
            start = at + 34
    require(names in b[start:start+300], "RDS footer")
    return b, n, offsets, levels


def totals(path, sites):
    b, n, offsets, levels = layout(path)

    def value(field, i):
        return unpack_from(">i", b, offsets[field] + 4 * i)[0]

    result = []
    for chrom, pos, strand, gene in sites:
        ids = [g for g in (gene, gene+"__SK1") if g in levels[b"gene"]]
        require(len(ids) == 1, "gene name")
        if chrom not in levels[b"chr"]:
            chrom = "chr" + chrom[3:].zfill(2)
        target = (levels[b"chr"][chrom], levels[b"strand"][strand], levels[b"gene"][ids[0]])
        left = offsets[b"gencoor"]
        matches = []
        for match in re.compile(re.escape(pack(">i", pos))).finditer(b, left, left + 4*n):
            i, remainder = divmod(match.start() - left, 4)
            if remainder == 0 and tuple(value(f, i) for f in (b"chr", b"strand", b"gene")) == target:
                matches.append(i)
        require(len(matches) == 1, (path.name, len(result), len(matches)))
        i = matches[0]
        window = range(i-25, i+26)
        require(all(value(b"gene", j) == target[2]
                    and value(b"gencoor", j) == pos + (1 if strand == "+" else -1)*(j-i)
                    and value(b"cov", j) >= 0 for j in window), (path.name, len(result), "window"))
        result.append(sum(value(b"cov", j) for j in window))
    return result
