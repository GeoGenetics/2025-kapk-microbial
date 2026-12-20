"""Restrict a frozen assignment to exactly the original assembly's sequence dictionary."""

import sys
import pysam
import collections
from pathlib import Path

target, ids, out, *bams = sys.argv[1:]
with pysam.FastxFile(target) as fa:
    sizes = {r.name: len(r.sequence) for r in fa}
assert set(sizes) == set(Path(ids).read_text().splitlines())
header = pysam.AlignmentHeader.from_references(list(sizes), list(sizes.values()))
with pysam.AlignmentFile(out, "wb", header=header, threads=3) as output:
    for bam in bams:
        stats = collections.Counter()
        with pysam.AlignmentFile(bam, threads=2) as src:
            refs = {src.get_tid(n): header.get_tid(n) for n in sizes}
            missing = {n for n in sizes if src.get_tid(n) < 0}
            if missing:
                # The frozen S17 input omits exactly this target from @SQ.
                assert Path(bam).name == "S17.bam" and missing == {"k119_227342"}, (
                    missing
                )
                print("Absent reference in S17", sorted(missing), flush=True)
                del refs[-1]
            assert all(
                src.get_reference_length(n) == length
                for n, length in sizes.items()
                if n not in missing
            )
            for r in src:
                stats["input"] += 1
                if r.is_unmapped or r.reference_id not in refs:
                    stats["outside"] += 1
                    continue
                if (
                    r.is_secondary
                    or r.is_supplementary
                    or r.is_qcfail
                    or r.is_duplicate
                ):
                    stats["flagged"] += 1
                    continue
                if r.query_length < 10:
                    stats["too_short"] += 1
                    continue
                assert r.has_tag("MD"), r.query_name
                stats["mapped"] += 1
                stats["paired" if r.is_paired else "single"] += 1
                r.reference_id = refs[r.reference_id]
                if r.next_reference_id >= 0:
                    assert r.next_reference_id in refs
                    r.next_reference_id = refs[r.next_reference_id]
                output.write(r)
        print(Path(bam).name, dict(stats), flush=True)
