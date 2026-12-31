"""
Shared test fixtures for baitUtils.

The fixtures build a small, deterministic dataset whose expected values can be
derived by hand:

Reference
    chrA: 3000 bp
    chrB: 2000 bp

Baits (all 120 bp unless noted)
    A_00..A_08   chrA, starts 0, 120, ..., 960      (9 baits, cover 0-1080)
    hole         chrA 1080-1380 has no bait          (300 bp gap)
    A_09..A_21   chrA, starts 1380, 1500, ..., 2820 (13 baits, cover 1380-2940)
    tail         chrA 2940-3000 uncovered           (60 bp)
    B_00..B_15   chrB, starts 0, 120, ..., 1800     (16 baits, cover 0-1920)
    tail         chrB 1920-2000 uncovered           (80 bp)
    G_00         chrB 500-630, two blocks of 60 bp with a 10 bp target insert
    L_00         chrA 500-620 with 20 mismatches    (milliBad 166, identity 83.4 %)
    U_00..U_02   random, no PSL row                 (unmapped)

Totals
    43 baits, 39 with identity >= 90 % and length >= 100
    chrA covered 2640 / 3000, chrB covered 1920 / 2000

Subset (baits_subset): the same baits without A_09..A_12 and B_14, B_15
    37 baits, 33 mapped
    chrA hole 1080-1860 (780 bp), chrB tail 1680-2000 uncovered
    chrA covered 2160 / 3000, chrB covered 1680 / 2000

The fake mappers only emit rows for the baits present in the query FASTA,
so the subset gets its own mapping.
"""

import os
import random
import stat
import sys
from pathlib import Path

import pytest

BAIT_LEN = 120
CHR_LENGTHS = {"chrA": 3000, "chrB": 2000}
A_STARTS_1 = list(range(0, 1080, 120))            # 9 baits
A_STARTS_2 = list(range(1380, 2940, 120))         # 13 baits
B_STARTS = list(range(0, 1920, 120))              # 16 baits
HOLE = ("chrA", 1080, 1380)

SUBSET_DROPPED = {"A_09", "A_10", "A_11", "A_12", "B_14", "B_15"}

EXPECTED = {
    "n_baits": 43,
    "n_mapped": 39,
    "n_unmapped": 4,
    "covered": {"chrA": 2640, "chrB": 1920},
    "hole": HOLE,
    "subset": {
        "n_baits": 37,
        "n_mapped": 33,
        "covered": {"chrA": 2160, "chrB": 1680},
        "hole": ("chrA", 1080, 1860),
    },
}


def _random_seq(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(rng: random.Random, seq: str, n: int) -> str:
    seq = list(seq)
    for pos in rng.sample(range(len(seq)), n):
        seq[pos] = rng.choice([b for b in "ACGT" if b != seq[pos]])
    return "".join(seq)


def _write_fasta(path: Path, records) -> None:
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def _paf_row(matches, mismatches, strand, qname, qsize, qstart, qend,
             tname, tsize, tstart, tend, blocks):
    """Build one PAF row with a cg:Z cigar and NM tag equivalent to _psl_row."""
    ops = []
    for (s1, _, t1), (s2, _, t2) in zip(blocks, blocks[1:]):
        ops.append(f"{s1}M")
        ops.append(f"{t2 - (t1 + s1)}D")
    ops.append(f"{blocks[-1][0]}M")
    gap_bases = sum(t2 - (t1 + s1) for (s1, _, t1), (_, _, t2) in zip(blocks, blocks[1:]))
    block_len = sum(b[0] for b in blocks) + gap_bases
    cols = [qname, qsize, qstart, qend, strand, tname, tsize, tstart, tend,
            matches, block_len, 60, f"NM:i:{mismatches + gap_bases}", "tp:A:P", f"cg:Z:{''.join(ops)}"]
    return "\t".join(str(c) for c in cols)


def _psl_row(matches, mismatches, strand, qname, qsize, qstart, qend,
             tname, tsize, tstart, tend, blocks):
    """Build one 21-column PSL row. blocks is a list of (size, qstart, tstart)."""
    q_num_insert = 0
    q_base_insert = 0
    t_num_insert = max(0, len(blocks) - 1)
    t_base_insert = 0
    for (s1, _, t1), (_, _, t2) in zip(blocks, blocks[1:]):
        t_base_insert += t2 - (t1 + s1)
    cols = [
        matches, mismatches, 0, 0,
        q_num_insert, q_base_insert, t_num_insert, t_base_insert,
        strand, qname, qsize, qstart, qend, tname, tsize, tstart, tend,
        len(blocks),
        ",".join(str(b[0]) for b in blocks) + ",",
        ",".join(str(b[1]) for b in blocks) + ",",
        ",".join(str(b[2]) for b in blocks) + ",",
    ]
    return "\t".join(str(c) for c in cols)


@pytest.fixture(scope="session")
def dataset(tmp_path_factory) -> dict:
    """Reference FASTA, bait FASTA and matching PSL with known coordinates."""
    rng = random.Random(20260925)
    root = tmp_path_factory.mktemp("dataset")

    ref = {name: _random_seq(rng, n) for name, n in CHR_LENGTHS.items()}
    baits = []
    psl_rows = []
    paf_rows = []

    def add_tile(prefix, idx, chrom, start):
        name = f"{prefix}_{idx:02d}"
        seq = ref[chrom][start:start + BAIT_LEN]
        baits.append((name, seq))
        args = (BAIT_LEN, 0, "+", name, BAIT_LEN, 0, BAIT_LEN,
                chrom, CHR_LENGTHS[chrom], start, start + BAIT_LEN, [(BAIT_LEN, 0, start)])
        psl_rows.append(_psl_row(*args))
        paf_rows.append(_paf_row(*args))

    for i, s in enumerate(A_STARTS_1 + A_STARTS_2):
        add_tile("A", i, "chrA", s)
    for i, s in enumerate(B_STARTS):
        add_tile("B", i, "chrB", s)

    # Gapped alignment: two 60 bp blocks separated by a 10 bp target insert.
    g_seq = ref["chrB"][500:560] + ref["chrB"][570:630]
    baits.append(("G_00", g_seq))
    g_args = (BAIT_LEN, 0, "+", "G_00", BAIT_LEN, 0, BAIT_LEN,
              "chrB", CHR_LENGTHS["chrB"], 500, 630, [(60, 0, 500), (60, 60, 570)])
    psl_rows.append(_psl_row(*g_args))
    paf_rows.append(_paf_row(*g_args))

    # Low identity bait: 20 mismatches over 120 bp.
    l_seq = _mutate(rng, ref["chrA"][500:620], 20)
    baits.append(("L_00", l_seq))
    l_args = (100, 20, "+", "L_00", BAIT_LEN, 0, BAIT_LEN,
              "chrA", CHR_LENGTHS["chrA"], 500, 620, [(BAIT_LEN, 0, 500)])
    psl_rows.append(_psl_row(*l_args))
    paf_rows.append(_paf_row(*l_args))

    # Unmapped baits.
    for i in range(3):
        baits.append((f"U_{i:02d}", _random_seq(rng, BAIT_LEN)))

    ref_fa = root / "reference.fa"
    bait_fa = root / "baits.fa"
    subset_fa = root / "baits_subset.fa"
    psl = root / "hits.psl"
    paf = root / "hits.paf"
    _write_fasta(ref_fa, ref.items())
    _write_fasta(bait_fa, baits)
    _write_fasta(subset_fa, [(name, seq) for name, seq in baits if name not in SUBSET_DROPPED])
    psl.write_text("\n".join(psl_rows) + "\n")
    paf.write_text("\n".join(paf_rows) + "\n")

    return {
        "root": root,
        "reference": ref_fa,
        "baits": bait_fa,
        "baits_subset": subset_fa,
        "psl": psl,
        "paf": paf,
        "reference_seqs": ref,
        "bait_seqs": dict(baits),
        "expected": EXPECTED,
    }


# awk program: print the alignment rows whose query (column `col`) is a
# sequence id of the FASTA given as the first file argument
_FILTER_AWK = (
    "FNR==NR { if (substr($0,1,1)==\">\") { split(substr($0,2), f, \" \"); ids[f[1]]=1 }; next } "
    "($COL in ids)"
)


@pytest.fixture
def fake_pblat(dataset, tmp_path, monkeypatch) -> Path:
    """
    Put a fake pblat on PATH that writes the fixture PSL rows of the baits
    present in the query FASTA (pblat's second positional argument) to the
    output argument.
    """
    bin_dir = tmp_path / "fakebin"
    bin_dir.mkdir()
    script = bin_dir / "pblat"
    awk = _FILTER_AWK.replace("$COL", "$10")
    script.write_text(
        "#!/usr/bin/env bash\n"
        "if [ $# -eq 0 ]; then echo 'pblat - fake' >&2; exit 0; fi\n"
        "out=\"${@: -1}\"\n"
        "query=\"${@: -2:1}\"\n"
        f"awk '{awk}' \"$query\" '{dataset['psl']}' > \"$out\"\n"
    )
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    return script


@pytest.fixture
def fake_minimap2(dataset, tmp_path, monkeypatch) -> Path:
    """Put a fake minimap2 on PATH that prints the fixture PAF to stdout."""
    bin_dir = tmp_path / "fakebin_mm2"
    bin_dir.mkdir()
    script = bin_dir / "minimap2"
    awk = _FILTER_AWK.replace("$COL", "$1")
    script.write_text(
        "#!/usr/bin/env bash\n"
        "if [ \"$1\" = --version ]; then echo fake; exit 0; fi\n"
        "query=\"${@: -1}\"\n"
        f"awk '{awk}' \"$query\" '{dataset['paf']}'\n"
    )
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    return script


@pytest.fixture
def fake_pblat_background(fake_pblat, dataset, tmp_path) -> Path:
    """
    Replace the fake pblat by one that writes bg.psl when the database
    (third argument from the end) is bg.fa, and the fixture rows otherwise.
    Returns the path of bg.fa. Background hits: A_00 twice (identities
    99.2 % and 85.0 %) and B_00 once (70.0 %).
    """
    bg_dir = tmp_path / "background"
    bg_dir.mkdir()
    bg_fa = bg_dir / "bg.fa"
    _write_fasta(bg_fa, [("bg1", _random_seq(random.Random(7), 1000))])
    rows = [_psl_row(matches, mismatches, "+", name, BAIT_LEN, 0, BAIT_LEN,
                     "bg1", 1000, start, start + BAIT_LEN, [(BAIT_LEN, 0, start)])
            for name, matches, mismatches, start in
            (("A_00", 119, 1, 0), ("A_00", 102, 18, 300), ("B_00", 84, 36, 600))]
    bg_psl = bg_dir / "bg.psl"
    bg_psl.write_text("\n".join(rows) + "\n")

    awk = _FILTER_AWK.replace("$COL", "$10")
    fake_pblat.write_text(
        "#!/usr/bin/env bash\n"
        "if [ $# -eq 0 ]; then echo 'pblat - fake' >&2; exit 0; fi\n"
        "out=\"${@: -1}\"\n"
        "query=\"${@: -2:1}\"\n"
        "database=\"${@: -3:1}\"\n"
        f"if [ \"$database\" = '{bg_fa}' ]; then hits='{bg_psl}'; else hits='{dataset['psl']}'; fi\n"
        f"awk '{awk}' \"$query\" \"$hits\" > \"$out\"\n"
    )
    return bg_fa


@pytest.fixture
def run_cli(monkeypatch):
    """Run the baitUtils CLI in-process with the given argument list."""
    from baitUtils.__main__ import main

    def _run(argv):
        monkeypatch.setattr(sys, "argv", ["baitUtils"] + [str(a) for a in argv])
        return main()

    return _run
