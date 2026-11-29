#!/usr/bin/env python3
"""Differential parity and exon/intron/frame verification suite for VizslaProt 0.1.0rc1 vs stock miniprot v0.18."""

from __future__ import annotations

import argparse
import gzip
import os
import random
import re
import struct
import subprocess
import sys
import tempfile
import zlib
from collections import defaultdict
from pathlib import Path

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
SENSE_CODONS = [c for c, aa in CODON_TABLE.items() if aa != "*"]
STOP_CODONS = ["TAA", "TAG", "TGA"]
AA_LIST = sorted({aa for aa in CODON_TABLE.values() if aa != "*"})
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def write_bgzf(data: bytes, path: Path, block_size: int = 32768) -> None:
    """Write a valid RFC 1952 BGZF file (with BC extra subfield + 28-byte EOF block)."""
    with open(path, "wb") as out:
        for off in range(0, len(data), block_size):
            chunk = data[off : off + block_size]
            comp = zlib.compressobj(6, zlib.DEFLATED, -15)
            cdata = comp.compress(chunk) + comp.flush()
            crc = zlib.crc32(chunk) & 0xFFFFFFFF
            isize = len(chunk) & 0xFFFFFFFF
            bsize_m1 = len(cdata) + 26 - 1
            header = struct.pack(
                "<BBBBIBBHBBHH",
                0x1F, 0x8B, 0x08, 0x04, 0, 0, 255,
                6, ord("B"), ord("C"), 2, bsize_m1,
            )
            trailer = struct.pack("<II", crc, isize)
            out.write(header + cdata + trailer)
        # Standard empty BGZF EOF marker
        eof_comp = zlib.compressobj(6, zlib.DEFLATED, -15)
        eof_cdata = eof_comp.flush()
        eof_hdr = struct.pack(
            "<BBBBIBBHBBHH",
            0x1F, 0x8B, 0x08, 0x04, 0, 0, 255,
            6, ord("B"), ord("C"), 2, len(eof_cdata) + 26 - 1,
        )
        out.write(eof_hdr + eof_cdata + struct.pack("<II", 0, 0))


def generate_synthetic_fixture(out_dir: Path, n_genes: int = 30, n_hom: int = 10) -> tuple[Path, Path, Path]:
    """Generate a deterministic 2-contig multi-exon genome, truth GFF3, and exact + 90%-identity proteins."""
    rng = random.Random(20261130)
    bases = "ACGT"
    contigs = {"chrS1": [], "chrS2": []}
    gff_lines = ["##gff-version 3"]
    prot_lines = []
    hom_pool = []

    def rand_dna(n: int) -> str:
        return "".join(rng.choice(bases) for _ in range(n))

    def rand_intron(n: int) -> str:
        # Canonical GT...AG intron with poly-pyrimidine tract before AG
        body = rand_dna(max(20, n - 12))
        pyr = "".join(rng.choice("CT") for _ in range(8))
        return "GT" + body + pyr + "AG"

    for gidx in range(1, n_genes + 1):
        cname = "chrS1" if gidx <= n_genes // 2 else "chrS2"
        buf = contigs[cname]
        buf.append(rand_dna(1500))
        strand = "+" if gidx % 2 == 1 else "-"
        n_exons = rng.randint(3, 5)
        exon_codons = []
        for ex in range(n_exons):
            n_cod = rng.randint(55, 85)
            cods = [rng.choice(SENSE_CODONS) for _ in range(n_cod)]
            if ex == 0:
                cods[0] = "ATG"
            exon_codons.append("".join(cods))
        stop = rng.choice(STOP_CODONS)
        exon_codons[-1] = exon_codons[-1] + stop

        # Build transcript sequence with introns on coding strand, recording offsets
        tx_parts = []
        cds_rel = []
        cur = 0
        for ex, eseq in enumerate(exon_codons):
            tx_parts.append(eseq)
            cds_rel.append((cur, cur + len(eseq)))
            cur += len(eseq)
            if ex + 1 < n_exons:
                intr = rand_intron(rng.randint(300, 600))
                tx_parts.append(intr)
                cur += len(intr)
        tx_seq = "".join(tx_parts)
        genomic_start = sum(len(x) for x in buf)
        if strand == "+":
            buf.append(tx_seq)
            cds_abs = [(genomic_start + s + 1, genomic_start + e) for s, e in cds_rel]
        else:
            buf.append(revcomp(tx_seq))
            tx_len = len(tx_seq)
            cds_abs = sorted(
                [(genomic_start + (tx_len - e) + 1, genomic_start + (tx_len - s)) for s, e in cds_rel],
                key=lambda x: x[0],
            )

        gid = f"SYN{gidx:04d}"
        tid = f"{gid}.t1"
        gs, ge = cds_abs[0][0], cds_abs[-1][1]
        gff_lines.append(f"{cname}\tVizslaSim\tgene\t{gs}\t{ge}\t.\t{strand}\t.\tID={gid};Name={gid}")
        gff_lines.append(f"{cname}\tVizslaSim\tmRNA\t{gs}\t{ge}\t.\t{strand}\t.\tID={tid};Parent={gid};Name={tid}")
        for ex_i, (cs, ce) in enumerate(cds_abs, 1):
            gff_lines.append(
                f"{cname}\tVizslaSim\tCDS\t{cs}\t{ce}\t.\t{strand}\t0\tID={tid}.cds{ex_i};Parent={tid}"
            )

        full_cds = "".join(exon_codons)[:-3]  # exclude terminal stop codon from protein sequence
        prot = "".join(CODON_TABLE[full_cds[i : i + 3]] for i in range(0, len(full_cds), 3))
        prot_lines.append(f">{tid}_prot\n{prot}")
        if gidx <= n_hom:
            hom_pool.append((tid, prot))

    for cname in contigs:
        contigs[cname].append(rand_dna(1500))

    # Add 90%-identity homologs (mutate 10% of interior residues)
    for tid, prot in hom_pool:
        chars = list(prot)
        positions = list(range(5, len(chars) - 5))
        for pos in rng.sample(positions, max(1, len(chars) // 10)):
            orig = chars[pos]
            alts = [a for a in AA_LIST if a != orig]
            chars[pos] = rng.choice(alts)
        prot_lines.append(f">{tid}_hom90\n{''.join(chars)}")

    ref_fa = out_dir / "synth_ref.fa"
    gff3 = out_dir / "synth_ref.gff3"
    prot_faa = out_dir / "synth_proteins.faa"
    with open(ref_fa, "w", encoding="utf-8") as fh:
        for cname, parts in contigs.items():
            seq = "".join(parts)
            fh.write(f">{cname}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    gff3.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")
    prot_faa.write_text("\n".join(prot_lines) + "\n", encoding="utf-8")
    return ref_fa, gff3, prot_faa


def run_cmd(cmd: list[str], env: dict[str, str] | None = None) -> subprocess.CompletedProcess[bytes]:
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=merged_env)


def assert_exact_output(label: str, stock_out: bytes, vizsla_out: bytes) -> None:
    if stock_out != vizsla_out:
        s_lines = stock_out.decode("utf-8", errors="replace").splitlines()
        v_lines = vizsla_out.decode("utf-8", errors="replace").splitlines()
        first_diff = None
        for idx, (a, b) in enumerate(zip(s_lines, v_lines)):
            if a != b:
                first_diff = (idx + 1, a, b)
                break
        if first_diff is None:
            first_diff = (min(len(s_lines), len(v_lines)) + 1, f"<len={len(s_lines)}>", f"<len={len(v_lines)}>")
        raise AssertionError(
            f"[{label}] OUTPUT MISMATCH at line {first_diff[0]}:\n"
            f"  stock:      {first_diff[1]}\n"
            f"  vizslaprot: {first_diff[2]}"
        )
    print(f"  [PASS] {label}: 0 diffs ({len(vizsla_out)} bytes)")


def evaluate_gff_accuracy(gff_text: str, truth_gff3: Path, prot_faa: Path) -> dict[str, float | int]:
    """Compare primary Rank=1 GFF3 CDS predictions against truth_gff3 exon boundaries, intron chains, and frames."""
    prots: list[str] = []
    with open(prot_faa, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                prots.append(line[1:].strip().split()[0])

    truth_cds: dict[str, list[tuple[str, int, int, str, int]]] = defaultdict(list)
    with open(truth_gff3, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[2] == "CDS":
                attrs = dict(kv.split("=", 1) for kv in parts[8].split(";") if "=" in kv)
                truth_cds[attrs["Parent"]].append((parts[0], int(parts[3]), int(parts[4]), parts[6], int(parts[7])))
    for k in truth_cds:
        truth_cds[k].sort(key=lambda x: x[1])

    pred_cds: dict[str, list[tuple[str, int, int, str, int]]] = defaultdict(list)
    mapped_targets: set[str] = set()
    id_to_target: dict[str, str] = {}
    for line in gff_text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        attrs = dict(kv.split("=", 1) for kv in parts[8].split(";") if "=" in kv)
        if int(attrs.get("Rank", "1")) != 1:
            continue
        if parts[2] == "mRNA":
            tid = attrs["ID"]
            tgt = attrs["Target"].split()[0]
            id_to_target[tid] = tgt
            mapped_targets.add(tgt)
        elif parts[2] == "CDS":
            tgt = id_to_target.get(attrs["Parent"])
            if tgt:
                pred_cds[tgt].append((parts[0], int(parts[3]), int(parts[4]), parts[6], int(parts[7])))
    for k in pred_cds:
        pred_cds[k].sort(key=lambda x: x[1])

    exact_total = hom_total = exact_mapped = hom_mapped = 0
    exact_chain = hom_chain = 0
    exon_tp = exon_fp = exon_fn = 0
    intron_tp = intron_fp = intron_fn = 0
    phase_ok = phase_tot = 0

    for pname in prots:
        if pname.endswith("_prot"):
            tx = pname[:-5]
            is_hom = False
            exact_total += 1
            if pname in mapped_targets:
                exact_mapped += 1
        else:
            tx = pname.rsplit("_", 1)[0]
            is_hom = True
            hom_total += 1
            if pname in mapped_targets:
                hom_mapped += 1

        t_exons = truth_cds[tx]
        p_exons = pred_cds.get(pname, [])
        t_coords = [(c, s, e, st) for c, s, e, st, _ in t_exons]
        p_coords = [(c, s, e, st) for c, s, e, st, _ in p_exons]
        if t_exons == p_exons:
            if is_hom:
                hom_chain += 1
            else:
                exact_chain += 1

        t_set = set(t_coords)
        p_set = set(p_coords)
        exon_tp += len(t_set & p_set)
        exon_fp += len(p_set - t_set)
        exon_fn += len(t_set - p_set)

        t_introns = {(t_coords[i][0], t_coords[i][2], t_coords[i + 1][1], t_coords[i][3]) for i in range(len(t_coords) - 1)}
        p_introns = {(p_coords[i][0], p_coords[i][2], p_coords[i + 1][1], p_coords[i][3]) for i in range(len(p_coords) - 1)}
        intron_tp += len(t_introns & p_introns)
        intron_fp += len(p_introns - t_introns)
        intron_fn += len(t_introns - p_introns)

        t_phase = {(c, s, e, st): ph for c, s, e, st, ph in t_exons}
        for c, s, e, st, ph in p_exons:
            if (c, s, e, st) in t_phase:
                phase_tot += 1
                if t_phase[(c, s, e, st)] == ph:
                    phase_ok += 1

    exon_f1 = 2 * exon_tp / (2 * exon_tp + exon_fp + exon_fn) if exon_tp else 0.0
    intron_f1 = 2 * intron_tp / (2 * intron_tp + intron_fp + intron_fn) if intron_tp else 0.0
    phase_acc = phase_ok / phase_tot if phase_tot else 0.0
    return {
        "exact_total": exact_total,
        "exact_mapped": exact_mapped,
        "exact_full_chain": exact_chain,
        "hom_total": hom_total,
        "hom_mapped": hom_mapped,
        "hom_full_chain": hom_chain,
        "exon_tp": exon_tp,
        "exon_total": exon_tp + exon_fn,
        "exon_f1": exon_f1,
        "intron_tp": intron_tp,
        "intron_total": intron_tp + intron_fn,
        "intron_f1": intron_f1,
        "phase_ok": phase_ok,
        "phase_total": phase_tot,
        "phase_acc": phase_acc,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity & annotation accuracy test for VizslaProt 0.1.0rc1.")
    parser.add_argument("--stock", type=Path, required=True, help="Path to stock miniprot v0.18 binary")
    parser.add_argument("--vizslaprot", type=Path, required=True, help="Path to vizslaprot 0.1.0rc1 binary")
    parser.add_argument("--ref", type=Path, default=None, help="Optional reference FASTA (default: synthetic planted genome)")
    parser.add_argument("--gff3", type=Path, default=None, help="Optional truth GFF3 matching --ref")
    parser.add_argument("--proteins", type=Path, default=None, help="Optional query proteins FAA matching --ref")
    parser.add_argument("--extra-gz-ref", type=Path, default=None, help="Optional extra BGZF/gzip genome for .mpi binary parity")
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent, help="Repo root containing test/DPP3-*")
    args = parser.parse_args()

    stock = str(args.stock.resolve())
    vizsla = str(args.vizslaprot.resolve())

    # 1. Version check
    vp_ver = run_cmd([vizsla, "--version"])
    assert vp_ver.returncode == 0, f"vizslaprot --version failed: {vp_ver.stderr.decode()}"
    ver_str = vp_ver.stdout.decode().strip()
    assert "vizslaprot 0.1.0rc1" in ver_str and "0.18" in ver_str, f"Unexpected version: {ver_str}"
    print(f"[PASS] Version: {ver_str}")

    with tempfile.TemporaryDirectory(prefix="vizslaprot_parity_") as td:
        work = Path(td)

        if args.ref and args.gff3 and args.proteins:
            ref_fa, truth_gff3, prot_faa = args.ref, args.gff3, args.proteins
            fixture_label = f"real fixture ({ref_fa.name})"
        else:
            ref_fa, truth_gff3, prot_faa = generate_synthetic_fixture(work)
            fixture_label = "synthetic planted multi-exon fixture"

        print(f"=== Running differential parity on {fixture_label} ===")

        # Build compressed variants: standard single-member .gz, BGZF .fa.gz, and multi-member concatenated .faa.gz
        ref_bytes = ref_fa.read_bytes()
        prot_bytes = prot_faa.read_bytes()

        ref_gz = work / "ref.single.fa.gz"
        with gzip.open(ref_gz, "wb", compresslevel=6) as fh:
            fh.write(ref_bytes)

        ref_bgzf = work / "ref.bgzf.fa.gz"
        write_bgzf(ref_bytes, ref_bgzf)

        prot_gz = work / "prot.single.faa.gz"
        with gzip.open(prot_gz, "wb", compresslevel=6) as fh:
            fh.write(prot_bytes)

        # Multi-member concatenated gzip for query proteins (splits on a record boundary)
        split_at = prot_bytes.find(b"\n>", len(prot_bytes) // 2)
        if split_at > 0:
            p1, p2 = prot_bytes[: split_at + 1], prot_bytes[split_at + 1 :]
        else:
            p1, p2 = prot_bytes, b""
        prot_multi_gz = work / "prot.multi.faa.gz"
        prot_multi_gz.write_bytes(gzip.compress(p1) + (gzip.compress(p2) if p2 else b""))

        # 2. Core output format parity (PAF, GFF3, GFF-only, GTF, --aln --trans)
        modes = [
            ("PAF (-t 4)", ["-t", "4"], ref_fa, prot_faa, None),
            ("GFF3+PAF (--gff -t 4)", ["--gff", "-t", "4"], ref_fa, prot_faa, None),
            ("GFF-only (--gff-only -t 4)", ["--gff-only", "-t", "4"], ref_fa, prot_faa, None),
            ("GTF (--gtf -t 4)", ["--gtf", "-t", "4"], ref_fa, prot_faa, None),
            ("Residue+Trans (--gff --aln --trans -t 4)", ["--gff", "--aln", "--trans", "-t", "4"], ref_fa, prot_faa, None),
            ("Single-member .fa.gz + .faa.gz (--gff -t 4)", ["--gff", "-t", "4"], ref_gz, prot_gz, None),
            ("BGZF .fa.gz + multi-member .faa.gz (--gff -t 4)", ["--gff", "-t", "4"], ref_bgzf, prot_multi_gz, None),
            ("VIZSLAPROT_FORCE_ZLIB=1 on .fa.gz + .faa.gz (--gff -t 4)", ["--gff", "-t", "4"], ref_gz, prot_gz, {"VIZSLAPROT_FORCE_ZLIB": "1"}),
            ("VIZSLAPROT_FORCE_ZLIB=1 on BGZF .fa.gz (--gff -t 4)", ["--gff", "-t", "4"], ref_bgzf, prot_multi_gz, {"VIZSLAPROT_FORCE_ZLIB": "1"}),
        ]

        gff_output_for_accuracy = ""
        for label, flags, r_in, q_in, env in modes:
            ps = run_cmd([stock, *flags, str(r_in), str(q_in)])
            pv = run_cmd([vizsla, *flags, str(r_in), str(q_in)], env=env)
            assert ps.returncode == 0, f"stock failed ({label}): {ps.stderr.decode()}"
            assert pv.returncode == 0, f"vizslaprot failed ({label}): {pv.stderr.decode()}"
            assert_exact_output(label, ps.stdout, pv.stdout)
            if label == "GFF3+PAF (--gff -t 4)":
                gff_output_for_accuracy = pv.stdout.decode("utf-8")

        # 3. Binary .mpi index dump & restore parity
        s_mpi = work / "stock.mpi"
        v_mpi = work / "vizsla.mpi"
        ps = run_cmd([stock, "-t", "4", "-d", str(s_mpi), str(ref_bgzf)])
        pv = run_cmd([vizsla, "-t", "4", "-d", str(v_mpi), str(ref_bgzf)])
        assert ps.returncode == 0 and pv.returncode == 0
        assert s_mpi.read_bytes() == v_mpi.read_bytes(), "Binary .mpi index mismatch vs stock miniprot!"
        print(f"  [PASS] Binary .mpi index parity on BGZF input: bit-for-bit identical ({v_mpi.stat().st_size} bytes)")

        ps_r = run_cmd([stock, "--gff", "-t", "4", str(s_mpi), str(prot_gz)])
        pv_r = run_cmd([vizsla, "--gff", "-t", "4", str(v_mpi), str(prot_gz)])
        assert ps_r.returncode == 0 and pv_r.returncode == 0
        assert_exact_output("Restored .mpi mapping (--gff -t 4)", ps_r.stdout, pv_r.stdout)

        # Optional extra BGZF genome .mpi check (e.g. genome_4c.fa.gz)
        if args.extra_gz_ref and args.extra_gz_ref.is_file():
            es_mpi = work / "extra_stock.mpi"
            ev_mpi = work / "extra_vizsla.mpi"
            ps_e = run_cmd([stock, "-t", "4", "-d", str(es_mpi), str(args.extra_gz_ref)])
            pv_e = run_cmd([vizsla, "-t", "4", "-d", str(ev_mpi), str(args.extra_gz_ref)])
            assert ps_e.returncode == 0 and pv_e.returncode == 0
            assert es_mpi.read_bytes() == ev_mpi.read_bytes(), f"Extra .mpi mismatch on {args.extra_gz_ref}"
            print(f"  [PASS] Extra BGZF .mpi parity ({args.extra_gz_ref.name}): bit-for-bit identical ({ev_mpi.stat().st_size} bytes)")

        # 4. --memory-budget advisory mode checks
        print("=== Checking --memory-budget advisory mode ===")
        p_full = run_cmd([vizsla, "--gff", "-t", "4", "--memory-budget", "512M", str(ref_fa), str(prot_faa)])
        assert p_full.returncode == 0
        err_full = p_full.stderr.decode("utf-8")
        assert "fits at full sensitivity" in err_full, f"Expected full-sensitivity log, got:\n{err_full}"
        assert_exact_output("--memory-budget 512M (full sensitivity) vs stock", gff_output_for_accuracy.encode("utf-8"), p_full.stdout)

        for budget in ("64M", "32M"):
            p_tight = run_cmd([vizsla, "--gff", "-t", "4", "--memory-budget", budget, str(ref_fa), str(prot_faa)])
            assert p_tight.returncode == 0
            err_tight = p_tight.stderr.decode("utf-8")
            assert "reduced index density required" in err_tight, f"Expected reduced-density log for {budget}:\n{err_tight}"
            m_match = re.search(r"-M \d+->(\d+)", err_tight)
            assert m_match is not None, f"Could not parse stepped -M from budget log:\n{err_tight}"
            chosen_M = m_match.group(1)
            ps_m = run_cmd([stock, "--gff", "-t", "4", "-M", chosen_M, str(ref_fa), str(prot_faa)])
            assert ps_m.returncode == 0
            assert_exact_output(f"--memory-budget {budget} (auto -M {chosen_M}) vs stock -M {chosen_M}", ps_m.stdout, p_tight.stdout)

        p_tiny = run_cmd([vizsla, "--gff", "-t", "4", "--memory-budget", "8M", str(ref_fa), str(prot_faa)])
        assert p_tiny.returncode == 0
        assert "split the reference FASTA into" in p_tiny.stderr.decode("utf-8"), "Expected multi-part guidance on 8M budget"
        print("  [PASS] --memory-budget 8M emitted multi-part reference guidance")

        p_bad = run_cmd([vizsla, "--memory-budget", "invalid_size", str(ref_fa), str(prot_faa)])
        assert p_bad.returncode != 0, "Expected non-zero exit on invalid --memory-budget"
        print("  [PASS] Invalid --memory-budget rejected with non-zero exit")

        # 5. Planted exon boundary, intron chain, and reading frame accuracy verification
        print("=== Checking planted exon boundaries, intron chains, and reading frames ===")
        acc = evaluate_gff_accuracy(gff_output_for_accuracy, truth_gff3, prot_faa)
        print(
            f"  mapped: exact={acc['exact_mapped']}/{acc['exact_total']}, "
            f"hom90={acc['hom_mapped']}/{acc['hom_total']} | "
            f"full_intron_chain: exact={acc['exact_full_chain']}/{acc['exact_total']}, "
            f"hom90={acc['hom_full_chain']}/{acc['hom_total']} | "
            f"exon_F1={acc['exon_f1']:.4f} ({acc['exon_tp']}/{acc['exon_total']}) | "
            f"intron_F1={acc['intron_f1']:.4f} ({acc['intron_tp']}/{acc['intron_total']}) | "
            f"reading_frame={acc['phase_ok']}/{acc['phase_total']} ({acc['phase_acc']:.4f})"
        )
        assert acc["exact_mapped"] == acc["exact_total"], f"Missed exact protein mappings: {acc}"
        assert acc["hom_mapped"] == acc["hom_total"], f"Missed 90%-homolog mappings: {acc}"
        assert acc["exon_f1"] >= 0.98, f"Exon F1 below 0.98: {acc}"
        assert acc["intron_f1"] >= 0.98, f"Intron F1 below 0.98: {acc}"
        assert acc["phase_acc"] == 1.0, f"Reading frame phase mismatch on matched CDS: {acc}"
        print("  [PASS] Exon boundaries, intron chains, and reading frames verified")

        # 6. Upstream DPP3 test pair parity
        dpp_gen = args.repo_root / "test" / "DPP3-hs.gen.fa.gz"
        dpp_pep = args.repo_root / "test" / "DPP3-mm.pep.fa.gz"
        if dpp_gen.is_file() and dpp_pep.is_file():
            print("=== Checking upstream test/DPP3-hs.gen.fa.gz + DPP3-mm.pep.fa.gz ===")
            for label, flags, env in [
                ("DPP3 PAF", ["-t", "2"], None),
                ("DPP3 GFF3+aln", ["--gff", "--aln", "-t", "2"], None),
                ("DPP3 FORCE_ZLIB=1", ["--gff", "-t", "2"], {"VIZSLAPROT_FORCE_ZLIB": "1"}),
            ]:
                ps_d = run_cmd([stock, *flags, str(dpp_gen), str(dpp_pep)])
                pv_d = run_cmd([vizsla, *flags, str(dpp_gen), str(dpp_pep)], env=env)
                assert ps_d.returncode == 0 and pv_d.returncode == 0
                assert_exact_output(label, ps_d.stdout, pv_d.stdout)

    print("\nALL VIZSLAPROT PARITY AND ANNOTATION ACCURACY CHECKS PASSED (0 DIFFS).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
