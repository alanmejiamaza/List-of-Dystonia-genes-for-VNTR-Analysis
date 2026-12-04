#!/usr/bin/env python3
"""
repeat_expansion_phased_sizer.py (Enhanced Columnar Motif & Interruption Parser)

Cohort-scale, phased repeat-allele sizer for an arbitrary panel of pathogenic
tandem-repeat loci, updated to parse and print individual motif blocks, counts,
and interruptions sequentially into distinct columns (e.g., Block 1, Interruption, Block 2).
"""

import argparse
import collections
import concurrent.futures
import csv
import logging
import os
import re
import traceback
import pysam

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger("repeat_sizer")

OP_M, OP_I, OP_D, OP_N, OP_S, OP_H, OP_P, OP_EQ, OP_X = range(9)
MATCH_OPS = (OP_M, OP_EQ, OP_X)


# --------------------------------------------------------------------------
# Locus panel parsing & Structured Motif Decomposition
# --------------------------------------------------------------------------

def _canonical_period(motifs):
    lengths = [len(m) for m in motifs if m]
    if not lengths:
        return 1
    counts = collections.Counter(lengths)
    max_count = max(counts.values())
    return max(l for l, c in counts.items() if c == max_count)


def parse_locus_panel(path):
    loci = []
    seen_ids = collections.Counter()
    with open(path, "r") as f:
        for lineno, raw_line in enumerate(f, 1):
            line = raw_line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            chrom, start_s, end_s, attr_str = parts[0], parts[1], parts[2], parts[3]
            try:
                start0, end0 = int(start_s), int(end_s)
            except ValueError:
                continue
            if end0 <= start0:
                continue

            attrs = {}
            for field in attr_str.split(";"):
                field = field.strip()
                if not field or "=" not in field:
                    continue
                k, v = field.split("=", 1)
                attrs[k.strip()] = v.strip()

            locus_id = attrs.get("ID", f"{chrom}:{start0}-{end0}")
            seen_ids[locus_id] += 1
            if seen_ids[locus_id] > 1:
                locus_id = f"{locus_id}__dup{seen_ids[locus_id]}"

            motifs_raw = attrs.get("MOTIFS", "")
            motifs = [m.strip().upper() for m in motifs_raw.split(",") if m.strip()]
            disease, _, gene = locus_id.partition("_")
            if not gene:
                gene = locus_id

            loci.append({
                "id": locus_id,
                "disease": disease,
                "gene": gene,
                "chrom": chrom,
                "start0": start0,
                "end0": end0,
                "start_pos": start0,
                "end_pos": end0 - 1,
                "span_bp": end0 - start0,
                "motifs": motifs,
                "period_bp": _canonical_period(motifs),
            })
    return loci

def decompose_allele_structure(sequence, motifs):
    """
    Parses a sequence string into structured columnar blocks and interruptions 
    based on the target locus motifs (e.g., (CAG)8 - CAA - CAG).
    """
    if not sequence or not motifs:
        return {"Structure_String": sequence, "Block_1_Motif": "", "Block_1_Count": 0}

    primary_motif = motifs[0]
    pm_len = len(primary_motif)
    
    pattern = re.compile(f"({primary_motif})+|([A-Z]+)")
    
    components = []
    block_idx = 1
    structured_dict = {}
    
    curr_pos = 0
    while curr_pos < len(sequence):
        match = re.match(f"({primary_motif})+", sequence[curr_pos:])
        if match:
            segment = match.group(0)
            count = len(segment) // pm_len
            col_name = f"Segment_{block_idx}_Motif_{primary_motif}_Count"
            structured_dict[col_name] = count
            components.append(f"({primary_motif}){count}")
            curr_pos += len(segment)
        else:
            next_match = re.search(f"({primary_motif})+", sequence[curr_pos:])
            next_idx = curr_pos + next_match.start() if next_match else len(sequence)
            interruption = sequence[curr_pos:next_idx]
            if interruption:
                col_name = f"Segment_{block_idx}_Interruption"
                structured_dict[col_name] = interruption
                components.append(interruption)
            curr_pos = next_idx
        block_idx += 1

    structured_dict["Structured_Notation"] = "-".join(components) if components else sequence
    return structured_dict
    
# --------------------------------------------------------------------------
# Index handling & VCF/BAM operations
# --------------------------------------------------------------------------

def ensure_vcf_index(vcf_path):
    if not vcf_path or not os.path.exists(vcf_path):
        return False
    if os.path.exists(vcf_path + ".tbi") or os.path.exists(vcf_path + ".csi"):
        return True
    try:
        pysam.tabix_index(vcf_path, preset="vcf", force=False)
        return True
    except Exception:
        return False


def ensure_bam_index(bam_path):
    bai_alt = bam_path[:-4] + ".bai" if bam_path.endswith(".bam") else bam_path + ".bai"
    if os.path.exists(bam_path + ".bai") or os.path.exists(bai_alt) or os.path.exists(bam_path + ".csi"):
        return True
    try:
        pysam.index(bam_path)
        return True
    except Exception:
        return False


def _resolve_contig(chrom, available_contigs):
    if chrom in available_contigs:
        return chrom
    alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
    if alt in available_contigs:
        return alt
    return None


def load_vcf_phasing_data(vcf, locus, sample, vcf_contigs):
    if vcf is None or sample not in vcf.header.samples:
        return [], "no_vcf"
    chrom = _resolve_contig(locus["chrom"], vcf_contigs)
    if chrom is None:
        return [], "no_matching_contig"

    variants = []
    try:
        for rec in vcf.fetch(chrom, locus["start0"], locus["end0"]):
            if not (locus["start0"] < rec.pos <= locus["end0"]):
                continue
            gt = rec.samples[sample].get("GT", (None, None))
            gt_str = "/".join(str(a) if a is not None else "." for a in gt) if gt else "./."
            variants.append({
                "pos": rec.pos,
                "ref": rec.ref,
                "alt": "".join(rec.alts) if rec.alts else "",
                "gt": gt_str,
            })
    except Exception:
        return [], "fetch_error"
    return variants, "ok"


def _variant_is_hom_alt(v):
    alleles = v.get("gt", "").replace("|", "/").split("/")
    return len(alleles) == 2 and alleles[0] == alleles[1] == "1"


def scan_read_across_locus(rec, start_pos, end_pos):
    if rec.cigartuples is None or rec.query_sequence is None:
        return [], []

    seq_positions = []
    insertions = []
    ref_pos = rec.reference_start
    q_pos = 0
    query_seq = rec.query_sequence

    for op, length in rec.cigartuples:
        if op in MATCH_OPS:
            for _ in range(length):
                if start_pos <= ref_pos <= end_pos:
                    seq_positions.append((ref_pos, query_seq[q_pos].upper()))
                ref_pos += 1
                q_pos += 1
        elif op == OP_I:
            anchor = ref_pos - 1
            if start_pos <= anchor <= end_pos or start_pos <= ref_pos <= end_pos:
                ins_seq = query_seq[q_pos:q_pos + length].upper()
                insertions.append({"anchor_ref_pos": anchor, "length": length, "seq": ins_seq})
                for base in ins_seq:
                    seq_positions.append((None, base))
            q_pos += length
        elif op in (OP_D, OP_N):
            ref_pos += length
        elif op == OP_S:
            q_pos += length
        elif op == OP_H:
            pass
        else:
            ref_pos += length
            q_pos += length

    return seq_positions, insertions


def inspect_and_phase_reads(bam, locus, vcf_variants, bam_contigs):
    chrom = _resolve_contig(locus["chrom"], bam_contigs)
    start_pos, end_pos = locus["start_pos"], locus["end_pos"]
    total_reads = 0
    allele_buckets = collections.defaultdict(list)

    if chrom is None:
        return 0, allele_buckets

    vcf_map = {v["pos"] - 1: v for v in vcf_variants}

    try:
        for rec in bam.fetch(chrom, start_pos, end_pos + 1):
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                continue
            if rec.reference_name != chrom or rec.reference_start is None or rec.reference_end is None:
                continue
            if rec.reference_start > start_pos or (rec.reference_end - 1) < end_pos:
                continue

            total_reads += 1
            seq_positions, insertions = scan_read_across_locus(rec, start_pos, end_pos)
            full_seq = "".join(base for _, base in seq_positions)

            read_snp_phases = []
            for ref_pos, base in seq_positions:
                if ref_pos is not None and ref_pos in vcf_map:
                    v_info = vcf_map[ref_pos]
                    if base == v_info["ref"]:
                        read_snp_phases.append(f"{v_info['pos']}:REF({base})")
                    elif base == v_info["alt"]:
                        read_snp_phases.append(f"{v_info['pos']}:ALT({base})")
                    else:
                        read_snp_phases.append(f"{v_info['pos']}:OTHER({base})")

            ins_tags = [f"INS@{ins['anchor_ref_pos'] + 1}:{ins['seq']}({ins['length']}bp)" for ins in insertions]
            phase_key = "_".join(read_snp_phases + ins_tags) if (read_snp_phases or ins_tags) else full_seq

            allele_buckets[phase_key].append({
                "sequence": full_seq,
                "size_bp": len(full_seq),
                "phases": read_snp_phases,
                "insertions": ins_tags,
                "has_insertion": len(insertions) > 0,
            })
    except Exception:
        return 0, allele_buckets

    return total_reads, allele_buckets


# --------------------------------------------------------------------------
# CSV row construction with structured columnar breakdown
# --------------------------------------------------------------------------

def build_csv_row(sample, vcf_status, total_reads, buckets, vcf_variants, locus, read_length):
    sorted_buckets = sorted(buckets.items(), key=lambda x: len(x[1]), reverse=True)
    vcf_genotypes = ";".join(f"{v['pos']}:{v['gt']}({v['ref']}>{v['alt']})" for v in vcf_variants)

    insertion_read_count = sum(1 for _, reads in buckets.items() for r in reads if r["has_insertion"])
    period_bp = locus["period_bp"]

    def _allele_fields(reads):
        n = len(reads)
        size_bp = reads[0]["size_bp"]
        units = round(size_bp / period_bp, 2) if period_bp else ""
        struct = decompose_allele_structure(reads[0]["sequence"], locus["motifs"])
        return n, size_bp, units, reads[0]["has_insertion"], reads[0]["sequence"], struct

    a1_reads, a1_size, a1_units, a1_ins, a1_seq, a1_struct = 0, "", "", "", "", {}
    a2_reads, a2_size, a2_units, a2_ins, a2_seq, a2_struct = 0, "", "", "", "", {}

    if sorted_buckets:
        _, reads1 = sorted_buckets[0]
        a1_reads, a1_size, a1_units, a1_ins, a1_seq, a1_struct = _allele_fields(reads1)

    if len(sorted_buckets) > 1:
        _, reads2 = sorted_buckets[1]
        a2_reads, a2_size, a2_units, a2_ins, a2_seq, a2_struct = _allele_fields(reads2)
    elif vcf_variants and all(_variant_is_hom_alt(v) for v in vcf_variants) and a1_reads > 0:
        a2_reads, a2_size, a2_units, a2_ins, a2_seq, a2_struct = a1_reads, a1_size, a1_units, a1_ins, a1_seq, a1_struct

    row = {
        "Sample": sample,
        "Locus": locus["id"],
        "Disease": locus["disease"],
        "Gene": locus["gene"],
        "Chrom": locus["chrom"],
        "Start0": locus["start0"],
        "End0": locus["end0"],
        "Total_Spanning_Reads": total_reads,
        "VCF_Genotypes_Phasing": vcf_genotypes if vcf_genotypes else "None",
        "Allele_1_Reads": a1_reads,
        "Allele_1_Size_bp": a1_size,
        "Allele_1_Units": a1_units,
        "Allele_1_Structured": a1_struct.get("Structured_Notation", ""),
        "Allele_1_Sequence": a1_seq,
        "Allele_2_Reads": a2_reads,
        "Allele_2_Size_bp": a2_size,
        "Allele_2_Units": a2_units,
        "Allele_2_Structured": a2_struct.get("Structured_Notation", ""),
        "Allele_2_Sequence": a2_seq,
    }
    # Dynamically inject structured block/interruption breakdown keys
    for k, v in a1_struct.items():
        if k != "Structured_Notation":
            row[f"Allele_1_{k}"] = v
    for k, v in a2_struct.items():
        if k != "Structured_Notation":
            row[f"Allele_2_{k}"] = v
            
    return row


def parse_manifest(manifest_path):
    entries = []
    with open(manifest_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            if len(parts) >= 2:
                entries.append((parts[0].strip(), parts[1].strip()))
            elif len(parts) == 1:
                bam_path = parts[0].strip()
                entries.append((os.path.splitext(os.path.basename(bam_path))[0], bam_path))
    return entries


def process_one_sample(task):
    sample, bam_path, loci, vcf_path, read_length = task
    rows = []
    bam, vcf = None, None
    try:
        bam_ok = os.path.exists(bam_path) and ensure_bam_index(bam_path)
        if bam_ok:
            bam = pysam.AlignmentFile(bam_path, "rb")
        bam_contigs = set(bam.references) if bam is not None else set()

        vcf_ok = bool(vcf_path) and os.path.exists(vcf_path) and ensure_vcf_index(vcf_path)
        if vcf_ok:
            vcf = pysam.VariantFile(vcf_path)
        vcf_contigs = set(vcf.header.contigs) if vcf is not None else set()

        for locus in loci:
            if not bam_ok:
                rows.append(build_csv_row(sample, "no_bam", 0, {}, [], locus, read_length))
                continue
            variants, vcf_status = load_vcf_phasing_data(vcf, locus, sample, vcf_contigs) if vcf_ok else ([], "no_vcf")
            total_reads, buckets = inspect_and_phase_reads(bam, locus, variants, bam_contigs)
            rows.append(build_csv_row(sample, vcf_status, total_reads, buckets, variants, locus, read_length))
    except Exception as e:
        log.error(f"Error on sample {sample}: {e}")
    finally:
        if bam: bam.close()
        if vcf: vcf.close()
    return rows


def run_pipeline(output_csv, panel_path, manifest_path, vcf_path, read_length, n_workers=None):
    loci = parse_locus_panel(panel_path)
    entries = parse_manifest(manifest_path)
    if vcf_path: ensure_vcf_index(vcf_path)

    n_workers = n_workers or min(os.cpu_count() or 1, 16)
    tasks = [(s, b, loci, vcf_path, read_length) for s, b in entries]

    csv_rows = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as executor:
        for rows in executor.map(process_one_sample, tasks):
            csv_rows.extend(rows)

    if csv_rows:
        fieldnames = list(csv_rows[0].keys())
        with open(output_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(csv_rows)
        log.info(f"Done! Results written to {output_csv}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", default="Pathogenic_Files.txt")
    parser.add_argument("--manifest", default="bams_list1.txt")
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", default="repeat_cohort_phased_alleles.csv")
    parser.add_argument("--read-length", type=int, default=150)
    args = parser.parse_args()
    run_pipeline(args.output, args.panel, args.manifest, args.vcf, args.read_length)