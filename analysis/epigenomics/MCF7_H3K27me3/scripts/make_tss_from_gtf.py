import re
import sys

# Usage:
#   python make_tss_from_gtf.py <GTF> <contigs_txt> <out_gene_table_tsv> <out_tss_bed>

gtf, contig_file, out_gene, out_tss = sys.argv[1:5]

contigs = set()
with open(contig_file) as f:
    for line in f:
        line = line.strip()
        if line:
            contigs.add(line)

# Parse GTF genes -> write gene_table + tss.bed
seen = set()

with open(out_gene, "w") as og, open(out_tss, "w") as ot:
    og.write("chr\tgene_start\tgene_end\tstrand\tgene_id\tgene_name\ttss\n")

    with open(gtf) as fg:
        for line in fg:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, src, feat, start, end, score, strand, frame, attrs = parts
            if feat != "gene":
                continue
            if chrom not in contigs:
                continue

            gid = None
            gname = None
            for m in re.finditer(r'(\S+)\s+"([^"]+)"', attrs):
                k, v = m.group(1), m.group(2)
                if k == "gene_id":
                    gid = v
                elif k == "gene_name":
                    gname = v

            if gid is None:
                continue
            if gname is None:
                gname = gid

            start_i = int(start)
            end_i = int(end)
            tss = start_i if strand == "+" else end_i

            key = (chrom, strand, gid, tss)
            if key in seen:
                continue
            seen.add(key)

            og.write(f"{chrom}\t{start_i}\t{end_i}\t{strand}\t{gid}\t{gname}\t{tss}\n")

            start0 = max(tss - 1, 0)
            end0 = tss
            # BED6: chr start end gene_id gene_name strand
            ot.write(f"{chrom}\t{start0}\t{end0}\t{gid}\t{gname}\t{strand}\n")
