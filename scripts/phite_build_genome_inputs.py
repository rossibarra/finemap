"""Genome-wide PhiTE inputs from phite_prepare_inputs.py output.

The 10 replicates become 10 chromosomes (rep01..rep10). Writes to OUT_DIR:
  chrom_offsets.txt          chrom, offset, length (phite_combine_args.py layout)
  genome.vcf.gz              haploid VCF, one sample per haplotype (PhiTE expects
                             inbred/haploid calls); REF = ancestral A, ALT = T
  pos/all_snp.pos            every kept SNP: chrom, 1-based pos
  pos/syn.pos, pos/nonsyn.pos, pos/intergenic_all.pos, pos/intergenic_selected.pos
  class_counts.tsv

Usage: phite_build_genome_inputs.py PREP_DIR OUT_DIR
"""
import gzip
import sys
from pathlib import Path

import numpy as np

LENGTH = 10_000_000
CLASSES = {
    "all_snp": ("syn", "nonsyn", "intergenic_neutral", "intergenic_selected"),
    "syn": ("syn",),
    "nonsyn": ("nonsyn",),
    "intergenic_all": ("intergenic_neutral", "intergenic_selected"),
    "intergenic_selected": ("intergenic_selected",),
}


def main():
    prep, out = Path(sys.argv[1]), Path(sys.argv[2])
    (out / "pos").mkdir(parents=True, exist_ok=False)
    reps = sorted(p.name.split(".")[0] for p in (prep / "classes").glob("rep*.classes.tsv"))
    assert len(reps) == 10, reps
    with open(out / "chrom_offsets.txt", "w") as f:
        for k, rep in enumerate(reps):
            f.write(f"{rep}\t{k * (LENGTH + 1)}\t{LENGTH}\n")

    handles = {name: open(out / "pos" / f"{name}.pos", "w") for name in CLASSES}
    counts = {}
    for rep in reps:
        rows = np.loadtxt(prep / "classes" / f"{rep}.classes.tsv", dtype=str, skiprows=1, ndmin=2)
        for name, members in CLASSES.items():
            keep = rows[np.isin(rows[:, 2], members)]
            counts[(rep, name)] = len(keep)
            for chrom, pos, _ in keep:
                handles[name].write(f"{chrom}\t{pos}\n")
    for h in handles.values():
        h.close()
    with open(out / "class_counts.tsv", "w") as f:
        f.write("chrom\t" + "\t".join(CLASSES) + "\n")
        for rep in reps:
            f.write(rep + "\t" + "\t".join(str(counts[(rep, n)]) for n in CLASSES) + "\n")
        f.write("total\t" + "\t".join(str(sum(counts[(r, n)] for r in reps)) for n in CLASSES) + "\n")
    print(open(out / "class_counts.tsv").read(), flush=True)

    with gzip.open(out / "genome.vcf.gz", "wt", compresslevel=4) as fo:
        header_done = False
        for rep in reps:
            classes = np.loadtxt(prep / "classes" / f"{rep}.classes.tsv", dtype=str,
                                 skiprows=1, ndmin=2)
            n = 0
            with gzip.open(prep / "singer_input" / f"{rep}.vcf.gz", "rt") as fi:
                for line in fi:
                    if line.startswith("##"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if line.startswith("#CHROM"):
                        if not header_done:
                            n_hap = 2 * (len(fields) - 9)
                            fo.write("##fileformat=VCFv4.2\n")
                            for r in reps:
                                fo.write(f"##contig=<ID={r},length={LENGTH}>\n")
                            fo.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                            fo.write("\t".join(fields[:9]) + "\t"
                                     + "\t".join(f"hap{i}" for i in range(n_hap)) + "\n")
                            header_done = True
                        continue
                    assert fields[1] == classes[n, 1], (rep, fields[1], classes[n, 1])
                    n += 1
                    haps = "\t".join(gt.replace("|", "\t") for gt in fields[9:])
                    fo.write("\t".join(fields[:9]) + "\t" + haps + "\n")
            assert n == len(classes), (rep, n, len(classes))
    print("wrote", out / "genome.vcf.gz", flush=True)


if __name__ == "__main__":
    main()
