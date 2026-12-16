import sys, subprocess

def hapblock_n50(hapblock):
    """Phase block N50 from the HapCUT2 hapblock alone, same definition as
    calculate_haplotype_statistics_CWX.py --indels: block span = last - first
    phased variant position; needs no truth VCF."""
    spans = []
    first = last = -1
    for line in open(hapblock):
        if line.startswith('BLOCK'):
            if first != -1: spans.append(last - first)
            first = last = -1
            continue
        el = line.split('\t')
        if len(el) < 5 or el[1] == '-': continue
        pos = int(el[4])
        if first == -1: first = pos
        last = pos
    if first != -1: spans.append(last - first)

    spans.sort(reverse=True)
    total, half = 0, sum(spans) / 2.0
    for span in spans:
        total += span
        if total > half: return span
    return 0

prefix, fai = sys.argv[1:]
vcf = prefix + ".phased.vcf.gz"
cmd = f"""
bcftools view -f PASS -v snps -i 'GT="0/1" || GT="1|0" || GT="0|1"' {vcf} |grep -v \# |wc -l
bcftools view -f PASS -v snps -i 'GT="1|0" || GT="0|1"' {vcf} |grep -v \# |wc -l
bcftools view -f PASS -v indels -i 'GT="0/1" || GT="1|0" || GT="0|1"' {vcf} |grep -v \# |wc -l
bcftools view -f PASS -v indels -i 'GT="1|0" || GT="0|1"' {vcf} |grep -v \# |wc -l
grep BLOCK {prefix}.hapblock |wc -l
"""

process = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

stdout, stderr = process.communicate()

if process.returncode != 0:
    print(f"Error running command:\n{stderr.decode().strip()}")
else:
    # Get the number of heterozygous SNPs from the command output
    counts = stdout.decode().split()
    # 5th column is the block N50 (was read from the CWX output in hapcut_stat.txt,
    # which is only produced for samples with a truth VCF)
    counts.insert(4, str(hapblock_n50(prefix + ".hapblock")))
    print("\t".join(counts))







sys.exit()

hetsnp = int(hetsnp)
gsize = int(float(gsize))

f = open(fstat)
for line in f:
    line = line.rstrip()
    if "switch rate" in line:
        switch = line.split()[-1]
    if "phased count" in line:
        phasedcnt = line.split()[-1]
    if line.startswith("N50"):
        n50 = line.split()[-1]
f.close()

hetsnpphased = str(int(phasedcnt)/hetsnp)

spans = 0
f = open(fhb)
for line in f:
    if not line.startswith("BLOCK"):
        continue
    span = line.split()[8]
    spans += int(span)
f.close()

genomephased = spans/gsize

print("\t".join(["Sample","Combined PCR-free + stLFR"]))
print("\t".join(["Phased block N50 (Mb)",n50]))
print("\t".join(["Number of phased blocks",fb]))
print("\t".join(["Switch error rate",switch]))
print("\t".join(["% genome phased",str(genomephased)]))
print("\t".join(["% heterozygous SNPs phased",hetsnpphased]))
