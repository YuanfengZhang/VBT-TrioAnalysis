"""A replay result overlapping a blocked call is not an eligibility barrier."""
from pathlib import Path
import subprocess
import sys

binary, work = sys.argv[1:]
root = Path(work).resolve()
root.mkdir(parents=True, exist_ok=True)
for chrom in ('X', 'Y'):
    for label, interval in [('PAR', '0\t100'), ('nonPAR', '100\t1000')]:
        (root / f'chr{chrom}_{label}.bed').write_text(f'chr{chrom}\t{interval}\n')
ref = root / 'ref.fa'
ref.write_text('>chrX\n' + 'A' * 1000 + '\n')
cmd = [binary, 'mendelian', '--child-sex', 'male', '--par-dir', str(root), '-ref', str(ref), '-outDir', str(root), '-out-prefix', 'test']
for role, rows in [('mother', [(301, 'A', 'C', '0/1'), (303, 'A', 'G', '1')]), ('father', [(301, 'AAA', 'A', '1')]), ('child', [(301, 'A', 'C', '1')])]:
    path = root / f'{role}.vcf'
    path.write_text('##fileformat=VCFv4.2\n##contig=<ID=chrX,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n' + f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{role}\n' + ''.join(f'chrX\t{pos}\t.\t{r}\t{a}\t60\tPASS\t.\tGT\t{gt}\n' for pos, r, a, gt in rows))
    cmd.extend([f'-{role}', str(path)])
subprocess.run(cmd, check=True)
line, = [x for x in (root / 'test_father_xy.vcf').read_text().splitlines() if not x.startswith('#')]
assert 'XY_REASON=unexpected_ploidy' in line and 'XY_STATUS=not_evaluable' in line, line
