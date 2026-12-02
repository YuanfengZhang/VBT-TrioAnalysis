"""Check native same-position pairing in both child record orders."""
import subprocess
import sys
from pathlib import Path


def check(binary: str, root: Path, reverse: bool) -> None:
    out = root / ('ca' if reverse else 'ac')
    out.mkdir(parents=True, exist_ok=True)
    ref = out / 'ref.fa'
    ref.write_text('>chr1\n' + 'T' * 100 + '\n')
    cmd = [binary, 'mendelian', '--autosome-only', '-ref', str(ref), '-outDir', str(out), '-no-call', 'explicit']
    for role, gts in [('mother', ('0|1', '0|0')), ('father', ('0|0', '1|0')), ('child', ('0|1', '1|0'))]:
        pairs = list(zip('AC', gts))
        if role == 'child' and reverse:
            pairs.reverse()
        rows = [(pos, 'G', '0/1') for pos in (10, 20, 30)] + [(50, alt, gt) for alt, gt in pairs]
        path = out / f'{role}.vcf'
        path.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n'
                        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                        f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{role}\n' +
                        ''.join(f'chr1\t{pos}\t.\tT\t{alt}\t60\tPASS\t.\tGT\t{gt}\n' for pos, alt, gt in rows))
        cmd.extend([f'-{role}', str(path)])
    subprocess.run(cmd, check=True)
    rows = [line.split('\t') for line in (out / 'out_trio.vcf').read_text().splitlines() if line.startswith('chr1\t50\t')]
    calls = sorted((r[4], r[7], *r[9:]) for r in rows)
    assert calls == [('A', 'MD=1', '0|1', '0/0', '0|1'), ('C', 'MD=1', '0/0', '1|0', '1|0')], calls


if __name__ == '__main__':
    for reverse in (False, True):
        check(sys.argv[1], Path(sys.argv[2]).resolve(), reverse)
