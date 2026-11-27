from pathlib import Path
import sys

p = Path(sys.argv[1]) / "Code/GraphMol/MolStandardize/Tautomer.cpp"
s = p.read_text()
changes = {
    '"[#6]1(~[#6]~[#6]~[#6](~[#6]~[#6]~1)~[N,S,O])~[N,S,O]"':
        '"[#6]1(~[#6]~[#6]~[#6](~[#6]~[#6]~1)~[#7,#16,#8])~[#7,#16,#8]"',
    '"[C]~[!#1;!#6]"': '"[#6]~[!#1;!#6]"',
    '"[C](~[!#1;!#6])~[!#1;!#6]"': '"[#6](~[!#1;!#6])~[!#1;!#6]"',
    '"[c]~[N]"': '"[#6]~[#7]"',
    '"[#7]~[#6](~[N])~[#7]"': '"[#7]~[#6](~[#7])~[#7]"',
}
for old, new in changes.items():
    if s.count(old) != 1:
        raise RuntimeError(f"Expected exactly one occurrence: {old}")
    s = s.replace(old, new)
old = '  //   - connectivitySmarts: bond-order-agnostic pattern for pre-screening'
new = ('  //   - connectivitySmarts: bond-order- and aromaticity-agnostic pattern\n'
       '  //     for pre-screening')
if s.count(old) != 1:
    raise RuntimeError('Expected exactly one connectivity comment')
s = s.replace(old, new)
p.write_text(s)
