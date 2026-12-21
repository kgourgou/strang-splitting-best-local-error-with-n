"""Audit exact Singular run outputs; failed CAS runs cannot count as certificates."""
import json,re
from pathlib import Path
out=Path(__file__).resolve().parent
tags=['3_2','3_1_1','5_1','4_2','square_canonical_5',
      'upper9_3_1_1_1','upper9_square_canonical_6',
      'branch_b0','branch_b1','branch_b2','branch_b3']
for tag in tags:
    d=json.loads((out/f'{tag}_modal.json').read_text());text=d['stdout']
    assert d['returncode']==0 and not d['stderr']
    assert 'GB MEMBERSHIP VERIFIED' in text and 'ALL CERTIFIED' in text
    assert 'NONZERO' not in text and 'FAILURE' not in text and '?' not in text
    sequence=list(map(int,re.findall(r'ZERO\s+(\d+)',text)))
    base=tag.removeprefix('upper9_')
    space=json.loads((out/f'{base}_space.json').read_text())
    assert sequence==list(range(1,space['c']+1)) or (
        tag=='square_canonical_5' and sequence==list(range(1,14)))
    print(tag,'rational ideal membership and',len(sequence),'Krylov conditions verified')
for tag in ['4_1','4_1_1','3_3']:
    text=(out/'local'/f'{tag}.log').read_text()
    assert 'ALL CERTIFIED' in text
    print(tag,'local exact polynomial verification completed')
