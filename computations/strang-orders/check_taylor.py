"""Compare convolution with the original triple sum, then verify order nine."""
import json
from pathlib import Path
import sympy as sp
from taylor_series import strang_error_series, verify_order

B = sp.Matrix([[1, 2], [3, 4]])
C = sp.Matrix([[0, -1], [2, 1]])
errors = strang_error_series(B, C, 6)
for m in range(7):
    original = sum((B**i * C**j * B**(m-i-j) /
                    (2**(m-j) * sp.factorial(i) * sp.factorial(j) * sp.factorial(m-i-j))
                    for i in range(m+1) for j in range(m-i+1)), sp.zeros(2))
    original -= (B+C)**m / sp.factorial(m)
    assert errors[m] == original
print('All coefficients through degree six match the triple sum exactly.')
root = Path(__file__).resolve().parent
witness = json.loads((root/'solver_checked_witness.json').read_text())
coefficient = verify_order(sp.Matrix(witness['B']), sp.Matrix(witness['C']), 9)
print('Full seven-state Markov witness: degrees zero to eight vanish, degree nine is nonzero.')
(root/'taylor_checked_coefficient9.json').write_text(json.dumps(
    [[str(x) for x in row] for row in coefficient.tolist()], indent=2)+'\n')
