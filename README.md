# Upper and lower bounds on the local order of the Strang splitting without going down to a trivial splitting. 

This is my first trial of doing slightly more serious math with LLMs. 

I had GPT-6-Astra produce a first draft and validate parts of it with lean. Then I had Fable 5.2 recheck, simplify, and write the final LaTeX. 

To learn more about the problem, see [here](https://kosti.bearblog.dev/gpt-6-explores-the-strang-splitting/).

The following sections were written by GPT-6.3 Astra.

## How were the small cases established?

The [November note](strang_order_note.pdf) gives general bounds. The files below
document the separate symbolic calculations behind the small cases reported
in September. Here the local order is the power of the first nonzero term
in the one-step error. Exact splittings are excluded.

| States | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| Maximum finite local order | 3 | 3 | 5 | 5 | 7 | 9 |

An explicit pair gives a lower bound. For the upper bound, the calculations
reduce to nilpotent Jordan forms and check whether cancelling the next
possible error term forces exactness. Start with the case analyses for
[five states](certificates/n5/RESULT.md) and
[six and seven states](certificates/n6-n7/RESULT.md).
The [Python search code](computations/strang-orders/README.md) includes
fresh computations for 3–5 states. Its default lookup through 7 just reads
the table. An incomplete search gives no proof of impossibility.

### Check the saved calculations

From the repository root with Python 3.11 or later and uv, run

```sh
(
  set -e
  cd certificates/n5
  uv run --with sympy==1.14.0 verify_certificates.py
  uv run --with sympy==1.14.0 verify_lower.py
  cd ../n6-n7
  uv run --with sympy==1.14.0 verify_examples.py
  uv run --with sympy==1.14.0 verify_spaces.py
  python3 verify_results.py
)
```

The five-state scripts check polynomial identities and the witness.
For six and seven states the scripts check the examples and linear spaces,
then inspect saved computer algebra outputs for successful completion and
coverage. That last step does not rerun the Gröbner basis computations.
See [the reproduction notes](certificates/n6-n7/RESULT.md) for regeneration
instructions. The optional Modal jobs require an account and may incur costs.

### What Lean covers

The [Lean project](lean/README.md) covers finite-matrix foundations,
including commuting exactness, the cubic defect and a two-dimensional
example. The general bounds and the symbolic case analyses above remain
outside the formalisation. See the [original audit output](lean/verification.txt).
