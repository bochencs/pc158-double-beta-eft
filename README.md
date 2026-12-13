# PC-000158 · Removing the momentum-cube cutoff

For the frozen two-nucleon benchmark at box length 4 fm, the accepted
infinite-basis interval is **[4.11362397507006, 4.11363749901726]** in
units of $10^6\,\mathrm{MeV}^5$. Its width, **0.00001352394720**, is
about 7,394 times smaller than the 0.1 reporting unit in the record.
The box length, regulator and couplings have not been extrapolated.

`submission/convergence.json` is the complete submission. `check_output.txt`
is the official one-line JSON response, including both matrix components
and the four errors relative to the infinite basis. `Proof.md` derives the
construction and a second, tighter internal bound. `log.md` records the tests.

## Method and sources

The generator combines rank-one secular bracketing, interval cosine
convolution and analytic cube-tail bounds. Frozen task PC-000158 defines
the model in `tests/verifier/statement.md` and the comparison unit in
`tests/verifier/records.json`. That unit is the last displayed decimal
place of the 300 MeV, 4 fm ground-state entry in Yang & Zhao,
[arXiv:2407.19695v3](https://arxiv.org/pdf/2407.19695v3), Tables I–II.

## Reproduce

Run from this directory. Tested with CPython 3.13.13, mpmath 1.3.0 and
NumPy 2.5.5, binary64 round-to-nearest. The generator needs neither the
checker nor a pre-existing submission. Use a 64-bit process with room for
several arrays of shape `129 × 129 × 129`. Set `PYTHON` and `CHECKER` if
the local task tree is elsewhere; keep `records.json` next to `check.py`.

```sh
set -eu
py=${PYTHON:-../../.venv/bin/python}
checker=${CHECKER:-../../hf_pc_tasks/tasks/PC-000158/tests/verifier/check.py}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
"$py" -B generate_certificate.py --out "$work/submission"
cmp submission/convergence.json "$work/submission/convergence.json"
"$py" -B "$checker" "$work/submission" > "$work/verdict"
cmp check_output.txt "$work/verdict"
cat "$work/verdict"
```

Omit `--out` to rebuild the package submission in place. Use normal
interpreter mode; the generator refuses `-O` and `-OO`.
