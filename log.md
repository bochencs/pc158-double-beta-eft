# Verification log · PC-000158

2026-12-13 · CPython 3.13.13, mpmath 1.3.0, NumPy 2.5.5. The generator
uses the stated model directly; the external verifier was run as a
separate process. Its SHA-256 was unchanged before and after the runs.

| Artifact | SHA-256 |
|---|---|
| Official `check.py` | `3c18da4112ca679e6fb97c75fbbb2b0fb1aaa6dcdb204cd3297909dcdf8b06f3` |
| Official `records.json` | `14394cfe0bd0629677b14a516f6bfeffc707e13feea4e7b5914160631ead7666` |
| `submission/convergence.json` | `676d575b4065492e360cc5d33fde302845896709469975a00a2752ed417ac0ea` |
| `check_output.txt` | `38054e9bbd7f52694dfb464e8aadf20b670b3a3c956c4c2598f213453b8147c0` |

1. Tightened the two strict secular tests independently on the allowed
   grid. The two $N=64$ calculations have different upper binding bounds.
2. For a separate transform check at $N=2$ and prescribed $H_c b=16.9$
   MeV, direct 75-digit summation of all 15,500 distinct ordered pairs
   gave 1.45165550230320634. Both spectral intervals contained it.
   This auxiliary calculation uses prescribed binding energy.
3. Ran the official CLI on the submitted directory: valid A/L3, record
   improvement, objective `1.35239472e-05`. Raw stdout is retained.
4. Regenerated from a temporary working directory with `PYTHONHASHSEED`
   1 and 443, removing the generated file between runs. Each submission
   and each fresh checker stdout matched the archived bytes. `-O` and
   `-OO` both exited 1 before creating the output directory.

## Commands

Run from the package directory. All generated files go to temporary storage.

```sh
set -eu
py=${PYTHON:-../../.venv/bin/python}
checker=${CHECKER:-../../hf_pc_tasks/tasks/PC-000158/tests/verifier/check.py}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for seed in 1 443; do
    export PYTHONHASHSEED=$seed
    "$py" -B generate_certificate.py --out "$work/$seed"
    cmp submission/convergence.json "$work/$seed/convergence.json"
    "$py" -B "$checker" "$work/$seed" > "$work/verdict"
    cmp check_output.txt "$work/verdict"
done
for mode in -O -OO; do
    exit_code=0
    "$py" -B "$mode" generate_certificate.py --out "$work/$mode" || exit_code=$?
    test "$exit_code" -eq 1
    test ! -e "$work/$mode"
done
```

For the direct-sum check, compare the 75-digit result with both spectral
enclosures at the same prescribed binding energy:

```sh
"${PYTHON:-../../.venv/bin/python}" -B - <<'PY'
from itertools import product
import generate_certificate as gen
from mpmath import mp

cut = 2
hbarc = mp.mpf("197.3269804")
mass = 1055 / hbarc
binding = mp.mpf("16.9") / hbarc
step_sq = (mp.pi / 2)**2
profile, weights = {}, {}
for point in product(range(-cut, cut + 1), repeat=3):
    squared = step_sq * sum(coord**2 for coord in point)
    energy = mp.sqrt(mass**2 + squared)
    form = mass / energy * mp.exp(-(squared / 2500)**2)
    profile[point] = form / (2 * (energy - mass) + binding)
    weights[point] = mass / energy * profile[point]
quadratic = mp.fsum(
    weights[left] * weights[right] / sum((first - second)**2 for first, second in zip(left, right))
    for left in weights for right in weights if left != right
)
long_range = (1 + 3 * mp.mpf("1.27")**2) * quadratic / (4**6 * step_sq)
contact = mp.mpf("2.40") * (mass / (4 * mp.pi))**2
direct = hbarc**4 * (long_range - contact) / (10**6 * mp.fsum(val**2 for val in profile.values()))
print(mp.nstr(direct, 36))
counts = gen.multiplicities(cut)
shells = gen.radial_data()[:, :, :len(counts)]
table = gen.cosine_table()
for bound in gen.matrix(shells, counts, ["16.9", "16.9"], cut, table, gen.kernel(table)):
    assert mp.mpf(bound.a) <= direct <= mp.mpf(bound.b)
PY
```

## Negative controls

Only temporary submission copies were changed. Each returned `valid:false`,
`milestone:L0`, `improves_record:false`.

| Single change | Reason for rejection |
|---|---|
| Infinite binding pair → `["16.9341", "16.9342"]` | Ground state not bracketed |
| Total lower endpoint → `4.11362397507007` | Independent enclosure not contained |
| Total upper endpoint → `4.11363749901725` | Independent enclosure not contained |

For these fixed bindings, both inward one-tick endpoint changes fail.
