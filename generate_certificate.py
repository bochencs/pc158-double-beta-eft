"""Enclose a rank-one secular root and an even lattice convolution."""

if not __debug__:
    raise SystemExit("Run without -O or -OO; optimized execution is disabled.")

import argparse
from decimal import Decimal
import json
from pathlib import Path
import sys

from mpmath import iv, mp
import numpy as np


iv.dps = 50
mp.dps = 75
CUTS = (24, 31, 48, 64)
LIMIT = max(CUTS)
PERIOD = 4 * LIMIT + 1
HBARC = iv.mpf("197.3269804")
MASS = 1055 / HBARC
STEP_SQ = (iv.pi / 2)**2
RATE = (STEP_SQ / 2500)**2
TARGET = 64 / iv.mpf("0.3666")
SCALE = HBARC**4 / 10**6
LONG = SCALE * (1 + 3 * iv.mpf("1.27")**2) / (4**6 * STEP_SQ)
CONTACT = SCALE * iv.mpf("2.40") * (MASS / (4 * iv.pi))**2


def lower(value):
    return np.nextafter(value, -np.inf)


def upper(value):
    return np.nextafter(value, np.inf)


def endpoints(value):
    return lower(float(value.a)), upper(float(value.b))


def tree_sum(values, direction):
    layer = values.ravel()
    while len(layer) > 1:
        pairs = len(layer) // 2
        sums = direction(layer[:2 * pairs].reshape(pairs, 2).sum(axis=1))
        layer = sums if len(layer) % 2 == 0 else np.append(sums, layer[-1])
    return float(layer[0])


def weighted(counts, low, high):
    return iv.mpf([tree_sum(lower(counts * low), lower), tree_sum(upper(counts * high), upper)])


def tail(rate):
    start = LIMIT + 1
    outer = 2 * iv.exp(-rate * start**4) / (1 - iv.exp(-4 * rate * start**3))
    inner = 1 + 2 * sum(iv.exp(-rate * index**4) for index in range(1, start))
    return (3 * outer * (inner + outer)**2).b


def radial_data():
    shells = np.empty((3, 2, 3 * LIMIT**2 + 1))
    shells[:, :, 0] = [[0, 0], [1, 1], [1, 1]]
    for index in range(1, shells.shape[-1]):
        squared = STEP_SQ * index
        energy = iv.sqrt(MASS**2 + squared)
        ratio = MASS / energy
        shells[:, :, index] = [endpoints(2 * squared / (energy + MASS)), endpoints(ratio),
                               endpoints(ratio * iv.exp(-RATE * index**2))]
    return shells


def multiplicities(cut):
    line = np.bincount(np.arange(-cut, cut + 1)**2)
    return np.convolve(np.convolve(line, line), line).astype(np.float64)


def grid(cut):
    squares = np.arange(cut + 1)**2
    return np.add.outer(np.add.outer(squares, squares), squares)


def outside_min(binding):
    squared = STEP_SQ * (LIMIT + 1)**2
    return (2 * squared / (iv.sqrt(MASS**2 + squared) + MASS) + binding).a


def denominators(kinetic, binding):
    low, high = endpoints(binding)
    return lower(kinetic[0] + low), upper(kinetic[1] + high)


def binding_pair(data, counts, remainder):
    kinetic, _, form = data
    square_low = np.maximum(0, lower(form[0]**2))
    square_high = upper(form[1]**2)

    def secular(tick):
        binding = iv.mpf(str(Decimal(tick).scaleb(-14))) / HBARC
        low, high = denominators(kinetic, binding)
        result = weighted(counts, lower(square_low / high), upper(square_high / low))
        if remainder is not None:
            limit = endpoints(result.b + remainder / outside_min(binding))[1]
            result = iv.mpf([result.a, float(limit)])
        return result

    pair = []
    for positive in (True, False):
        left, right = 10**14, 40 * 10**14
        while left + 1 < right:
            trial = (left + right) // 2
            value = secular(trial)
            move_left = value > TARGET if positive else not value < TARGET
            if move_left:
                left = trial
            else:
                right = trial
        pair.append(left if positive else right)
    if not (secular(pair[0]) > TARGET and secular(pair[1]) < TARGET):
        raise ArithmeticError("uncertified secular bracket")
    return [format(Decimal(tick).scaleb(-14), "f") for tick in pair]


def cosine_table():
    coefficients = []
    for residue in range(PERIOD):
        exact = 2 * iv.cos(2 * iv.pi * residue / PERIOD)
        rounded = float(exact.mid)
        if not (abs(rounded) <= 2 and abs(exact - rounded) < iv.mpf(2**-50)):
            raise ArithmeticError("cosine accuracy")
        coefficients.append(rounded)
    indices = np.arange(PERIOD // 2 + 1)
    table = np.take(coefficients, np.outer(indices, indices) % PERIOD)
    table[:, 0] = 1
    return table


def transform(octant, table):
    radius = 0.0
    for axis in range(3):
        rows = np.moveaxis(octant, axis, 0)
        size = len(rows)
        local = upper(upper(upper(np.max(np.abs(rows)) * size) * 2**-43) + 2**-990)
        radius = upper(upper(radius * PERIOD) + local)
        output = np.zeros((len(table), *rows.shape[1:]))
        product = np.empty_like(output)
        for index in range(size):
            np.multiply(table[:, index, None, None], rows[index], out=product)
            output += product
        octant = np.moveaxis(output, 0, axis)
    return octant, radius


def kernel(table):
    squared = grid(PERIOD // 2)
    values = np.divide(1.0, squared, out=np.zeros_like(squared, dtype=float), where=squared > 0)
    spectrum, radius = transform(values, table)
    uniform = upper(radius + PERIOD**3 * 2**-52)
    shell_bound = 26 * (PERIOD // 2)
    refined = shell_bound * 2**-40
    return spectrum, uniform, refined


def spectral_sum(spectrum, radius, kernel_values, kernel_error):
    minimum = np.maximum(0, lower(np.maximum(0, lower(np.abs(spectrum) - radius))**2))
    maximum = upper(upper(np.abs(spectrum) + radius)**2)
    totals = []
    for side, direction in ((-1, lower), (1, upper)):
        factor = direction(kernel_values + side * kernel_error)
        product = direction(factor * np.where(side * factor > 0, maximum, minimum))
        for axis in range(3):
            np.moveaxis(product, axis, 0)[1:] *= 2
        totals.append(max(0.0, float(direction(tree_sum(product, direction) / PERIOD**3))))
    return iv.mpf(totals)


def matrix(data, counts, pair, cut, table, tensor, tails=None):
    kinetic, ratio, form = data
    binding = iv.mpf(pair) / HBARC
    low, high = denominators(kinetic, binding)
    profile_min, profile_max = lower(form[0] / high), upper(form[1] / low)
    norm = weighted(counts, np.maximum(0, lower(profile_min**2)), upper(profile_max**2))
    minimum, maximum = lower(ratio[0] * profile_min), upper(ratio[1] * profile_max)
    inside = iv.mpf(tree_sum(upper(maximum * counts), upper))
    uncertainty = tree_sum(upper(upper(maximum - minimum) * counts), upper)
    spectrum, radius = transform(minimum[grid(cut)], table)
    radii = (upper(radius + uncertainty), upper(float(inside) * 2**-41 + uncertainty))
    results = []
    for index, error in enumerate(radii):
        quadratic = spectral_sum(spectrum, error, tensor[0], tensor[index + 1])
        normalization = norm
        if tails is not None:
            denominator = outside_min(binding)
            attenuation = (1 if not index else MASS**2 / (MASS**2 + STEP_SQ * (LIMIT + 1)**2))
            outside = (tails[0] * attenuation / denominator).b
            normalization += iv.mpf([0, (tails[1] * attenuation / denominator**2).b])
            quadratic += iv.mpf([0, (outside * (2 * inside + outside)).b])
        results.append((LONG * quadratic - CONTACT) / normalization)
    if not (results[0].a <= results[1].a and results[1].b <= results[0].b):
        raise ArithmeticError("inconsistent error envelopes")
    return results


def outward(interval, places):
    scaled = interval * 10**places
    ticks = (int(mp.floor(mp.mpf(scaled.a))), int(mp.ceil(mp.mpf(scaled.b))))
    return [format(Decimal(tick).scaleb(-places), "f") for tick in ticks]


def certificate():
    if (sys.float_info.radix, sys.float_info.mant_dig, sys.float_info.rounds) != (2, 53, 1):
        raise RuntimeError("requires binary64 round-to-nearest")
    shells = radial_data()
    tails = (tail(RATE), tail(2 * RATE))
    table = cosine_table()
    tensor = kernel(table)
    brackets = {}
    for key in (*map(str, CUTS), "infinite"):
        infinite = key == "infinite"
        cut = LIMIT if infinite else int(key)
        counts = multiplicities(cut)
        data = shells[:, :, :len(counts)]
        pair = binding_pair(data, counts, tails[1] if infinite else None)
        brackets[key] = pair
        envelope, refined = matrix(data, counts, pair, cut, table, tensor, tails if infinite else None)
        print(key, "uniform:", outward(envelope, 14), "weighted:", outward(refined, 14))
        if cut == 31 and not (envelope > iv.mpf("4.05") and envelope < iv.mpf("4.15")):
            raise ArithmeticError("reference rounding mismatch")
    return {"binding_brackets_mev": brackets, "matrix_interval_million_mev5": outward(envelope, 14)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path(__file__).with_name("submission"))
    args = parser.parse_args()
    data = certificate()
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "convergence.json").write_bytes((json.dumps(data, indent=2) + "\n").encode("ascii"))


if __name__ == "__main__":
    main()
