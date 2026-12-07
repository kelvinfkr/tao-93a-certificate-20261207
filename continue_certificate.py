"""Continue the pinned public 93a dual witness by moving r and the point mass."""

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre


PUBLIC_SHA256 = "fb28ecc94d9696f772de2388073b618a20739a158fb0a7872d085f7b0cda03f3"


def main(source, output, radius):
    public_bytes = source.read_bytes()
    if hashlib.sha256(public_bytes).hexdigest() != PUBLIC_SHA256:
        raise ValueError("unexpected public certificate")
    data = json.loads(public_bytes)
    old_radius = Fraction(data["r"])
    if radius <= old_radius:
        raise ValueError("continuation must increase the radius")
    data["r"] = str(radius)
    data["pm"] = [[str(Fraction(beta) + radius - old_radius), weight]
                  for beta, weight in data["pm"]]
    r = float(radius)
    unscaled_nodes, weights = roots_legendre(256)
    nodes = (unscaled_nodes + 1) * r / 2
    weights *= r
    pairs = np.array([[float(Fraction(x)) for x in row[:3]] for row in data["gauss"]])
    widths, centers, coefficients = pairs.T
    x = nodes[:, None]
    g = (np.exp(-np.pi * widths * (x - centers) ** 2) +
         np.exp(-np.pi * widths * (x + centers) ** 2) -
         2 / np.sqrt(widths) * np.exp(-np.pi * x ** 2 / widths) *
         np.cos(2 * np.pi * x * centers))
    v = g @ coefficients
    for beta, weight in data["pm"]:
        v += float(Fraction(weight)) * np.cos(2 * np.pi * float(Fraction(beta)) * nodes)

    kernel = np.cos(2 * np.pi * np.outer(nodes, nodes)) * weights
    density = np.linalg.solve(np.eye(len(nodes)) - kernel, 1 - v)
    weighted_density = density * weights
    poly = [((-1) ** k * (2 * np.pi) ** (2 * k) /
             math.factorial(2 * k) * np.dot(weighted_density, nodes ** (2 * k)))
            for k in range(len(data["psi"]))]
    data["psi"] = [str(Fraction(format(coefficient, ".17g"))) for coefficient in poly]
    data["continuation_from"] = {
        "upstream": "https://github.com/teorth/optimizationproblems/pull/576",
        "certificate_sha256": PUBLIC_SHA256,
    }
    output.write_text(json.dumps(data, indent=0) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("radius", type=Fraction)
    args = parser.parse_args()
    main(args.source, args.output, args.radius)
