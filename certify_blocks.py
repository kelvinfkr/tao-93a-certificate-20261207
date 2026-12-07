"""Resumable Arb proof for a pinned positive sign-uncertainty certificate."""

import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
from math import factorial
from multiprocessing import Pool
import os
from pathlib import Path
import sys
import time

from flint import arb


SOURCE_SHA256 = "9280f8a8a7c170dc4818cc3f9338fbf4dc2d263e4d060a41921b6f91d725845b"
MARGIN = Fraction(1, 100_000)
RESIDUAL = Fraction(1, 100_000_000)
ELLIPSE = "11/10"
TAIL_Y = 1000
TAIL_DERIV = 8
TAIL_CELLS = 2048
BANDS = ((100, 320), (400, 620), (TAIL_Y, 1250))
DEPTH = 27


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def install(source, proof):
    if digest(source) != SOURCE_SHA256:
        raise ValueError("upstream interval checker bytes differ from the pinned source")
    global checker, certificate_path, certificates, radius
    spec = importlib.util.spec_from_file_location("pinned_checker", source)
    checker = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = checker
    spec.loader.exec_module(checker)
    certificate_path = proof
    certificates = {}
    radius = Fraction(json.loads(proof.read_text())["r"])


def cert(limit, degree):
    key = (limit, degree)
    if key not in certificates:
        certificates[key] = checker.Certificate(certificate_path, degree, ELLIPSE, limit)
    return certificates[key]


def partition(block):
    return (radius if block == 0 else Fraction(block), Fraction(block + 1))


def prove_block(block):
    lo, hi = partition(block)
    limit, degree = next(band for band in BANDS if hi <= band[0])
    checker.CERT = cert(limit, degree)
    a, b, passed, lower, evaluations, error = checker.task_W((lo, hi, MARGIN, DEPTH))
    if (a, b) != (lo, hi):
        raise ArithmeticError("wrong covered interval")
    return dict(block=block, lo=str(a), hi=str(b), passed=bool(passed),
                lower=lower, evals=evaluations, error=error)


def bound_tail_cell(i):
    c = cert(BANDS[0][0], BANDS[0][1])
    lo = radius * i / TAIL_CELLS
    hi = radius * (i + 1) / TAIL_CELLS
    interval = checker.ball(lo, hi)
    n = TAIL_DERIV
    derivative = factorial(n) * (c.psi_series(interval, n + 1)[n] -
                                 c.v_series(interval, n + 1)[n])
    mantissa, exponent = (abs(derivative) * checker.A(hi - lo)).upper().man_exp()
    return Fraction(int(mantissa)) * Fraction(2) ** int(exponent)


def prove_global(pool):
    c = cert(BANDS[0][0], BANDS[0][1])
    r, pi = c.r, c.pi
    a = checker.A
    kappa = (2 * r * r + (4 * pi * r * r).si() / (2 * pi)).sqrt()
    rho = checker.rho_power_series_bound(c, Kmax=60)
    y = a(TAIL_Y)
    gaussian_tail = arb(0)
    for width, center, weight, *_ in c.gauss:
        gaussian_tail += abs(weight) * (
            (-pi * width * (y - center) ** 2).exp() +
            (-pi * width * (y + center) ** 2).exp() +
            2 * width.rsqrt() * (-pi * y * y / width).exp()
        )

    order = TAIL_DERIV
    poly = c.psi_series(r, order)
    vector = c.v_series(r, order)
    deriv = [arb(1) + poly[0] - vector[0]]
    fact = 1
    for k in range(1, order):
        fact *= k
        deriv.append((poly[k] - vector[k]) * fact)
    integral = sum((a(x) for x in pool.imap_unordered(
        bound_tail_cell, range(TAIL_CELLS), chunksize=16)), arb(0))
    omega = 2 * pi * y
    integrand_tail = 2 * (sum((abs(v) / omega ** (k + 1) for k, v in enumerate(deriv)), arb(0)) +
                          integral / omega ** order)
    tail = 1 - a(c.pm_sum) - gaussian_tail - integrand_tail
    if not kappa < 1:
        raise ArithmeticError(f"operator contraction failed: {kappa}")
    rhs = 2 * r * a(RESIDUAL) / (1 - kappa)
    passed = bool(rho < a(RESIDUAL) and rhs < a(MARGIN) and tail > a(MARGIN))
    return dict(passed=passed, kappa=str(kappa.upper()), rho=str(rho.upper()),
                rhs=str(rhs.upper()), tail=str(tail.lower()), tail_cells=TAIL_CELLS)


def write(path, data):
    temporary = path.with_suffix(f".{os.getpid()}.tmp")
    temporary.write_text(json.dumps(data, sort_keys=True) + "\n")
    temporary.replace(path)


def completed(path, binding, block):
    if not path.exists():
        return None
    data = json.loads(path.read_text())
    if data["binding"] != binding or data["passed"] is not True:
        raise ValueError(f"incorrect proof receipt {path}")
    if block is not None and (data["block"] != block or
            (Fraction(data["lo"]), Fraction(data["hi"])) != partition(block)):
        raise ValueError(f"incorrect partition receipt {path}")
    return data


def main(args):
    install(args.source, args.proof)
    binding = dict(checker=digest(args.source), certificate=digest(args.proof),
                   runner=digest(Path(__file__)))
    args.output.mkdir(parents=True, exist_ok=True)
    marker = args.output / "global.json"
    if args.combine:
        global_result = completed(marker, binding, None)
        rows = [completed(args.output / f"{b:04}.json", binding, b) for b in range(TAIL_Y)]
        if global_result is None or any(row is None for row in rows):
            raise SystemExit("incomplete exact partition")
        receipt = dict(passed=True, radius=str(radius), squared=str(radius ** 2),
                       blocks=len(rows), evals=sum(row["evals"] for row in rows),
                       global_proof=global_result, binding=binding)
        write(args.output / "summary.json", receipt)
        print(json.dumps(receipt), flush=True)
        return
    if not 0 <= args.start <= args.end <= TAIL_Y or args.workers < 1:
        raise ValueError("invalid block or worker range")
    pending = [block for block in range(args.start, args.end)
               if completed(args.output / f"{block:04}.json", binding, block) is None]
    start = time.monotonic()
    print(f"blocks={args.start}:{args.end} pending={len(pending)} workers={args.workers}", flush=True)
    with Pool(args.workers, initializer=install, initargs=(args.source, args.proof)) as pool:
        if args.global_proof and completed(marker, binding, None) is None:
            info = prove_global(pool)
            print(json.dumps(info), flush=True)
            if not info["passed"]:
                raise ArithmeticError("global proof did not pass")
            write(marker, dict(info, binding=binding))
        for count, row in enumerate(pool.imap_unordered(prove_block, pending), 1):
            block = row["block"]
            if not row["passed"]:
                print(json.dumps(row), flush=True)
                raise ArithmeticError(f"box {block} failed")
            write(args.output / f"{block:04}.json", dict(row, binding=binding))
            if count % 10 == 0 or count == len(pending):
                print(f"done={count}/{len(pending)} elapsed={time.monotonic() - start:.1f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("proof", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--end", type=int, default=TAIL_Y)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--global-proof", action="store_true")
    parser.add_argument("--combine", action="store_true")
    main(parser.parse_args())
