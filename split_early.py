"""Finish slow early 93a blocks with durable fractional subintervals."""

import argparse
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
import time

import certify_blocks as base


PARTS = 128
DEGREE = 256
ELLIPSE = "5/4"


def interval(block, sub):
    lo, hi = base.partition(block)
    step = (hi - lo) / PARTS
    return lo + sub * step, lo + (sub + 1) * step


def init(source, proof):
    base.install(source, proof)
    base.checker.CERT = base.checker.Certificate(proof, DEGREE, ELLIPSE, 80)


def prove(unit):
    block, sub = unit
    lo, hi = interval(block, sub)
    a, b, passed, lower, evaluations, error = base.checker.task_W(
        (lo, hi, base.MARGIN, base.DEPTH))
    if not passed or (a, b) != (lo, hi):
        raise ArithmeticError(f"box {block}/{sub} failed with {error}")
    return dict(block=block, sub=sub, lo=str(lo), hi=str(hi), passed=True,
                lower=lower, evals=evaluations)


def main(args):
    init(args.source, args.proof)
    original_binding = dict(checker=base.digest(args.source), certificate=base.digest(args.proof),
                            runner=base.digest(Path(base.__file__)))
    binding = dict(original_binding, split_runner=base.digest(Path(__file__)))
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    units = sorted(set(args.blocks))
    if not units or not all(0 <= k < 8 for k in units):
        raise SystemExit("expected early original blocks")
    early = output / "early-split"
    early.mkdir(exist_ok=True)
    from json import loads

    def read(block, sub):
        path = early / f"{block:04}-{sub:03}.json"
        if not path.exists():
            return None
        item = loads(path.read_text())
        lo, hi = interval(block, sub)
        if (item["binding"] != binding or item["passed"] is not True or
            (item["block"], item["sub"], Fraction(item["lo"]), Fraction(item["hi"])) !=
                (block, sub, lo, hi)):
            raise ValueError(f"invalid fractional receipt {path}")
        return item

    pending = [(block, sub) for block in units
               if not (output/f"{block:04}.json").exists()
               for sub in range(PARTS) if read(block, sub) is None]
    print(f"blocks={units} pending={len(pending)} workers={args.workers}", flush=True)
    start = time.monotonic()
    with Pool(args.workers, initializer=init, initargs=(args.source, args.proof)) as pool:
        for count, row in enumerate(pool.imap_unordered(prove, pending), 1):
            path = early / f"{row['block']:04}-{row['sub']:03}.json"
            base.write(path, dict(row, binding=binding))
            if count % 16 == 0 or count == len(pending):
                print(f"done={count}/{len(pending)} elapsed={time.monotonic()-start:.1f}s", flush=True)
    for block in units:
        path = output / f"{block:04}.json"
        if base.completed(path, original_binding, block):
            continue
        items = [read(block, sub) for sub in range(PARTS)]
        if any(item is None for item in items):
            raise ArithmeticError(f"missing fractional evidence for block {block}")
        lo, hi = base.partition(block)
        base.write(path, dict(binding=original_binding, block=block, lo=str(lo), hi=str(hi),
                              passed=True, lower=min(item["lower"] for item in items),
                              evals=sum(item["evals"] for item in items), error=None,
                              subparts=PARTS, split_binding=binding))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("proof", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("blocks", type=int, nargs="+")
    main(parser.parse_args())
