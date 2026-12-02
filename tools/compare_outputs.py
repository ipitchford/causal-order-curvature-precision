# SPDX-License-Identifier: MIT
"""Compare a regenerated output file with the shipped copy in results/.

Policy (also stated in README.md, ENVIRONMENT.txt, REPLAY_RECEIPT.md and the CI workflow):
1. Byte-for-byte equality passes outright (this is what the macOS release replay gave for every file).
2. Otherwise both files are split into tokens (runs of non-space characters; '=' , ( ) are separators). The token
   sequences must have the same length. Every token that is not a decimal floating-point number (integers, exact
   rationals such as 1233/140 or 156361541/5400000, labels, 'nan' and verdict lines) must be identical.
3. A decimal floating-point token (a number with a decimal point, optionally with an exponent) may differ only by
   - one unit in its last printed decimal place (a rounding flip of a printed float64 value), or
   - a relative 1e-9 (absolute 1e-12 near zero), or, for the two deterministic-quadrature outputs check.txt and
     check_bias.txt only, a relative 1e-5 (absolute 1e-10 near zero). Those two files print quadrature
     discrepancies of order 1e-13 to 1e-11 and log-bias slopes, difference quotients that multiply differences of
     finite means (reproducible to about 1e-11) by up to about 5e4 at K = 16384; on Linux CI the K = 16384 slope
     moved by 1.3e-6 relative. The paper quotes the slopes to at most four significant digits.
The 30-digit multiple-precision strings (beta, b) have more than 12 decimals and must be identical. No output prints
interpreter, environment or timing fields, so none are excluded (results/interpreter.txt records the interpreter of
the archived run and is not compared). Usage: compare_outputs.py SHIPPED NEW. Exit 0 when the files agree, 1
otherwise. No assert (same behaviour under python -O).
"""
import os
import re
import sys

NUM = re.compile(r'^[+-]?(\d+\.\d*|\.\d+)([eE][+-]?\d+)?$')
QUADRATURE = {'check.txt', 'check_bias.txt'}


def tokens(text):
    return [t for t in re.split(r'[\s=,()]+', text) if t]


def last_place(tok):
    m = NUM.match(tok)
    decimals = len(m.group(1).split('.')[1])
    exp = int(m.group(2)[1:]) if m.group(2) else 0
    return 10.0 ** (exp - decimals)


def close(x, y, quad):
    if not (NUM.match(x) and NUM.match(y)):
        return False
    if len(x.split('.')[1].split('e')[0].split('E')[0]) > 12 or len(y.split('.')[1].split('e')[0].split('E')[0]) > 12:
        return False
    fx, fy = float(x), float(y)
    d = abs(fx - fy)
    ulp = max(last_place(x), last_place(y))
    if d <= 1.000001 * ulp:
        return True
    rel, ab = (1e-5, 1e-10) if quad else (1e-9, 1e-12)
    return d <= max(ab, rel * max(abs(fx), abs(fy)))


def main(argv):
    old_b, new_b = open(argv[1], 'rb').read(), open(argv[2], 'rb').read()
    if old_b == new_b:
        print(f'outputs match byte for byte: {argv[2]} equals {argv[1]}')
        return 0
    quad = os.path.basename(argv[1]) in QUADRATURE
    a, b = tokens(old_b.decode('utf-8')), tokens(new_b.decode('utf-8'))
    if len(a) != len(b):
        print(f'COMPARISON FAILED: token counts differ ({len(a)} vs {len(b)})')
        return 1
    floats = 0
    for i, (x, y) in enumerate(zip(a, b)):
        if x == y:
            continue
        if close(x, y, quad):
            floats += 1
            print(f'  float token {i}: {x} vs {y} (within the declared tolerance)')
            continue
        print(f'COMPARISON FAILED at token {i}: {x!r} vs {y!r}')
        return 1
    print(f'outputs match within the declared tolerance: {floats} floating-point tokens differ; all other tokens identical')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
