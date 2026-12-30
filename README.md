# A uniform particle threshold for Clifford orbit 3-designs

**Research draft 2, open for independent review** · [Read the paper](Cyclic-Clifford-Orbits.pdf) · [LaTeX source](Cyclic-Clifford-Orbits.tex) · [Reference output](checks.txt)

Can one starting state reproduce all the measurement averages of three identical copies of a uniformly random pure state, if we randomize the starting state with Clifford operations?

This draft proposes that the answer is **yes for every cyclic local dimension d ≥ 2 when the particle count n ≥ 28**. The same threshold would apply to prime dimensions, prime powers and products of arbitrarily many primes. The proposed proof is an existence argument. The number 28 is a sufficient threshold in the argument. Its optimal value is unknown.

## What the claim means

The underlying space has dimension D = dⁿ. Each particle uses cyclic Weyl labels modulo d. The full Clifford group acts jointly on all n particles. The starting state may depend on d and n and may be entangled. The three copies use the same random orbit member. The proposed equality is between the uniform third moment on this orbit of rays and the Haar third moment. One orbit may contain many different states.

This concerns a state design. It gives no general unitary-design claim, efficient circuit, or conclusion about all smaller particle counts.

## Where to challenge the argument

| Sections | Main issue |
| --- | --- |
| 1–3 | Counting label pairs at fixed orders, especially repeated prime factors |
| 4–5 | Gaussian normalization and the contraction estimates |
| 6–9 | Simultaneous control of future equations while correcting low orders |
| 10–13 | Which polynomial tests suffice, and how the mixed matrix bounds survive projection |
| 14–15 | Graph ordering and the distinction between bounds for individual rows and their linear combinations |
| 16–18 | The starting range, including d = 2, 3 and 6, verification and prior work |

A useful review would identify the first unsupported implication, give a counterexample or correction if available, and say which downstream conclusions it affects.

## Reproduction

Use a clean copy with Python 3.9 or newer, assertions enabled and GNU g++ with C++17 support. From the folder containing `verify.py`, run

```sh
python3 -B verify.py --replay
```

This checks the nine entries of [SHA256SUMS.txt](SHA256SUMS.txt), runs the Python arithmetic checks, compiles and runs both C++ programs in a temporary directory, and compares their combined output with [checks.txt](checks.txt). Use the supplied bytes, including line endings. The summary comparison can miss an edit if someone also updates the inventory and the printed output stays the same. For the Python portion alone, run `python3 -B verify.py`.

- [verify.py](verify.py) checks finite inequalities and two methods of counting Gaussian pairings with integer and rational arithmetic.
- [pairs.cpp](pairs.cpp) enumerates 24,684,611 ordered pairs of two-site labels for d = 2 through 8. It tests the counts by order.
- [split.cpp](split.cpp) tests contraction orderings. The reference run checked 61,776 graphs after exclusions. It enumerates sorted leaf types and edge multiplicities through order five for means and order two for variances. Higher orders are sampled with a fixed seed.

These computations test parts of the argument. They do not verify the general theorem. To rebuild the PDF with a LaTeX installation containing the listed packages, run `pdflatex Cyclic-Clifford-Orbits.tex` twice.

## Scope and provenance

The qubit and qutrit cases in this particle range were already known. Section 18 gives the sources and explains why composite dimensions require attention to the second moment.

FatManLean directed the project. ChatGPT generated the proposed argument, text and programs. Claude provided an AI review of draft 1. Draft 2 adds references, clarifies the quadratic-center argument and checks tighter upper bounds in Sections 9 and 15. The proposed threshold is unchanged. No human peer review, formal verification or priority is claimed.

The related [four-clifford-orbits](https://github.com/FatManLean/four-clifford-orbits) repository concerns prime local dimensions. This draft takes up the cyclic composite problem separately. For prime local dimension, a later draft, [Multi-Qudit-Clifford-Orbit-Designs](https://github.com/FatManLean/Multi-Qudit-Clifford-Orbit-Designs), proposes one orbit already from n = 2, with explicit states. Its [Every-n](https://github.com/FatManLean/Multi-Qudit-Clifford-Orbit-Designs/tree/main/Every-n) draft of 24 December 2026 settles many composite cases below n = 28 without using the theorem here: every n for every d ≤ 25; every n ≥ 7 for every product of two distinct primes; n = 1 for every d ≤ 57; and n = 2 for every composite d ≤ 40 and for d = 46 and 51. It also gives an explicit threshold N(d) for every composite d, which is smaller than 28 when the prime factors of d are not too small. For the remaining composite cases the threshold n ≥ 28 here is still the project's result. The final page of the paper lists related literature.

## License

Everything in this repository, including the papers, notes, data and code, is licensed under [Apache License 2.0](LICENSE). Anyone may use, copy, modify and distribute it for any purpose under the terms of that license, with credit. Suggested attribution: FatManLean (2026), cyclic-clifford-orbits, https://github.com/FatManLean/cyclic-clifford-orbits, Apache 2.0.
