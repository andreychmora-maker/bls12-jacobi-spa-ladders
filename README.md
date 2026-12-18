# SPA-Resistant Differential Jacobi Quartic Ladders for Even-Cofactor BLS12 Curves

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25388673.svg)](https://doi.org/10.5281/zenodo.25388673)

[![Magma](https://img.shields.io/badge/Magma-V2.29--6%20%2F%20V2.30--1-informational)](http://magma.maths.usyd.edu.au/magma/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Standalone Magma verification and cycle-accurate benchmarking suite (`dual-curve-SPA-resistant-benchmark.m`) accompanying the manuscript:

> **SPA-Resistant Constant-Time G<sub>1</sub> Arithmetic on Even-Cofactor BLS12 Curves via Differential Jacobi Quartic Ladders**  
> Andrey L. Chmora (Lead Researcher, AdGuard)

## Overview

Even-cofactor steganographic BLS12 curves &mdash; **BLS12-479+** (~160-bit security) and **BLS12-539+** (~192-bit security) &mdash; share the base curve <i>E</i>: <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> + 1 with rational 2-torsion point (&minus;1, 0), a degree-2 V&eacute;lu isogeny bridge to <i>E</i><sub>isog</sub>: <i>y</i><sup>2</sup> = <i>x</i><sup>3</sup> &minus; 15<i>x</i> + 22, and a birational equivalence to the Extended Jacobi Quartic:

<p align="center">
  <b><i>J</i>: <i>Y</i><sup>2</sup> = 3<i>X</i><sup>4</sup> &minus; 3<i>X</i><sup>2</sup><i>Z</i><sup>2</sup> + <i>Z</i><sup>4</sup></b> &nbsp; (<i>d</i> = 3, &nbsp; <i>a</i><sub>2</sub> = &minus;3)
</p>

This repository verifies and benchmarks:

<ul>
  <li><b>Collapsed 2-isogeny projection (<i>J</i> &rarr; <i>E</i>):</b> composing the inverse Billet&ndash;Joye morphism with the dual 2-isogeny cancels all intermediate rational terms into <i>x</i><sub><i>E</i></sub> = 1/<i>x</i><sub><i>J</i></sub><sup>2</sup> &minus; 1 and <i>y</i><sub><i>E</i></sub> = <i>y</i><sub><i>J</i></sub>/<i>x</i><sub><i>J</i></sub><sup>3</sup>.</li>
  <li><b>Zero-square-root differential Montgomery ladders:</b> 2-coordinate branchless ladders in <i>w</i> = <i>x</i><sub><i>J</i></sub><sup>2</sup> (<b>6M + 6S</b>/bit) and, when the Legendre symbol (3/<i>p</i>) = +1, in <i>w'</i> = &radic;3&middot;<i>x</i><sub><i>J</i></sub><sup>2</sup> (<b>5M + 6S</b>/bit), recovering exact affine coordinates on <i>E</i> with zero square roots and a single field inversion.</li>
  <li><b>Completeness dichotomy via (3/<i>p</i>):</b>
    <ul>
      <li><b>BLS12-479+</b> (<i>p</i> &equiv; 7 mod 12, (3/<i>p</i>) = &minus;1): unified addition and the <i>w</i>-ladder are <b>strictly complete</b> over all of <i>J</i>(<b>F</b><sub><i>p</i></sub>) with zero exceptional denominators.</li>
      <li><b>BLS12-539+</b> (<i>p</i> &equiv; 1 mod 12, (3/<i>p</i>) = +1): exception-free on <b>G</b><sub>1</sub> (two 2-torsion points at <i>Z</i> = 0 lie outside <b>G</b><sub>1</sub>) while &radic;3 &isin; <b>F</b><sub><i>p</i></sub> unlocks the faster <i>w'</i>-ladder.</li>
    </ul>
  </li>
</ul>

## Curve Parameters

| Parameter | BLS12-479+ | BLS12-539+ |
| :--- | :--- | :--- |
| Security tier | ~160-bit | ~192-bit |
| Seed <i>z</i> | `0x10000000000000000106B` (81-bit) | `0x400000000000000000032F1` (91-bit) |
| Prime <i>p</i> | 479-bit, <i>p</i> &equiv; 7 (mod 12) | 539-bit, <i>p</i> &equiv; 1 (mod 12) |
| Subgroup order <i>q</i> | 321-bit | 361-bit |
| FCC scalar &#124;<i>z</i> &minus; 1&#124; | 81-bit | 91-bit |
| Legendre symbol (3/<i>p</i>) | <b>&minus;1</b> (strictly complete on <i>J</i>(<b>F</b><sub><i>p</i></sub>)) | <b>+1</b> (safe on <b>G</b><sub>1</sub>; enables <i>w'</i>-ladder) |

## Per-Bit Algebraic Complexity (Compiled C/Rust Projections)

Small-constant multiplications by &plusmn;3 are counted as additions; speedup vs. complete RCB (<i>a</i> = 0) is evaluated at <i>S</i> = 0.75<b>M</b>.

| SPA-Resistant Ladder | Coords | Formula / bit | <i>S</i> = 1.0<b>M</b> | <i>S</i> = 0.8<b>M</b> | <i>S</i> = 0.75<b>M</b> | vs. RCB (0.75<b>M</b>) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Jacobi <b>P</b><sup>2</sup> | 3 | 12<b>M</b> + 11<b>S</b> | 23.00<b>M</b> | 20.80<b>M</b> | 20.25<b>M</b> | 0.96&times; (+3.8%) |
| RCB (<i>a</i> = 0) | 3 | 18<b>M</b> + 2<b>S</b> | 20.00<b>M</b> | 19.60<b>M</b> | 19.50<b>M</b> | 1.00&times; (baseline) |
| Jacobi `XXYZZR` | 6 | 10<b>M</b> + 9<b>S</b> | 19.00<b>M</b> | 17.20<b>M</b> | 16.75<b>M</b> | 1.16&times; (&minus;14.1%) |
| <b>Jacobi <i>w</i> = <i>x</i><sup>2</sup> diff.</b> | <b>2</b> | <b>6M + 6S</b> | <b>12.00M</b> | <b>10.80M</b> | <b>10.50M</b> | <b>1.86&times; (&minus;46.2%)</b> |
| <b>Jacobi <i>w'</i> = &radic;3&middot;<i>x</i><sup>2</sup> diff.</b> | <b>2</b> | <b>5M + 6S</b> | <b>11.00M</b> | <b>9.80M</b> | <b>9.50M</b> | <b>2.05&times; (&minus;51.3%)</b> |

## Empirical Benchmarks 
>**Magma V2.29-6, 100,000 Iterations reported in M cyc = 10<sup>6</sup> CPU clock cycles.**
Executed locally on a MacBook Pro (`MacBookPro13,3`, 2.7 GHz Quad-Core Intel Core i7, 16 GB RAM) with `SetSeed(20261129)` and `ClockCycles()` averaged over 100,000 iterations per kernel. Every implementation passes exact live-point assertions against Magma's native `k*P` on both full-subgroup <b>G</b><sub>1</sub> scalars and full-cofactor Fast Cofactor Clearing (FCC) + 2-isogeny projection onto <i>E</i>.

### BLS12-479+ (321-bit <b>G</b><sub>1</sub> Scalar / 81-bit FCC)

| Implementation | Full (M cyc) | vs. RCB | vs. <i>w</i>NAF | % C `k*P` | FCC (M cyc) | FCC vs. RCB |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Native C `k*P` (non-CT) | 7.82 | &mdash; | &mdash; | 100.0% | &mdash; | &mdash; |
| Jacobi <i>w</i>NAF (non-CT) | 10.22 | 1.88&times; | 1.00&times; | 130.7% | 2.27 | 2.08&times; |
| RCB (<i>a</i> = 0) CT (18<b>M</b> + 2<b>S</b>) | 19.21 | 1.00&times; | 1.88&times; | 245.6% | 4.73 | 1.00&times; |
| Jacobi <b>P</b><sup>2</sup> CT (12<b>M</b> + 11<b>S</b>) | 29.99 | 0.64&times; | 2.93&times; | 383.5% | 7.51 | 0.63&times; |
| `XXYZZR` CT (10<b>M</b> + 9<b>S</b>) | 25.69 | 0.75&times; | 2.51&times; | 328.4% | 6.26 | 0.76&times; |
| <b><i>w</i> = <i>x</i><sup>2</sup> CT diff. (6M + 6S)</b> | <b>12.59</b> | <b>1.53&times;</b> | <b>1.23&times;</b> | <b>161.0%</b> | <b>3.13</b> | <b>1.51&times;</b> |

### BLS12-539+ (361-bit <b>G</b><sub>1</sub> Scalar / 91-bit FCC)

| Implementation | Full (M cyc) | vs. RCB | vs. <i>w</i>NAF | % C `k*P` | FCC (M cyc) | FCC vs. RCB |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Native C `k*P` (non-CT) | 9.90 | &mdash; | &mdash; | 100.0% | &mdash; | &mdash; |
| Jacobi <i>w</i>NAF (non-CT) | 12.13 | 1.94&times; | 1.00&times; | 122.5% | 2.68 | 2.15&times; |
| RCB (<i>a</i> = 0) CT (18<b>M</b> + 2<b>S</b>) | 23.54 | 1.00&times; | 1.94&times; | 237.7% | 5.76 | 1.00&times; |
| Jacobi <b>P</b><sup>2</sup> CT (12<b>M</b> + 11<b>S</b>) | 36.23 | 0.65&times; | 2.99&times; | 365.8% | 8.94 | 0.64&times; |
| `XXYZZR` CT (10<b>M</b> + 9<b>S</b>) | 30.16 | 0.78&times; | 2.49&times; | 304.6% | 7.35 | 0.78&times; |
| <i>w</i> = <i>x</i><sup>2</sup> CT diff. (6<b>M</b> + 6<b>S</b>) | 14.99 | 1.57&times; | 1.24&times; | 151.4% | 3.75 | 1.54&times; |
| <b><i>w'</i> = &radic;3&middot;<i>x</i><sup>2</sup> CT diff. (5M + 6S)</b> | <b>13.96</b> | <b>1.69&times;</b> | <b>1.15&times;</b> | <b>141.0%</b> | <b>3.47</b> | <b>1.66&times;</b> |

## Running the Verification & Benchmark Suite

### Local Magma Execution (Recommended)

```bash
magma dual-curve-SPA-resistant-benchmark.m
```
> **Quick Verification (Magma Online Calculator).**
The web-based Magma Calculator enforces a 60-second execution limit (5 min. for V2.30-1). For fast assertion verification and quick timing checks, set `ITERATIONS := 50;` at the bottom of `dual-curve-SPA-resistant-benchmark.m` (runs in ~6 seconds across both curves). For publication-grade averaging matching the manuscript tables, keep `ITERATIONS := 100000;` on a local Magma installation.

### 📚 Academic Citation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25387624.svg)](https://doi.org/10.5281/zenodo.25387624)

If you utilize these scripts or the BLS12-479+ / BLS12-539+ curve parameters in your research, please cite the associated paper:

```bibtex
@misc{Chmora2026SPAJacobiLadders,
  author       = {Chmora, Andrey},
  title        = {SPA-Resistant Constant-Time \$\mathbb{G}\_1\$
                   Arithmetic on Even-Cofactor BLS12 Curves via
                   Differential Jacobi Quartic Ladders
                  },
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25387625},
  url          = {https://doi.org/10.5281/zenodo.25387625}
}
```
