**English** · [Español](README.md)

<p align="center"><img src="assets/header.svg" alt="A tortoise and a hare on a rho-shaped curve" width="100%"></p>

# BSGS vs Pollard Rho

Two ways to solve the discrete logarithm: finding `x` in `g^x = h (mod p)`. One uses a lot of memory and the other almost none. Cryptography coursework (UAX).

**Author:** Amaia Martín Grande

**[Open the live demo](https://amg00005.github.io/bsgs-vs-pollard-rho/en.html)**

[![Demo preview](assets/demo.en.png)](https://amg00005.github.io/bsgs-vs-pollard-rho/en.html)

## The algorithms

- **BSGS (Baby-step Giant-step):** stores a table of √N numbers and looks for a match.
- **Pollard Rho with Floyd:** a tortoise and a hare walk the same sequence until they meet. It uses almost no memory.
- **Pollard Rho with Brent:** finds the same cycle with fewer calculations. One version uses 20 partitions.

## Results with a 24-bit prime

| | Memory | Step evaluations (mean of 50) |
|---|---|---|
| BSGS | 378 KB | Not applicable |
| Rho with Floyd | 0.8 KB | 12,302 |
| Rho with Brent | 0.8 KB | 5,400 |
| Rho with Brent, 20 partitions | Not measured | 5,134 |

BSGS used 489 times more memory. Primes and starting points are random, so the figures change on every run.

![Memory used by each algorithm](graficas/grafica_memoria.png)

![Steps taken by each algorithm](graficas/grafica_pasos.png)

## How to run it

```bash
pip install matplotlib
python bsgs_vs_pollard_rho.py
```

The charts are saved in `graficas/`.
