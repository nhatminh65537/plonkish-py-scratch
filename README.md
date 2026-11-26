# plonkish-py-scratch

A from-scratch implementation of the **PLONK** zk-SNARK in pure Python, written to understand every layer of the protocol. No cryptographic libraries are used.

> Educational code: not optimized, not constant-time, not audited. Do not use in production.

## What is implemented

| Layer | Directory | Contents |
|---|---|---|
| Fields | `field/` | $\mathbb{F}_p$, $\mathbb{F}_r$, and the tower $\mathbb{F}_{p^2} \to \mathbb{F}_{p^6} \to \mathbb{F}_{p^{12}}$ |
| Curve | `curve/` | BN254 (alt_bn128) groups $\mathbb{G}_1$ and $\mathbb{G}_2$ |
| Pairing | `pairing/` | Optimal Ate pairing: Miller loop and final exponentiation |
| Commitment | `pcs/` | KZG polynomial commitment scheme (SRS generation, commit, open) |
| Circuit | `circuit/` | A small Python framework for describing arithmetic circuits and flattening them into PLONK gates |
| Protocol | `plonk/` | Preprocessing, prover, verifier, evaluation domain, Fiat–Shamir transcript |

## Run the demo

```bash
python simulate.py
```

The demo builds a circuit computing `base^13`, preprocesses it, proves the statement for `base = 3`, and verifies the proof (`Proof valid: True`).

## Notes from implementing it

- Blinding polynomials, needed for zero knowledge, raise the degree of the quotient polynomial. It therefore has to be split into three pieces of $n+2$ coefficients (not $n$), and the SRS must be large enough for that.
- `1024.srs` and `4096.srs` are pre-generated structured reference strings used for testing. They come from a local, insecure setup.

## References

- A. Gabizon, Z. Williamson, O. Ciobotaru, *PLONK: Permutations over Lagrange-bases for Oecumenical Noninteractive arguments of Knowledge*, ePrint 2019/953.
- A. Kate, G. Zaverucha, I. Goldberg, *Constant-Size Commitments to Polynomials and Their Applications*, ASIACRYPT 2010.
