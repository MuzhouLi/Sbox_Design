# Sbox_Design

Code for the paper:

> **小位宽 S 盒的标准单元精确综合与 $\chi_n$ 映射的通用构造**  
> *Standard-Cell Exact Synthesis of Small-Width S-Boxes and Generic Constructions for $\chi_n$ Maps*

## Files

- `verify.py`: verifies all circuits achieving the reported area and delay values in Table 1 and Table 2 (Supplement IV), and checks the NG15/NG45 area and delay metrics of the Ascon 17g/23g implementations.
- `sat_sbox_exact.py`: exact SAT+CEGAR synthesis for 3- and 4-bit optimal S-boxes over $\mathcal{G}_{19}$ (NanGate 15nm).
- `sat_fixed_sbox.py`: exact SAT+CEGAR synthesis for fixed $\mathbb{F}_{2^3}$ and $\mathbb{F}_{2^4}$ normal-basis inversions over $\mathcal{G}_{19}$ (NanGate 15nm).

## Requirements

- Python 3.8+
- `python-sat` (only needed for `sat_sbox_exact.py` and `sat_fixed_sbox.py`, tested with `python-sat==1.9.dev26`):

```bash
pip install "python-sat>=1.8.dev13"
```

## Usage

### 1. Circuit Verification

```bash
python3 verify.py
```

### 2. Exact SAT+CEGAR Synthesis

`--area` is in quarter-GE integers (`39` = `9.75 GE`), and `--lat` is in millipicoseconds (`6410` = `6.410 ps`). Both scripts use $\mathcal{G}_{19}$, $Q = 0.1\,\mathrm{ps}$, and CaDiCaL, printing `SAT`/`UNSAT` (and `LIMIT` on max CEGAR iterations in `sat_sbox_exact.py`) and decoded netlists to stdout.

```bash
# 3-bit optimal S-box (G = 4, area <= 6.25 GE)
python3 sat_sbox_exact.py --n 3 --gates 4 --area 25

# 4-bit optimal S-box (G = 6, area <= 9.75 GE)
python3 sat_sbox_exact.py --n 4 --gates 6 --area 39

# 3-bit GF(2^3) normal-basis inversion (G = 8, descend area)
python3 sat_fixed_sbox.py --target gf8_nb --gates 8 --descend area

# 4-bit GF(2^4) normal-basis inversion (G = 12, delay <= 9.132 ps)
python3 sat_fixed_sbox.py --target gf16_nb --gates 12 --lat 9132
```
