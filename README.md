# RNA Extinction Coefficient Calculator

Calculates the molar extinction coefficient at 260 nm (ε₂₆₀) of an RNA sequence
using the **nearest-neighbour method**, with optional **secondary-structure correction**
via ViennaRNA folding.

The standard lab rule "1 OD₂₆₀ = 40 µg/mL for RNA" is a rough average. This tool
computes the sequence-specific value, which can range from ~27 to ~48 µg/mL per OD
depending on base composition and secondary structure.

This project was mostly vibecoded, I read all the code but it explains some strange decisions and multiple created functions.

---

## Usage

```bash
# Single sequence (folded by default)
uv run python scripts/main.py GGGAAACCC

# Single-stranded only
uv run python scripts/main.py GGGAAACCC --no-fold

# Verbose — show per-dinucleotide breakdown
uv run python scripts/main.py GGGAAACCC --verbose

# Via stdin
echo "AUGCAUGC" | uv run python scripts/main.py

# Batch process all sequences in sequences/
uv run python scripts/batch_process.py
```

### Output

```
Sequence   : GGGAAACCC
Length     : 9 nt
GC content : 66.7%
Structure  : (((...)))
Paired     : 66.7%
MFE        : -1.20 kcal/mol

MW         : 2956.79 g/mol
ε (ss NN)  :     89,000 M⁻¹·cm⁻¹
ε (folded) :     71,492 M⁻¹·cm⁻¹  (-19.7%)
1 OD (ss)  :    33.22 µg/mL
1 OD (fold):    41.36 µg/mL
40 µg/mL   : 0.9672 OD₂₆₀
```

---

## How it works

### Nearest-neighbour ε (single-stranded)

The molar extinction coefficient is calculated using the nearest-neighbour model
[Warshaw & Tinoco 1966, Cantor & Warshaw 1970], which accounts for base-stacking
hypochromicity:

```
ε = Σ(dinucleotide ε values) − Σ(mononucleotide ε of internal bases)
```

### Structure-corrected ε (folded)

When folding is enabled (`--no-fold` to disable):

1. **ViennaRNA** `fold_compound().mfe()` predicts the minimum-free-energy structure
   as a dot-bracket string (`.` = unpaired, `(` / `)` = paired).
2. Each dinucleotide is classified as:
   - **Paired** — both bases in a helix → ε × **0.82**
   - **Boundary** — one base paired, one unpaired → ε × **0.90**
   - **Unpaired** — neither base paired → ε × **1.00**
3. The internal mononucleotide subtraction remains unchanged.

### Caching

Folding results are cached in `cache/rnafold_cache.json` keyed by SHA-256 of the
sequence. Previously folded sequences load instantly on subsequent runs.

---

## Literature references

### Nearest-neighbour extinction coefficients

**Source:** Gene Link *Oligonucleotide Physical Parameters Analysis & Calculations
Algorithm* (v3.3, updated Nov 2024), Section 5 — *"Extinction Coefficient (EC260
or ε260)"*.

Available at: https://www.genelink.com/Literature/ps/Oligo_Analysis_Parameters_V3.3.pdf

The values are presented in two columns immediately after the sentence *"For RNA,
the values of ε nearest-neighbor (mM⁻¹·cm⁻¹) are"*:

| Dinucleotide | ε (mM⁻¹·cm⁻¹) | Dinucleotide | ε (mM⁻¹·cm⁻¹) |
|---|---|---|---|
| AA | 27.4 | AG | 25.0 |
| AC | 21.0 | AU | 24.0 |
| CA | 21.0 | CG | 17.8 |
| CC | 14.2 | CU | 16.2 |
| GA | 25.2 | GG | 21.6 |
| GC | 17.4 | GU | 21.2 |
| UA | 24.6 | UG | 20.0 |
| UC | 17.2 | UU | 19.6 |

Mononucleotide values (immediately below, same section):

| Base | ε (mM⁻¹·cm⁻¹) |
|---|---|
| A | 15.4 |
| C | 7.2 |
| G | 11.5 |
| U | 9.9 |

These are originally from Warshaw & Tinoco (1966) *J. Mol. Biol.* **20**, 29 and
Cantor & Warshaw (1970) *Biopolymers* **9**, 1059–1077. The Gene Link PDF cites
both on page 6. Values are in mM⁻¹·cm⁻¹ (×10³ M⁻¹·cm⁻¹); the tool multiplies by
1000 internally.

### Hypochromicity paired multiplier (0.82)

Derived from two independent sources that agree to within 0.5%:

1. **Nwokeoji et al. (2017)** *Accurate quantification of nucleic acids using
   hypochromicity measurements in conjunction with UV spectrophotometry*,
   Analytical Chemistry.

   Available at: https://eprints.whiterose.ac.uk/124565/8/nwokeoji-et-al-2017-accurate-quantification-of-nucleic-acids-using-hypochromicity-measurements-in-conjunction-with-uv.pdf

   **Table 4** reports hypochromicity factors H = A₂₆₀(denatured) / A₂₆₀(native):
   - ssRNA: H = **1.22** → ε_native = ε_sum / 1.22 = **0.820 × ε_sum**
   - dsRNA: H = 1.45–1.50 → ε_ds = ε_sum / 1.48 ≈ **0.68 × ε_sum**
   - Ratio ε_ds / ε_native = 0.676 / 0.820 = **0.824**

   The ssRNA H values of 1.21–1.22 are found in Table 4, column "(H)", rows for
   ssRNA (600 nt, 550 nt, 521 nt, 15 nt). The summary statement *"Values between
   1.45 and 1.50 were obtained for a range of different dsRNA and 1.21 for ssRNA"*
   appears in the section *"Quantitative Analysis of the Hypochromicity of dsRNA"*.

2. **ATDBio** *Nucleic Acids Book — Ultraviolet absorbance of oligonucleotides*.

   Available at: https://atdbio.com/nucleic-acids-book/Ultraviolet-absorbance-of-oligonucleotides

   Under the subheading **"Hypochromicity and double-stranded DNA"**, the second
   paragraph gives:

   > *h = (0.059 × f_GC) + (0.287 × f_AT)*

   At 50% GC (typical mixed-sequence RNA): h = 0.173, so the duplex correction is
   ε_ds = ε_ss × (1 − 0.173) = **0.827 × ε_ss** — in excellent agreement with
   Nwokeoji's 0.824.

The tool adopts **0.82** as the paired dinucleotide multiplier (rounded from the
0.824–0.827 range), with **0.90** as an intermediate value for helix-boundary
positions where only one base is paired.

---

## Project structure

```
├── src/
│   ├── extinction.py      # Constants and ε calculation functions
│   └── folding.py         # ViennaRNA wrapper + disk cache
├── scripts/
│   ├── main.py            # CLI for single sequences
│   └── batch_process.py   # Batch processor for sequences/
├── sequences/             # RNA sequence files (.txt)
├── cache/                 # Persistent fold cache (git-ignored)
├── pyproject.toml
└── README.md
```

## Requirements

- Python ≥ 3.12
- `biopython` — molecular weight calculation
- `viennarna` — RNA secondary structure prediction

Install with:

```bash
uv sync
```
