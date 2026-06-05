import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from Bio.Seq import Seq
from Bio.SeqUtils import molecular_weight

from src.extinction import (
    DI,
    MONO,
    BOUNDARY_MULT,
    PAIRED_MULT,
    count_paired,
    dinucleotide_state,
    folded_epsilon,
    nearest_neighbour_epsilon,
)
from src.folding import HAS_FOLD, fold_rna


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Calculate the molar extinction coefficient of an RNA sequence"
    )
    parser.add_argument("sequence", nargs="?", help="RNA sequence (A/C/G/U)")
    parser.add_argument(
        "--no-fold", action="store_true",
        help="Skip secondary structure prediction (assume single-stranded)"
    )
    parser.add_argument(
        "-v", "--verbose", action="store_true", help="Show detailed breakdown"
    )
    args = parser.parse_args()

    seq_str = args.sequence
    if not seq_str:
        seq_str = sys.stdin.read().strip()
    if not seq_str:
        parser.print_usage()
        print("error: provide an RNA sequence as an argument or via stdin")
        sys.exit(1)

    seq_str = seq_str.upper().replace("T", "U")
    for base in seq_str:
        if base not in MONO:
            print(f"error: invalid RNA base '{base}' in sequence")
            sys.exit(1)

    epsilon_nn = nearest_neighbour_epsilon(seq_str)
    seq = Seq(seq_str)
    mw = molecular_weight(seq, "RNA")

    if args.no_fold or not HAS_FOLD:
        structure = None
        mfe = None
        epsilon_folded = None
    else:
        try:
            structure, mfe = fold_rna(seq_str)
            epsilon_folded = folded_epsilon(seq_str, structure)
        except Exception:
            structure = None
            mfe = None
            epsilon_folded = None

    print(f"Sequence   : {seq_str}")
    print(f"Length     : {len(seq_str)} nt")

    gc = sum(1 for b in seq_str if b in "GC")
    print(f"GC content : {gc / len(seq_str):.1%}")

    if structure is not None:
        n_paired = count_paired(structure)
        pct_paired = n_paired / len(seq_str)
        print(f"Structure  : {structure}")
        print(f"Paired     : {pct_paired:.1%}")
        if mfe is not None:
            print(f"MFE        : {mfe:.2f} kcal/mol")

    print()
    print(f"MW         : {mw:.2f} g/mol")

    if epsilon_folded is not None:
        delta = (epsilon_folded - epsilon_nn) / epsilon_nn
        print(f"ε (ss NN)  : {epsilon_nn:>10,.0f} M⁻¹·cm⁻¹")
        print(f"ε (folded) : {epsilon_folded:>10,.0f} M⁻¹·cm⁻¹  ({delta:+.1%})")
        print(f"1 OD (ss)  : {mw * 1000 / epsilon_nn:>8.2f} µg/mL")
        print(f"1 OD (fold): {mw * 1000 / epsilon_folded:>8.2f} µg/mL")
    else:
        print(f"ε₂₆₀       : {epsilon_nn:>10,.0f} M⁻¹·cm⁻¹")
        print(f"1 OD₂₆₀    : {mw * 1000 / epsilon_nn:>8.2f} µg/mL")

    print(f"40 µg/mL   : {40 * (epsilon_folded or epsilon_nn) / (mw * 1000):.4f} OD₂₆₀")

    if not HAS_FOLD and not args.no_fold:
        print()
        print("note: ViennaRNA not available. Install with: uv add viennarna")
        print("      Falling back to single-stranded nearest-neighbour ε.")

    if args.verbose and len(seq_str) > 1:
        print("\nNearest-neighbour breakdown:")
        for i in range(len(seq_str) - 1):
            d = seq_str[i:i+2]
            label = f"  {d}"
            if structure:
                state = dinucleotide_state(structure, i)
                mult = {
                    "unpaired": 1.0,
                    "paired": PAIRED_MULT,
                    "boundary": BOUNDARY_MULT,
                }[state]
                label += f"  [{state[0].upper()}] {DI[d]:>5} × {mult}"
            else:
                label += f"  {DI[d]:>5}"
            print(label)
        if len(seq_str) > 2:
            print("Minus internal mononucleotides:")
            for i in range(1, len(seq_str) - 1):
                print(f"  -{seq_str[i]}  {MONO[seq_str[i]]:>5}")


if __name__ == "__main__":
    main()
