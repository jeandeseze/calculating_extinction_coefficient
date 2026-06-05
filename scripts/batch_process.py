import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from Bio.Seq import Seq
from Bio.SeqUtils import molecular_weight

from src.extinction import (
    MONO,
    count_paired,
    folded_epsilon,
    nearest_neighbour_epsilon,
)
from src.folding import HAS_FOLD, fold_rna

SEQUENCES_DIR = Path(__file__).resolve().parent.parent / "sequences"


def load_sequence(path: Path) -> str:
    raw = path.read_text().strip()
    seq = "".join(raw.split())
    seq = seq.upper().replace("T", "U")
    for base in seq:
        if base not in MONO:
            print(f"warning: skipping {path.name} — invalid base '{base}'")
            return None
    return seq


def fmt_eps(val: float) -> str:
    if val == int(val):
        return f"{int(val):>11,}"
    return f"{val:>11,.0f}"


def fmt_delta(delta: float) -> str:
    return f"{delta:+.1%}"


def fmt_od(val: float) -> str:
    return f"{val:.2f}"


def main() -> None:
    if not SEQUENCES_DIR.is_dir():
        print(f"error: sequences directory not found at {SEQUENCES_DIR}")
        sys.exit(1)

    seq_files = sorted(SEQUENCES_DIR.glob("*"))
    if not seq_files:
        print(f"No sequence files found in {SEQUENCES_DIR}")
        return

    if not HAS_FOLD:
        print("warning: ViennaRNA not available. Install with: uv add viennarna")
        print()

    header = (
        f"{'File':<20} {'Length':>6} {'GC%':>5} {'Paired':>7} "
        f"{'MFE':>12} {'ε (ss NN)':>14} {'ε (folded)':>14} "
        f"{'Δ':>7} {'1 OD (ss)':>10} {'1 OD (fold)':>12}"
    )
    sep = "─" * len(header)
    print(header)
    print(sep)

    for fpath in seq_files:
        if fpath.is_dir():
            continue

        seq = load_sequence(fpath)
        if seq is None:
            continue

        epsilon_nn = nearest_neighbour_epsilon(seq)
        mw = molecular_weight(Seq(seq), "RNA")
        gc = sum(1 for b in seq if b in "GC")
        gc_pct = gc / len(seq)

        if HAS_FOLD:
            try:
                structure, mfe = fold_rna(seq)
                n_paired = count_paired(structure)
                pct_paired = n_paired / len(seq)
                epsilon_folded = folded_epsilon(seq, structure)
                delta = (epsilon_folded - epsilon_nn) / epsilon_nn
                od_folded = mw * 1000 / epsilon_folded
            except Exception:
                structure = None
                epsilon_folded = None
                delta = None
                pct_paired = 0.0
                od_folded = float("nan")
                mfe = float("nan")
        else:
            epsilon_folded = None
            delta = None
            pct_paired = 0.0
            od_folded = float("nan")
            mfe = float("nan")

        od_ss = mw * 1000 / epsilon_nn

        paired_str = f"{pct_paired:.1%}" if HAS_FOLD else "  N/A"
        mfe_str = f"{mfe:>8.1f}" if HAS_FOLD else "     N/A"
        eps_folded_str = fmt_eps(epsilon_folded) if epsilon_folded is not None else "         N/A"
        delta_str = fmt_delta(delta) if delta is not None else "   N/A"
        od_folded_str = fmt_od(od_folded) if epsilon_folded is not None else "    N/A"

        print(
            f"{fpath.name:<20} {len(seq):>6} {gc_pct:>5.1%} {paired_str:>7} "
            f"{mfe_str:>12} {fmt_eps(epsilon_nn):>14} {eps_folded_str:>14} "
            f"{delta_str:>7} {fmt_od(od_ss):>10} {od_folded_str:>12}"
        )


if __name__ == "__main__":
    main()
