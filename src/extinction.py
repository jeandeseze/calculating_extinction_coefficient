MONO = {"A": 15400, "C": 7200, "G": 11500, "U": 9900}

DI = {
    "AA": 27400, "AC": 21000, "AG": 25000, "AU": 24000,
    "CA": 21000, "CC": 14200, "CG": 17800, "CU": 16200,
    "GA": 25200, "GC": 17400, "GG": 21600, "GU": 21200,
    "UA": 24600, "UC": 17200, "UG": 20000, "UU": 19600,
}

PAIRED_MULT = 0.82
BOUNDARY_MULT = 0.90


def nearest_neighbour_epsilon(seq_str: str) -> float:
    n = len(seq_str)
    if n == 1:
        return MONO[seq_str[0]]
    dinuc_sum = sum(DI[seq_str[i:i+2]] for i in range(n - 1))
    internal_sum = sum(MONO[seq_str[i]] for i in range(1, n - 1))
    return dinuc_sum - internal_sum


def dinucleotide_state(structure: str, i: int) -> str:
    s1 = structure[i]
    s2 = structure[i + 1]
    if s1 == "." and s2 == ".":
        return "unpaired"
    if s1 == "." or s2 == ".":
        return "boundary"
    return "paired"


def folded_epsilon(seq_str: str, structure: str) -> float:
    n = len(seq_str)
    if n == 1:
        return MONO[seq_str[0]]
    total = 0.0
    for i in range(n - 1):
        dinuc = seq_str[i:i+2]
        state = dinucleotide_state(structure, i)
        mult = {
            "unpaired": 1.0,
            "paired": PAIRED_MULT,
            "boundary": BOUNDARY_MULT,
        }[state]
        total += DI[dinuc] * mult
    if n > 2:
        internal_sum = sum(MONO[seq_str[i]] for i in range(1, n - 1))
        total -= internal_sum
    return total


def count_paired(structure: str) -> int:
    return sum(1 for c in structure if c != ".")
