import functools
import hashlib
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
CACHE_PATH = BASE / "cache" / "rnafold_cache.json"

try:
    import ViennaRNA
    HAS_FOLD = True
except ImportError:
    HAS_FOLD = False


def _cache_key(sequence: str) -> str:
    return hashlib.sha256(sequence.encode()).hexdigest()


def _load_cache() -> dict:
    if CACHE_PATH.exists():
        return json.loads(CACHE_PATH.read_text())
    return {}


def _save_cache(cache: dict) -> None:
    CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
    CACHE_PATH.write_text(json.dumps(cache))


@functools.lru_cache(maxsize=256)
def _fold_mfe(sequence: str) -> tuple[str, float]:
    fc = ViennaRNA.fold_compound(sequence)
    structure, mfe = fc.mfe()
    return structure, mfe


def fold_rna(sequence: str) -> tuple[str, float]:
    key = _cache_key(sequence)
    cache = _load_cache()
    if key in cache:
        return cache[key]["structure"], cache[key]["mfe"]
    structure, mfe = _fold_mfe(sequence)
    cache[key] = {
        "structure": structure,
        "mfe": mfe,
        "seq_len": len(sequence),
    }
    _save_cache(cache)
    return structure, mfe


def fold_rna_no_cache(sequence: str) -> tuple[str, float]:
    return _fold_mfe(sequence)
