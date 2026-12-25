from Bio.Align import PairwiseAligner
from Bio.SeqUtils.ProtParam import ProteinAnalysis

aligner = PairwiseAligner()
aligner.mode = "local"
aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -2
aligner.extend_gap_score = -0.5


def has_exact_8mer_match(query_seq: str, ref_seq: str) -> tuple[bool, str]:
    """Check FAO/WHO Codex exact 8-amino-acid match."""
    q = query_seq.upper()
    r = ref_seq.upper()
    if len(q) < 8 or len(r) < 8:
        return False, ""
    ref_kmers = {r[i : i + 8] for i in range(len(r) - 7)}
    for i in range(len(q) - 7):
        kmer = q[i : i + 8]
        if kmer in ref_kmers:
            return True, kmer
    return False, ""


def sliding_80aa_identity(query_seq: str, ref_seq: str) -> float:
    """Best local alignment identity over an 80-aa window."""
    q = query_seq.upper()
    r = ref_seq.upper()
    if len(q) <= 80:
        windows = [q]
    else:
        windows = [q[i : i + 80] for i in range(0, len(q) - 79, 5)]

    best_id = 0.0
    for w in windows:
        score = aligner.score(w, r)
        identity = max(0.0, min(100.0, (score / max(1, len(w))) * 100.0))
        if identity > best_id:
            best_id = identity
    return round(best_id, 2)


def get_physicochemical(seq: str) -> dict:
    """Calculate ProtParam stability & physicochemical clues."""
    clean = "".join(c for c in seq.upper() if c in "ACDEFGHIKLMNPQRSTVWY")
    if not clean:
        return {"MW_kDa": 0.0, "pI": 0.0, "Instability": 0.0, "GRAVY": 0.0}
    pa = ProteinAnalysis(clean)
    return {
        "MW_kDa": round(pa.molecular_weight() / 1000.0, 2),
        "pI": round(pa.isoelectric_point(), 2),
        "Instability": round(pa.instability_index(), 2),
        "GRAVY": round(pa.gravy(), 3),
    }


def screen_sequence(query_seq: str, references: list[tuple[str, str]]) -> dict:
    """Run full Codex-style allergenicity screening against reference FASTA."""
    best_match = "None"
    best_identity = 0.0
    exact_8mer = False
    matched_motif = ""

    for ref_id, ref_seq in references:
        ident = sliding_80aa_identity(query_seq, ref_seq)
        if ident > best_identity:
            best_identity = ident
            best_match = ref_id

        found, motif = has_exact_8mer_match(query_seq, ref_seq)
        if found and not exact_8mer:
            exact_8mer = True
            matched_motif = motif

    if best_identity >= 35.0 or exact_8mer:
        risk = "HIGH RISK (Allergen Match)"
    elif best_identity >= 25.0:
        risk = "MODERATE (Review Needed)"
    else:
        risk = "SAFE (No Significant Homology)"

    props = get_physicochemical(query_seq)
    return {
        "Best_Match": best_match,
        "Window_80aa_Identity_%": best_identity,
        "Exact_8mer_Match": "Yes" if exact_8mer else "No",
        "Matched_Motif": matched_motif or "-",
        "Risk_Classification": risk,
        **props,
    }
