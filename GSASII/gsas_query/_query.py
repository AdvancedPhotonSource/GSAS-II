"""
Query preparation applied before retrieval.

Three steps, in order:

1. Spelling correction (always on).  Each query word is checked against the
   vocabulary of the indexed documentation.  A word that never occurs there
   but is close to a word that does is replaced by it.  Because the
   vocabulary comes from the GSAS-II documentation itself, GSAS-II terms
   such as "Mustrain" or "Uiso" are known words and are never "corrected".

2. Notation expansion (always on).  Crystallographic notation that users
   write in several ways (f', f'', fprime, U(iso), ...) is expanded with the
   wording the documentation actually uses, so that the embedding search can
   find it.  The expansion is added to the search text only; the question
   passed to the language model is not changed.

3. LLM rewriting (optional, ``GSAS_QUERY_REWRITE=1``).  The language model
   rewrites the question as a documentation search query.  This costs one
   extra model call, so it is off by default and best used with a fast
   backend.  The rewrite is added to the search text alongside the
   corrected question rather than replacing it, so that a poor rewrite
   cannot remove the user's own wording from the search.

All three return notes describing what was changed, which are shown to the
user with the answer.
"""

from __future__ import annotations

import difflib
import json
import os
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

# ── Spelling correction ──────────────────────────────────────────────────────

WORD_RE = re.compile(r"[A-Za-z][A-Za-z_]*")

MIN_WORD_LEN = 5          # shorter words are too ambiguous to correct safely
PREFILTER_CUTOFF = 0.7    # loose difflib similarity used to shortlist candidates
MIN_CANDIDATE_COUNT = 2   # a replacement must occur at least this often
_INFLECTIONS = ("s", "es", "ed", "ing")


def build_vocabulary(documents) -> Counter:
    """Count lower-cased words over an iterable of document texts."""
    vocab: Counter = Counter()
    for doc in documents:
        vocab.update(w.lower() for w in WORD_RE.findall(doc or ""))
    return vocab


def edit_distance(a: str, b: str) -> int:
    """Optimal-string-alignment distance: insertions, deletions,
    substitutions and transpositions of adjacent letters each cost 1."""
    prev2: list[int] | None = None
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cost = 0 if a[i - 1] == b[j - 1] else 1
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost)
            if (prev2 is not None and i > 1 and j > 1
                    and a[i - 1] == b[j - 2] and a[i - 2] == b[j - 1]):
                cur[j] = min(cur[j], prev2[j - 2] + 1)
        prev2, prev = prev, cur
    return prev[-1]


def max_edits(word: str) -> int:
    return 1 if len(word) < 8 else 2


def _is_inflection(word: str, vocab: Counter) -> bool:
    """True for an inflected or base form of a documentation word:
    "refining" when only "refine" occurs, "constraint" when only
    "constraints" occurs."""
    for suffix in _INFLECTIONS:
        if vocab.get(word + suffix, 0) >= MIN_CANDIDATE_COUNT:
            return True
        stem = word[: -len(suffix)]
        if word.endswith(suffix) and len(stem) >= 4 and (
                vocab.get(stem, 0) >= MIN_CANDIDATE_COUNT
                or vocab.get(stem + "e", 0) >= MIN_CANDIDATE_COUNT):
            return True
    return False


def _looks_like_identifier(word: str) -> bool:
    """API names, acronyms and the like should be left alone."""
    if "_" in word:
        return True
    if word.isupper():
        return True
    # camelCase / internal capitals (G2Project, LeBail)
    return any(c.isupper() for c in word[1:])


def _match_case(template: str, word: str) -> str:
    if template[:1].isupper():
        return word[:1].upper() + word[1:]
    return word


def correct_spelling(question: str, vocab: Counter) -> tuple[str, list[tuple[str, str]]]:
    """Return the corrected question and a list of (original, corrected) pairs.

    A word is corrected only when it never occurs in the documentation and
    a documentation word lies within one edit (words shorter than eight
    letters) or two edits (longer words).  Words that do occur, however
    rarely, are left alone: rare words in the documentation are often
    genuine technical terms ("anharmonic", "inequivalent") whose nearest
    common neighbour means something else.
    """
    if not vocab:
        return question, []

    by_length: dict[int, list[str]] = {}
    corrections: list[tuple[str, str]] = []

    def candidates_for(n: int) -> list[str]:
        out = []
        for length in range(n - 2, n + 3):
            if length not in by_length:
                by_length[length] = [
                    w for w, c in vocab.items()
                    if len(w) == length and c >= MIN_CANDIDATE_COUNT
                ]
            out.extend(by_length[length])
        return out

    def fix(match: re.Match) -> str:
        word = match.group(0)
        lower = word.lower()
        if len(word) < MIN_WORD_LEN or _looks_like_identifier(word):
            return word
        if lower in vocab or _is_inflection(lower, vocab):
            return word
        shortlist = difflib.get_close_matches(
            lower, candidates_for(len(lower)), n=10, cutoff=PREFILTER_CUTOFF)
        limit = max_edits(lower)
        scored = []
        for cand in shortlist:
            if cand == lower:
                continue
            d = edit_distance(lower, cand)
            if d <= limit:
                scored.append((d, -vocab[cand], cand))
        if not scored:
            return word
        best = min(scored)[2]
        fixed = _match_case(word, best)
        corrections.append((word, fixed))
        return fixed

    corrected = WORD_RE.sub(fix, question)
    return corrected, corrections


# ── Rare query terms (for passage selection) ─────────────────────────────────

RARE_TERM_MAX_COUNT = 30    # terms at most this frequent in the docs are "rare"

# Common English words that are never distinctive, however rarely the
# documentation happens to use them.
COMMON_WORDS = frozenset("""
a about above after again against all also am an and any are as at be because
been before being below between both but by can could did do does doing done
down during each either else even ever every few for from further get gets
getting give given go goes going got had has have having he her here hers
him his how however i if in into is it its itself just keep know let like
make makes making many may me might more most much must my need needs no nor
not now of off often on once one only or other our out over own please put
quite rather really right said same say see seem should show so some such
sure take than that the their them then there these they thing things this
those through to too two three under until up upon us use used uses using
very want wants was way we well were what when where whether which while who
whom why will with within without would yes yet you your
apply applies applied applying add adding change changing choose create
creating explain find finding help look looking mean means open run running
set setting sets start started starting tell try trying work working works
differ handle handling interpret loading perform ready solve unknown versus
""".split())


def rare_terms(question: str, vocab: Counter | None,
               max_count: int = RARE_TERM_MAX_COUNT) -> list[str]:
    """Distinctive words of the question: those that occur in the
    documentation, but rarely.  Short parameter names such as "eA" are
    poorly represented by dense embeddings, so retrieval uses these terms to
    choose which passage of a retrieved page to show (see rag._retrieve)."""
    if not vocab:
        return []
    out = []
    for word in WORD_RE.findall(question):
        w = word.lower()
        if (len(w) >= 2 and w not in COMMON_WORDS
                and 0 < vocab.get(w, 0) <= max_count and w not in out):
            out.append(w)
    return out


def term_pattern(terms: list[str]) -> re.Pattern | None:
    if not terms:
        return None
    return re.compile(r"(?<![A-Za-z0-9_])(" + "|".join(map(re.escape, terms))
                      + r")(?![A-Za-z0-9_])", re.IGNORECASE)


def match_documentation_case(question: str, terms: list[str],
                             passages: list[str]) -> tuple[str, list[tuple[str, str]]]:
    """Write rare terms in the question as the retrieved passages write them.

    Retrieval ignores case, but a small language model may not: asked about
    "ea", Llama 3.2 3B did not connect it with "eA  Cubic mustrain value" in
    the passage it was given, and answered "eA" correctly.  For each rare
    term whose passages use a single spelling that differs from the
    question's only in case, that spelling is put into the question given to
    the model.  Returns (question, [(typed, documentation_form), ...]).
    """
    changes = []
    for term in terms:
        pat = term_pattern([term])
        forms = Counter(m.group(1) for p in passages for m in pat.finditer(p))
        if not forms:
            continue
        doc_form, n = forms.most_common(1)[0]
        if len(forms) > 1 and n < 2 * sum(forms.values()) / 3:
            continue                      # no clear documentation spelling
        typed = {m.group(1) for m in pat.finditer(question)}
        if typed and doc_form not in typed:
            question = pat.sub(doc_form, question)
            changes.append((sorted(typed)[0], doc_form))
    return question, changes


# ── Notation expansion ───────────────────────────────────────────────────────

# Each entry: (pattern matched against the question, label shown to the
# user, terms added to the search text).  The added terms are the wording
# used in the GSAS-II documentation for the same quantity.
NOTATION: list[tuple[re.Pattern, str, str]] = [
    (re.compile(r"(?<![A-Za-z'‘’])(f\s*(''|\"|″|’’)|f\s*double\s*-?\s*prime|fdoubleprime|fpp)(?![A-Za-z])",
                re.IGNORECASE),
     "f''",
     "f'' imaginary component of the x-ray form factor anomalous dispersion "
     "resonant scattering factor Fprime"),
    (re.compile(r"(?<![A-Za-z'‘’])(f\s*('|′|’)(?!['’])|f\s*-?\s*prime|fprime|fp)(?![A-Za-z])",
                re.IGNORECASE),
     "f'",
     "f' real component of the x-ray form factor anomalous dispersion "
     "resonant scattering factor Fprime"),
    # The documentation writes "Uiso" and "Uij"; expand only other spellings.
    (re.compile(r"(?<![A-Za-z])U\s*([\(\[_{]\s*|\s+)iso\s*[\)\]}]?(?![A-Za-z])", re.IGNORECASE),
     "U(iso)",
     "Uiso isotropic displacement parameter thermal motion"),
    (re.compile(r"(?<![A-Za-z])B\s*[\(\[_{]?\s*iso\s*[\)\]}]?(?![A-Za-z])", re.IGNORECASE),
     "Biso",
     "Uiso isotropic displacement parameter thermal motion"),
    (re.compile(r"(?<![A-Za-z])U\s*([\(\[_{]\s*ij\s*[\)\]}]?|aniso)(?![A-Za-z])", re.IGNORECASE),
     "U(ij)",
     "Uij anisotropic displacement parameters"),
]


def expand_notation(question: str) -> tuple[str, list[str]]:
    """Return extra search terms for notation found in the question."""
    extras: list[str] = []
    labels: list[str] = []
    remaining = question
    for pattern, label, terms in NOTATION:
        if pattern.search(remaining):
            extras.append(terms)
            labels.append(label)
            # Blank out the match so that f'' is not also read as f'.
            remaining = pattern.sub(" ", remaining)
    return " ".join(extras), labels


# ── LLM rewriting (optional) ─────────────────────────────────────────────────

REWRITE_SYSTEM_PROMPT = """\
You rewrite questions about the GSAS-II crystallography software as search \
queries for its documentation. Correct spelling, write out crystallographic \
notation in words, and use the terms the GSAS-II documentation would use. \
Keep the meaning of the question exactly; do not add new topics. \
Reply with the rewritten query only, on a single line, with no explanation."""

MAX_REWRITE_CHARS = 300


def rewrite_enabled() -> bool:
    return os.environ.get("GSAS_QUERY_REWRITE", "").strip().lower() in {"1", "true", "yes", "on"}


def clean_rewrite(text: str) -> str:
    """Take the first non-empty line of a model reply and tidy it."""
    for line in (text or "").splitlines():
        line = line.strip().strip('"“”\'').strip()
        line = re.sub(r"^(rewritten query|query|search query)\s*:\s*", "", line, flags=re.I)
        if line:
            return line[:MAX_REWRITE_CHARS]
    return ""


# ── Putting it together ──────────────────────────────────────────────────────

@dataclass
class PreparedQuery:
    question: str                 # corrected question, passed to the LLM
    search_text: str              # text that is embedded for retrieval
    corrections: list[tuple[str, str]] = field(default_factory=list)
    notation: list[str] = field(default_factory=list)
    rewrite: str = ""

    def notes(self) -> list[str]:
        out = []
        if self.corrections:
            pairs = ", ".join(f"“{new}” (you typed “{old}”)"
                              for old, new in self.corrections)
            out.append(f"Spelling corrected: {pairs}.")
        if self.notation:
            out.append("Also searched for the documentation's wording for "
                       + ", ".join(self.notation) + ".")
        if self.rewrite:
            out.append(f"Search query rewritten as: “{self.rewrite}”.")
        return out


def prepare_query(
    question: str,
    vocab: Counter | None,
    rewriter: Callable[[str], str] | None = None,
) -> PreparedQuery:
    corrected, corrections = correct_spelling(question, vocab or Counter())
    extra, notation = expand_notation(corrected)
    rewrite = ""
    if rewriter is not None:
        try:
            rewrite = clean_rewrite(rewriter(corrected))
        except Exception:
            rewrite = ""   # rewriting is best-effort; never block the query
        if rewrite.lower() == corrected.lower():
            rewrite = ""
    search_text = " ".join(p for p in (corrected, extra, rewrite) if p)
    return PreparedQuery(corrected, search_text, corrections, notation, rewrite)


# ── Vocabulary cache ─────────────────────────────────────────────────────────

VOCAB_FILENAME = "query_vocabulary.json"


def load_or_build_vocabulary(collection, cache_dir: str | os.PathLike | None) -> Counter:
    """Vocabulary for *collection*, cached on disk keyed by the chunk count."""
    count = collection.count()
    path = Path(cache_dir) / VOCAB_FILENAME if cache_dir else None
    if path is not None and path.exists():
        try:
            data = json.loads(path.read_text())
            if data.get("chunk_count") == count:
                return Counter(data["words"])
        except (OSError, ValueError, KeyError):
            pass

    vocab: Counter = Counter()
    batch = 2000
    for offset in range(0, count, batch):
        docs = collection.get(include=["documents"], limit=batch, offset=offset)["documents"]
        vocab.update(build_vocabulary(docs))

    if path is not None:
        try:
            path.write_text(json.dumps({"chunk_count": count, "words": vocab}))
        except OSError:
            pass   # read-only data directory: keep the in-memory copy only
    return vocab
