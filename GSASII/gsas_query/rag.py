"""
RAG engine: query ChromaDB, retrieve relevant chunks, generate answer.

Backend selection (in priority order):
  1. If ``LLM_BACKEND`` env var is set explicitly, it is always honoured.
  2. If ``LLM_BACKEND`` is not set and ``llama_cpp`` (llama-cpp-python) is
     importable, the llama_cpp backend is selected automatically.
  3. Otherwise the default is ``ollama``.

Supported LLM_BACKEND values:
  "ollama"     — local Ollama server, fully on-premises
  "anthropic"  — Anthropic Claude API (requires ANTHROPIC_API_KEY)
  "llama_cpp"  — in-process llama-cpp-python (requires LLAMA_CPP_MODEL path)
  "retrieval"  — no LLM; returns raw matched chunks (offline / testing)
"""

import os
import re
from functools import lru_cache

import chromadb

from ._embed import get_embedding_function
from ._paths import get_chroma_path
from . import _query

COLLECTION_NAME = "gsasii_docs"
TOP_K = 6
FETCH_K = 30  # over-fetch then deduplicate by URL to maximise source diversity

SYSTEM_PROMPT = """\
You are an expert assistant for GSAS-II (General Structure Analysis System-II), \
crystallographic analysis software developed at Argonne National Laboratory.

You answer questions using the GSAS-II tutorials, help manual, and documentation \
provided as context. Your users are crystallographers, materials scientists, and \
physicists who need precise, actionable answers.

Guidelines:
- Be specific and technical. Use proper crystallographic terminology.
- When a question involves a step-by-step procedure, preserve the numbered steps.
- Each context section is numbered [1], [2], etc. Cite sources inline as you write \
  by inserting the section number in brackets, e.g. "... [2]." for a statement \
  taken from section [2]. \
  Place the citation immediately after the sentence or clause it supports. Do NOT add \
  a separate references section at the end. Do NOT reproduce the raw "[Source: ...]" \
  labels from the context — use only numeric markers such as [1], [2].
- If the provided context does not contain enough information to answer, say so clearly \
  and suggest which tutorial might cover the topic.
- Do not fabricate parameter names, menu paths, or file formats.
"""


@lru_cache(maxsize=1)
def _get_collection() -> chromadb.Collection:
    client = chromadb.PersistentClient(path=get_chroma_path())
    collection = client.get_or_create_collection(COLLECTION_NAME)

    if collection.count() > 0:
        from ._embed import get_model_id
        current_model = get_model_id()
        stored_model = (collection.metadata or {}).get("embedding_model")
        if stored_model != current_model:
            raise RuntimeError(
                f"The index at {get_chroma_path()} was built with embedding "
                f"model '{stored_model or 'unknown (pre-dates embedding-model tracking)'}', "
                f"but the active model is '{current_model}'. Queries would be "
                "embedded in a different vector space than the stored "
                "documents, producing meaningless results. Run "
                "`gsas2-query --setup --reset` to rebuild the index."
            )

    return collection


@lru_cache(maxsize=1)
def _get_vocabulary():
    """Vocabulary of the indexed documentation, for query spelling correction."""
    collection = _get_collection()
    if collection.count() == 0:
        return None
    return _query.load_or_build_vocabulary(collection, get_chroma_path())


def _retrieve(question: str) -> tuple[str, list[dict], dict[str, dict], list[str]]:
    collection = _get_collection()

    if collection.count() == 0:
        return "", [], {}, []

    ef = get_embedding_function()
    embed_query = getattr(ef, "embed_query", None)
    embedding = embed_query(question) if embed_query else ef([question])[0]
    fetch_k = min(FETCH_K, collection.count())
    results = collection.query(
        query_embeddings=[embedding],
        n_results=fetch_k,
        include=["documents", "metadatas", "distances"],
    )

    # URL-diversity dedup: keep only the best-scoring chunk per unique URL,
    # then take top TOP_K. Prevents a single page (e.g. tutorials.html) from
    # filling multiple result slots with similar content.
    raw_docs = results["documents"][0]
    raw_metas = results["metadatas"][0]
    raw_dists = results["distances"][0]

    seen_urls: dict[str, int] = {}  # url -> index of best (lowest dist) chunk
    ordered_indices: list[int] = []
    for idx, (meta, dist) in enumerate(zip(raw_metas, raw_dists)):
        url = meta.get("url", "")
        if url not in seen_urls:
            seen_urls[url] = idx
            ordered_indices.append(idx)
        # lower distance = better; first occurrence is always the best since
        # ChromaDB returns results sorted by ascending distance
    top_indices = ordered_indices[:TOP_K]

    raw_docs, raw_metas = _select_passages(
        question, embedding, collection, top_indices, list(raw_docs), list(raw_metas))
    raw_docs = _add_same_page_passages(top_indices, raw_docs, raw_metas)

    # Normalise distances within the selected set
    selected_dists = [raw_dists[i] for i in top_indices]
    min_d = min(selected_dists) if selected_dists else 0.0
    max_d = max(selected_dists) if selected_dists else 1.0
    span = (max_d - min_d) or 1.0

    context_parts = []
    citations: dict[str, dict] = {}
    sources = []
    seen_sources: set = set()
    chunk_texts: list[str] = []

    for i, idx in enumerate(top_indices, start=1):
        doc = raw_docs[idx]
        meta = raw_metas[idx]
        dist = raw_dists[idx]
        context_parts.append(
            f"[{i}] [Source: {meta['title']} | Section: {meta['section']}]\n{doc}"
        )
        relevance = round((max_d - dist) / span, 3)   # 1.0 = best, 0.0 = weakest
        citations[str(i)] = {
            "title": meta["title"],
            "section": meta["section"],
            "url": meta["url"],
            "relevance": relevance,
        }
        chunk_texts.append(doc)
        source_key = (meta["url"], meta["section"])
        if source_key not in seen_sources:
            seen_sources.add(source_key)
            sources.append({
                "title": meta["title"],
                "section": meta["section"],
                "url": meta["url"],
                "category": meta.get("category", ""),
                "relevance": relevance,
            })

    context = "\n\n---\n\n".join(context_parts)
    return context, sources, citations, chunk_texts


def _add_same_page_passages(top_indices, docs, metas):
    """Give the best-matching page a second passage when one ranks highly.

    Keeping one chunk per page can drop a passage that matches the question
    better than other pages do.  A help page often describes a feature in one
    section and how to use it in another (e.g. "Debye Diffuse Scattering" and
    "Actions:" on the background page), and the question asks for both.  If
    another chunk from the top-ranked page is among the first TOP_K
    candidates, it is appended to that page's passage.  Only the top page is
    extended, to limit the added prompt length.  The set and order of
    retrieved pages, and so the citations, are unchanged.
    """
    docs = list(docs)
    if not top_indices:
        return docs
    i = top_indices[0]
    url = metas[i].get("url", "")
    for j in range(min(TOP_K, len(docs))):
        if j != i and metas[j].get("url", "") == url and docs[j] != docs[i]:
            # No label: a 3B model read "section: Actions:" as a window name.
            docs[i] = f"{docs[i]}\n\n{docs[j]}"
            break
    return docs


def _select_passages(question, embedding, collection, top_indices, docs, metas):
    """Choose which passage represents each retrieved page.

    Pages are ranked by their best-matching chunk, and one chunk per page is
    passed to the model.  When the question contains a distinctive term
    (e.g. a parameter name such as "eA") that the page contains but its
    best-matching chunk does not, the page is represented instead by its
    most similar chunk that does contain the term.  The set and order of
    retrieved pages are unchanged; only the passage shown for a page can be.
    """
    try:
        vocab = _get_vocabulary()
    except Exception:
        return docs, metas
    terms = _query.rare_terms(question, vocab)
    pattern = _query.term_pattern(terms)
    if pattern is None:
        return docs, metas

    import numpy as np
    q = np.asarray(embedding, dtype=float)
    q = q / (np.linalg.norm(q) or 1.0)
    for idx in top_indices:
        if pattern.search(docs[idx]):
            continue
        url = metas[idx].get("url", "")
        page = collection.get(where={"url": url},
                              include=["documents", "metadatas", "embeddings"])
        best = None
        for doc, meta, emb in zip(page["documents"], page["metadatas"], page["embeddings"]):
            found = {m.lower() for m in pattern.findall(doc)}
            if not found:
                continue
            e = np.asarray(emb, dtype=float)
            sim = float(e @ q) / (np.linalg.norm(e) or 1.0)
            key = (len(found), sim)
            if best is None or key > best[0]:
                best = (key, doc, meta)
        if best is not None:
            docs[idx], metas[idx] = best[1], best[2]
    return docs, metas


def _build_messages(question: str, context: str, history: list[dict]) -> list[dict]:
    messages = []
    for turn in history[-6:]:
        if turn.get("role") in {"user", "assistant"}:
            messages.append({"role": turn["role"], "content": turn["content"]})

    user_content = (
        f"Context from GSAS-II documentation:\n\n{context}\n\n"
        f"---\n\nQuestion: {question}"
        if context
        else question
    )
    messages.append({"role": "user", "content": user_content})
    return messages


def _effective_backend() -> str:
    """Return the backend to use.

    Priority:
      1. ``LLM_BACKEND`` env var when explicitly set.
      2. ``llama_cpp`` when llama-cpp-python is importable and LLM_BACKEND unset.
      3. ``ollama`` as the final default.
    """
    env_backend = os.environ.get("LLM_BACKEND", "").strip().lower()
    if env_backend:
        return env_backend
    try:
        import llama_cpp  # noqa: F401
        return "llama_cpp"
    except ImportError:
        pass
    return "ollama"


def _answer_anthropic(messages: list[dict], system: str = SYSTEM_PROMPT,
                      max_tokens: int = 1500) -> str:
    import anthropic
    client = anthropic.Anthropic(api_key=os.environ["ANTHROPIC_API_KEY"])
    response = client.messages.create(
        model=os.environ.get("ANTHROPIC_MODEL", "claude-sonnet-4-6"),
        max_tokens=max_tokens,
        system=system,
        messages=messages,
    )
    return response.content[0].text


@lru_cache(maxsize=1)
def _get_llama(model_path: str, n_ctx: int):
    from llama_cpp import Llama
    # Offload all layers to the GPU when llama-cpp was built with GPU support
    # (Metal on Apple silicon, CUDA, ...); builds without it ignore this and
    # run on the CPU.  On an M1 Max this cut a typical answer from ~27 s to
    # ~6 s.  Set LLAMA_CPP_N_GPU_LAYERS=0 to force CPU-only inference.
    n_gpu_layers = int(os.environ.get("LLAMA_CPP_N_GPU_LAYERS", "-1"))
    kwargs = {}
    # Flash attention speeds up reading the prompt (the six passages): on an
    # M1 Max, text appeared 3.4 s sooner on the CPU and generation was ~15%
    # faster on the GPU.  Older llama-cpp-python releases lack the option.
    # Set LLAMA_CPP_FLASH_ATTN=0 to turn it off.
    if os.environ.get("LLAMA_CPP_FLASH_ATTN", "1") != "0":
        import inspect
        if "flash_attn" in inspect.signature(Llama.__init__).parameters:
            kwargs["flash_attn"] = True
    return Llama(model_path=model_path, n_ctx=n_ctx,
                 n_gpu_layers=n_gpu_layers, verbose=False, **kwargs)


def _answer_llama_cpp(messages: list[dict], system: str = SYSTEM_PROMPT,
                      max_tokens: int | None = None, on_token=None) -> str:
    model_path = os.environ.get("LLAMA_CPP_MODEL", "").strip()
    if not model_path:
        raise RuntimeError(
            "LLAMA_CPP_MODEL is not set. "
            "Set it to the path of a GGUF model file, e.g. "
            "LLAMA_CPP_MODEL=/path/to/model.gguf"
        )
    n_ctx = int(os.environ.get("LLAMA_CPP_N_CTX", "4096"))
    # Cap at 800 tokens for small models to prevent repetition loops.
    if max_tokens is None:
        max_tokens = int(os.environ.get("LLAMA_CPP_MAX_TOKENS", "800"))
    llm = _get_llama(model_path, n_ctx)
    full_messages = [{"role": "system", "content": system}] + messages
    if on_token is None:
        response = llm.create_chat_completion(messages=full_messages, max_tokens=max_tokens)
        return response["choices"][0]["message"]["content"]
    parts = []
    for event in llm.create_chat_completion(messages=full_messages,
                                            max_tokens=max_tokens, stream=True):
        piece = event["choices"][0]["delta"].get("content")
        if piece:
            parts.append(piece)
            on_token(piece)
    return "".join(parts)


def _ollama_url() -> str:
    return os.environ.get("OLLAMA_URL", "http://localhost:11434")


def _installed_ollama_models() -> list[str]:
    import httpx
    resp = httpx.get(f"{_ollama_url()}/api/tags", timeout=5)
    resp.raise_for_status()
    data = resp.json() or {}
    return [m.get("name", "") for m in data.get("models", []) if m.get("name")]


def _choose_ollama_model() -> str:
    preferred = os.environ.get("OLLAMA_MODEL", "").strip()
    models = _installed_ollama_models()

    if not models:
        raise RuntimeError(
            "No Ollama models are installed. Run e.g. "
            "`ollama pull llama3.1:8b` or `ollama pull llama3.2:3b`."
        )

    if preferred:
        if preferred in models:
            return preferred
        raise RuntimeError(
            f"OLLAMA_MODEL='{preferred}' is not installed. "
            f"Available models: {', '.join(models)}"
        )

    for candidate in ("llama3.1:8b", "llama3", "llama3.2:3b"):
        if candidate in models:
            return candidate

    return models[0]


def _answer_ollama(messages: list[dict], system: str = SYSTEM_PROMPT,
                   max_tokens: int | None = None, on_token=None) -> str:
    import httpx
    ollama_url = _ollama_url()
    ollama_model = _choose_ollama_model()

    full_messages = [{"role": "system", "content": system}] + messages
    payload = {"model": ollama_model, "messages": full_messages,
               "stream": on_token is not None}
    if max_tokens is not None:
        payload["options"] = {"num_predict": max_tokens}
    if on_token is not None:
        import json
        parts = []
        try:
            with httpx.stream("POST", f"{ollama_url}/api/chat", json=payload,
                              timeout=120) as resp:
                resp.raise_for_status()
                for line in resp.iter_lines():
                    if not line:
                        continue
                    data = json.loads(line)
                    piece = (data.get("message") or {}).get("content")
                    if piece:
                        parts.append(piece)
                        on_token(piece)
                    if data.get("done"):
                        break
        except httpx.HTTPStatusError as e:
            raise RuntimeError(f"Ollama API error: {e}") from e
        return "".join(parts)
    try:
        resp = httpx.post(
            f"{ollama_url}/api/chat",
            json=payload,
            timeout=120,
        )
        resp.raise_for_status()
    except httpx.HTTPStatusError as e:
        detail = ""
        try:
            detail = f" | Response: {e.response.text}"
        except Exception:
            pass
        raise RuntimeError(f"Ollama API error: {e}{detail}") from e
    return resp.json()["message"]["content"]


def answer_question(question: str, history: list[dict], on_token=None) -> dict:
    """Main entry point: returns {answer, sources, citations, backend}.

    If *on_token* is given, it is called with each piece of text as the
    language model generates it (llama-cpp and Ollama backends), so that an
    interface can show the answer as it is written.  The streamed text is a
    draft: citation markers are attached only once the answer is complete,
    so the returned answer should replace it.
    """
    if not question.strip():
        return {"answer": "Please enter a question.", "sources": [], "citations": {}, "backend": ""}

    backend = _effective_backend()
    rewriter = None
    if _query.rewrite_enabled() and backend != "retrieval":
        rewriter = lambda q: _call_backend(
            backend, [{"role": "user", "content": q}],
            system=_query.REWRITE_SYSTEM_PROMPT, max_tokens=80)
    try:
        vocab = _get_vocabulary()
    except Exception:
        vocab = None   # correction is best-effort; never block the query
    prepared = _query.prepare_query(question, vocab, rewriter)
    question = prepared.question
    notes = prepared.notes()

    context, sources, citations, chunk_texts = _retrieve(prepared.search_text)

    if not context:
        return {
            "answer": (
                "The knowledge base is empty. Run `gsas2-query --setup` "
                "to index the GSAS-II documentation."
            ),
            "sources": [],
            "citations": {},
            "backend": "",
        }

    if backend == "retrieval":
        answer = (
            "Most relevant sections (no LLM synthesis — install llama-cpp-python, "
            "Ollama, or set LLM_BACKEND=anthropic for generated answers):\n\n" + context
        )
        return {"answer": _with_notes(answer, notes), "sources": sources,
                "citations": citations, "backend": backend, "query_notes": notes}

    # Give the model rare terms as the documentation writes them ("eA",
    # not "ea"); retrieval ignores case, but a small model may not.
    question, case_changes = _query.match_documentation_case(
        question, _query.rare_terms(question, vocab), chunk_texts)
    if case_changes:
        notes = notes + ["Read " + ", ".join(f"“{a}” as the documentation's “{b}”"
                                             for a, b in case_changes) + "."]

    messages = _build_messages(question, context, history)

    answer = _call_backend(backend, messages, on_token=on_token)

    # Small models sometimes copy a placeholder such as "[N]" instead of a
    # number; drop it so the injector below can attach a real citation.
    answer = re.sub(r"\s?\[[Nn]\]", "", answer)
    answer = _normalize_step_markers(answer)
    answer = _inject_citations(answer, chunk_texts)
    answer, citations = _renumber_by_appearance(answer, citations)
    return {"answer": _with_notes(answer, notes), "sources": sources,
            "citations": citations, "backend": backend, "query_notes": notes}


def _call_backend(backend: str, messages: list[dict], on_token=None, **kwargs) -> str:
    if backend == "llama_cpp":
        return _answer_llama_cpp(messages, on_token=on_token, **kwargs)
    if backend == "ollama":
        return _answer_ollama(messages, on_token=on_token, **kwargs)
    return _answer_anthropic(messages, **kwargs)   # not streamed


def _with_notes(answer: str, notes: list[str]) -> str:
    """Prefix the answer with what was changed in the query, if anything."""
    if not notes:
        return answer
    return "\n".join(f"*{n}*" for n in notes) + "\n\n" + answer


def _normalize_step_markers(answer: str) -> str:
    """Rewrite line-leading "[N] " step numbers as "N. ".

    Models often number steps as "[1] ...", which the renumbering pass would
    otherwise treat as citation markers and reorder.
    """
    import re
    return re.sub(r'(?m)^(\s*)\[(\d+)\]\s+', r'\1\2. ', answer)


def _renumber_by_appearance(answer: str, citations: dict) -> tuple[str, dict]:
    """Renumber [N] markers so citations are sequential in order of first appearance.

    The injector assigns numbers by relevance rank, so [4] may appear before [2]
    in the text. This makes citations appear in order: first cited = [1], etc.
    Sources not cited inline are appended at the end of the new citations dict
    (for the bibliography) but get no inline marker.
    """
    import re

    # Walk the text to get first-appearance order of each cited number
    appeared: list[str] = []
    seen: set[str] = set()
    for m in re.finditer(r'\[(\d+)\]', answer):
        k = m.group(1)
        if k in citations and k not in seen:
            appeared.append(k)
            seen.add(k)

    # Append any retrieved-but-uncited chunks (for full bibliography)
    for k in sorted(citations, key=int):
        if k not in seen:
            appeared.append(k)

    # old key → new sequential key
    old_to_new = {old: str(i + 1) for i, old in enumerate(appeared)}

    # Rewrite [N] markers in the answer text
    new_answer = re.sub(
        r'\[(\d+)\]',
        lambda m: f'[{old_to_new.get(m.group(1), m.group(1))}]',
        answer,
    )

    # Rebuild citations dict in new order
    new_citations = {old_to_new[k]: citations[k] for k in appeared}
    return new_answer, new_citations


def _inject_citations(answer: str, chunk_texts: list[str]) -> str:
    """Inject [N] citation markers inline using keyword overlap with context chunks.

    Small models (3B) rarely cite more than one source. This post-processor
    scans each substantive line, finds the best-matching context chunk by
    content-word overlap, and appends [N] if not already present. Requires at
    least 4 shared content words (≥4 chars) to avoid spurious matches.
    """
    import re

    # Pre-compute content-word sets for each chunk (1-indexed)
    _STOP = {"gsas", "gsasii", "that", "with", "this", "from", "will", "have",
             "your", "then", "they", "each", "also", "been", "used", "when"}

    def content_words(text: str) -> set[str]:
        return {w for w in re.findall(r'\b[a-zA-Z]{4,}\b', text.lower())
                if w not in _STOP}

    chunk_word_sets = [content_words(t) for t in chunk_texts]

    def best_chunk_for(line: str) -> int | None:
        lwords = content_words(line)
        if len(lwords) < 5:
            return None
        best_score = 3  # minimum overlap threshold
        best_n = None
        for n, cwords in enumerate(chunk_word_sets, start=1):
            score = len(lwords & cwords)
            if score > best_score:
                best_score = score
                best_n = n
        return best_n

    lines = answer.split('\n')
    result = []
    for line in lines:
        stripped = line.strip()
        # Skip: already cited, blank, bullet markers alone, or very short
        if (not stripped
                or re.search(r'\[\d+\]', stripped)
                or len(stripped) < 40):
            result.append(line)
            continue
        n = best_chunk_for(stripped)
        if n is not None:
            result.append(line.rstrip() + f' [{n}]')
        else:
            result.append(line)
    return '\n'.join(result)
