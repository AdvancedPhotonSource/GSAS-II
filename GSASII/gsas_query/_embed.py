"""Embedding model for Query-GSAS-II.

Default: nomic-ai/nomic-embed-text-v1.5 via onnxruntime + tokenizers (no
fastembed, no PyTorch). The quantized ONNX model (~110 MB) is downloaded
once to the GSAS-II data directory and reused on every subsequent launch.
It was selected after benchmarking several candidate embedding models
against deployment requirements for government facilities (fully local,
no external API dependency); see evaluation/EVALUATION_CASE_STUDY.md for
the comparison. It keeps the same 768-dimensional output as prior models
used in this project, so downstream dimension-dependent code is unaffected.

nomic-embed-text-v1.5 requires task-specific prefixes on raw text before
encoding ("search_document: " / "search_query: "); embed_query() applies
the query prefix, __call__() applies the document prefix.

Override: set GSAS_QUERY_EMBED_MODEL=minilm to use chromadb's built-in
all-MiniLM-L6-v2 (no download required, lower retrieval quality).

get_model_id() returns a short identifier for whichever model is active;
it is stored as ChromaDB collection metadata at ingest time and checked
on load (see rag._get_collection) so that a collection built with a
different embedding model is never silently queried with mismatched
vectors.
"""

import os
import urllib.request
from functools import lru_cache
from pathlib import Path

from ._paths import get_data_dir

_NOMIC_MODEL = "nomic-ai/nomic-embed-text-v1.5"

# Files fetched on first use; keyed by local filename → remote URL.
# Nomic's own repo hosts both the quantized ONNX (~110 MB) and the tokenizer.
_MODEL_FILES = {
    "model.onnx": (
        "https://huggingface.co/nomic-ai/nomic-embed-text-v1.5"
        "/resolve/main/onnx/model_quantized.onnx"
    ),
    "tokenizer.json": (
        "https://huggingface.co/nomic-ai/nomic-embed-text-v1.5"
        "/resolve/main/tokenizer.json"
    ),
}


def get_model_dir() -> Path:
    d = get_data_dir() / "models" / "nomic-embed-text-v1.5"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _download_model(model_dir: Path) -> None:
    print(f"Downloading {_NOMIC_MODEL} ONNX model (~110 MB, one-time download)...")
    for filename, url in _MODEL_FILES.items():
        dest = model_dir / filename
        if dest.exists():
            continue
        print(f"  {filename} ...", end="", flush=True)
        tmp = dest.with_suffix(".tmp")
        try:
            urllib.request.urlretrieve(url, tmp)
            tmp.rename(dest)
            print(" done")
        except Exception as exc:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(
                f"Could not download {filename} from {url}: {exc}\n"
                "Check your internet connection or pre-populate "
                f"{model_dir} for offline deployments."
            ) from exc


class _OnnxNomicWrapper:
    """onnxruntime + tokenizers embedding wrapper, ChromaDB-compatible."""

    _QUERY_PREFIX = "search_query: "
    _DOCUMENT_PREFIX = "search_document: "

    def __init__(self, model_dir: Path):
        import numpy as np
        import onnxruntime as rt
        from tokenizers import Tokenizer

        self._np = np

        tok = Tokenizer.from_file(str(model_dir / "tokenizer.json"))
        if hasattr(tok, "enable_padding"):      # tokenizers < 1.0
            tok.enable_padding()                # [PAD], id 0
            tok.enable_truncation(max_length=512)
            self._tok = tok
        else:                                   # tokenizers >= 1.0
            # GSAS-II installs chromadb, which accepts tokenizers 1.0, so
            # both APIs must work.  Padding() defaults to [PAD], id 0.
            from tokenizers import Padding, Truncation
            tok.padding = Padding()
            tok.truncation = Truncation(max_length=512)
            self._tok = tok.compile()

        opts = rt.SessionOptions()
        opts.inter_op_num_threads = 1
        opts.intra_op_num_threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
        self._sess = rt.InferenceSession(
            str(model_dir / "model.onnx"),
            sess_options=opts,
            providers=["CPUExecutionProvider"],
        )
        self._has_token_type = any(
            inp.name == "token_type_ids" for inp in self._sess.get_inputs()
        )

    def _embed(self, texts: list[str]) -> list[list[float]]:
        np = self._np
        encodings = self._tok.encode_batch(texts)
        ids  = np.array([e.ids            for e in encodings], dtype=np.int64)
        mask = np.array([e.attention_mask for e in encodings], dtype=np.int64)

        feeds: dict = {"input_ids": ids, "attention_mask": mask}
        if self._has_token_type:
            feeds["token_type_ids"] = np.zeros_like(ids)

        last_hidden = self._sess.run(None, feeds)[0]   # (B, L, 768)

        # Mean pool over non-padding tokens, then L2-normalise.
        fmask = mask[:, :, np.newaxis].astype(np.float32)
        emb   = (last_hidden * fmask).sum(axis=1) / fmask.sum(axis=1).clip(1e-12)
        emb  /= np.linalg.norm(emb, axis=1, keepdims=True).clip(1e-12)

        return emb.tolist()

    def __call__(self, input: list[str]) -> list[list[float]]:
        """Embed document/chunk text (ingestion). Applies the document prefix."""
        return self._embed([self._DOCUMENT_PREFIX + t for t in input])

    def embed_query(self, text: str) -> list[float]:
        """Embed a user question (retrieval). Applies the query prefix."""
        return self._embed([self._QUERY_PREFIX + text])[0]


@lru_cache(maxsize=1)
def get_embedding_function():
    """Return the configured embedding function (cached after first call)."""
    if os.environ.get("GSAS_QUERY_EMBED_MODEL") == "minilm":
        from chromadb.utils.embedding_functions import DefaultEmbeddingFunction
        return DefaultEmbeddingFunction()

    model_dir = get_model_dir()
    missing = [f for f in _MODEL_FILES if not (model_dir / f).exists()]
    if missing:
        _download_model(model_dir)
    return _OnnxNomicWrapper(model_dir)


def get_model_id() -> str:
    """Short identifier for the currently configured embedding model.

    Stored as ChromaDB collection metadata at ingest time and checked on
    load, so a collection built with a different model is never silently
    queried with incompatible vectors.
    """
    if os.environ.get("GSAS_QUERY_EMBED_MODEL") == "minilm":
        return "minilm"
    return "nomic-embed-text-v1.5"
