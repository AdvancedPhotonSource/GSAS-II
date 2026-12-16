"""
Ingestion pipeline: fetch GSAS-II tutorials (HTML + PDFs),
chunk by section, embed with sentence-transformers, store in ChromaDB.
"""

import argparse
import hashlib
import io
import multiprocessing
import re
import sys
import time

from ._paths import get_chroma_path

COLLECTION_NAME = "gsasii_docs"
MAX_CHUNK_CHARS = 1200
OVERLAP_CHARS = 150
REQUEST_DELAY = 0.5
EMBED_BATCH = 32        # chunks per embedding call; bounds peak memory

# What is given to the embedding model for each passage.  Since 0.4.2 the
# page title and section heading are prepended to the passage text before it
# is embedded (the stored passage is unchanged, and queries are embedded as
# before).  On the 40-question evaluation set this raised Recall@6 from 0.850
# to 0.975, and it also improved a separately written held-out set; see
# evaluation/experiments_v042/README.md.  Stored as collection metadata so
# that passages embedded in different ways are never mixed in one index.
PASSAGE_FORMAT = "title+section"


def embedding_text(title: str, section: str, chunk: str) -> str:
    """Text given to the embedding model for one passage."""
    title, section = (title or "").strip(), (section or "").strip()
    head = f"{title} | {section}" if section and section != title else title
    return f"{head}\n{chunk}" if head else chunk

# Source pages that could not be fetched during this run (url, reason).
FAILED_SOURCES: list[tuple[str, str]] = []


def get_collection(reset: bool = False):
    import chromadb
    from ._embed import get_model_id

    client = chromadb.PersistentClient(path=get_chroma_path())
    current_model = get_model_id()

    if reset:
        try:
            client.delete_collection(COLLECTION_NAME)
            print("Dropped existing collection.")
        except Exception:
            pass
    else:
        try:
            existing = client.get_collection(COLLECTION_NAME)
        except Exception:
            existing = None
        if existing is not None and existing.count() > 0:
            stored_model = (existing.metadata or {}).get("embedding_model") or (
                "unknown (pre-dates embedding-model tracking)"
            )
            if stored_model != current_model:
                raise RuntimeError(
                    f"Existing index at {get_chroma_path()} was built with "
                    f"embedding model '{stored_model}', but the active model "
                    f"is '{current_model}'. Incrementally adding new chunks "
                    "would mix incompatible vector spaces in one collection. "
                    "Run with --reset to rebuild the index from scratch."
                )
            stored_format = (existing.metadata or {}).get("passage_format", "text only")
            if stored_format != PASSAGE_FORMAT:
                raise RuntimeError(
                    f"Existing index at {get_chroma_path()} embeds passages as "
                    f"'{stored_format}', but this version embeds them as "
                    f"'{PASSAGE_FORMAT}'. Run with --reset to rebuild the "
                    "index from scratch."
                )

    return client.get_or_create_collection(
        name=COLLECTION_NAME,
        metadata={"hnsw:space": "cosine", "embedding_model": current_model,
                  "passage_format": PASSAGE_FORMAT},
    )


def chunk_text(text: str, max_chars: int = MAX_CHUNK_CHARS, overlap: int = OVERLAP_CHARS) -> list[str]:
    """Split *text* into chunks of at most *max_chars* characters.

    Each chunk ends at a sentence boundary when one falls in the second half
    of the window, and otherwise at a word boundary.  Consecutive chunks
    overlap by about *overlap* characters, and each chunk starts at the
    beginning of a word.  (Earlier versions could start a chunk mid-word, so
    that, e.g., the tail of "area" became a chunk starting with "ea", which
    then matched queries about an unrelated parameter named "ea".)
    """
    text = re.sub(r"\s+", " ", text).strip()
    if len(text) <= max_chars:
        return [text] if text else []

    chunks = []
    start = 0
    while start < len(text):
        end = min(start + max_chars, len(text))
        if end < len(text):
            boundary = max(
                text.rfind(". ", start, end),
                text.rfind("! ", start, end),
                text.rfind("? ", start, end),
            )
            if boundary > start + max_chars // 2:
                end = boundary + 1
            else:
                space = text.rfind(" ", start, end + 1)
                if space > start + max_chars // 2:
                    end = space
        chunk = text[start:end].strip()
        if chunk:
            chunks.append(chunk)
        if end >= len(text):
            break
        # Step back by the overlap, then forward to the start of a word.
        next_start = max(end - overlap, start + 1)
        if next_start > 0 and text[next_start - 1] != " ":
            space = text.find(" ", next_start, end)
            next_start = space + 1 if space != -1 else end
        start = next_start
    return chunks


def extract_html_sections(html: str, source_title: str) -> list[dict]:
    from bs4 import BeautifulSoup, Tag
    soup = BeautifulSoup(html, "html.parser")

    for tag in soup(["script", "style", "nav", "footer", "img"]):
        tag.decompose()

    body = soup.find("body") or soup
    sections = []
    current_heading = source_title
    current_text_parts: list[str] = []
    heading_tags = {"h1", "h2", "h3", "h4"}

    def flush():
        text = " ".join(current_text_parts).strip()
        if text and len(text) > 80:
            sections.append({"heading": current_heading, "text": text})

    for elem in body.descendants:
        if not isinstance(elem, Tag):
            continue
        if elem.name in heading_tags:
            flush()
            current_heading = elem.get_text(separator=" ", strip=True)
            current_text_parts = []
        elif elem.name in {"p", "li", "td", "th", "pre", "blockquote", "dd", "dt"}:
            txt = elem.get_text(separator=" ", strip=True)
            if txt:
                current_text_parts.append(txt)

    flush()
    # count words
    # Extracts text only from the body, ignoring raw HTML code
    text = soup.body.get_text() if soup.body else soup.get_text()        
    # Split text by whitespace to count individual words
    word_count = len(text.split())
    return sections,word_count


def ingest_html_source(source: dict, collection, model):
    import requests
    url = source["url"]
    title = source["title"]
    category = source["category"]

    for i in range(4):  # repeat up to 4 times if there is a 503 error
        print(f"  Fetching: {title}\n\t({url})")
        try:
            resp = requests.get(url, timeout=30)
            resp.raise_for_status()
            break
        except Exception as e:
            print(f"  ERROR fetching {url}: {e}")
            if "503" in str(e) and i < 3:
                time.sleep(10.)
                continue
            FAILED_SOURCES.append((url, str(e)))
            return 0,0

    sections,word_count = extract_html_sections(resp.text, title)
    # Collect all unique chunks first, then embed in one batch per page.
    pending: list[tuple[str, str, dict]] = []  # (doc_id, chunk, metadata)
    seen: set[str] = set()

    for section in sections:
        chunks = chunk_text(section["text"])
        for chunk in chunks:
            doc_id = hashlib.md5(f"{url}|{section['heading']}|{chunk}".encode()).hexdigest()
            if doc_id not in seen:
                seen.add(doc_id)
                pending.append((doc_id, chunk, {
                    "url": url,
                    "title": title,
                    "section": section["heading"],
                    "category": category,
                    "source_type": "html",
                }))

    records: dict[str, tuple] = {}
    if pending:
        texts = [embedding_text(m["title"], m["section"], c) for _, c, m in pending]
        embeddings = []
        for b in range(0, len(texts), EMBED_BATCH):
            embeddings.extend(model(texts[b:b + EMBED_BATCH]))
        for (doc_id, chunk, meta), emb in zip(pending, embeddings):
            records[doc_id] = (chunk, emb, meta)

    if records:
        ids = list(records)
        docs = [v[0] for v in records.values()]
        embeddings = [v[1] for v in records.values()]
        metadatas = [v[2] for v in records.values()]
        collection.upsert(ids=ids, documents=docs, embeddings=embeddings, metadatas=metadatas)
        print(f"    -> {len(ids)} chunks stored")
        time.sleep(REQUEST_DELAY)
        return len(ids),word_count

    time.sleep(REQUEST_DELAY)
    return 0,0


def ingest_pdf_source(source: dict, collection, model):
    try:
        from pypdf import PdfReader
    except ImportError:
        print("  pypdf not installed, skipping PDF ingestion.")
        return 0

    import requests
    url = source["url"]
    title = source["title"]
    category = source["category"]

    print(f"  Fetching PDF: {title}")
    try:
        resp = requests.get(url, timeout=60)
        resp.raise_for_status()
    except Exception as e:
        print(f"  ERROR fetching PDF {url}: {e}")
        return 0

    try:
        reader = PdfReader(io.BytesIO(resp.content))
    except Exception as e:
        print(f"  ERROR parsing PDF: {e}")
        return 0

    pending_ids, pending_docs, pending_metas = [], [], []
    total_pages = len(reader.pages)
    print(f"    {total_pages} pages")

    for page_start in range(0, total_pages, 3):
        page_end = min(page_start + 3, total_pages)
        combined_text = ""
        for p in range(page_start, page_end):
            combined_text += (reader.pages[p].extract_text() or "") + "\n"

        section_label = f"Pages {page_start + 1}-{page_end}"
        for i, chunk in enumerate(chunk_text(combined_text)):
            doc_id = hashlib.md5(f"{url}|{section_label}|{i}".encode()).hexdigest()
            pending_ids.append(doc_id)
            pending_docs.append(chunk)
            pending_metas.append({
                "url": url,
                "title": title,
                "section": section_label,
                "category": category,
                "source_type": "pdf",
            })

    if pending_ids:
        embeddings = model([embedding_text(m["title"], m["section"], d)
                            for d, m in zip(pending_docs, pending_metas)])
        collection.upsert(
            ids=pending_ids,
            documents=pending_docs,
            embeddings=embeddings,
            metadatas=pending_metas,
        )
        print(f"    -> {len(pending_ids)} chunks stored")

    return len(pending_ids)


def main():
    # Make progress visible in CI logs, which are otherwise block-buffered.
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except AttributeError:
        pass
    parser = argparse.ArgumentParser(description="Ingest GSAS-II docs into ChromaDB")
    parser.add_argument("--html-only", action="store_true", help="Skip PDF ingestion")
    parser.add_argument("--reset", action="store_true", help="Drop and rebuild collection")
    parser.add_argument("--book", action="store_true",
                        help="Include Powder Diffraction Crystallography book (185 HTML pages)")
    parser.add_argument("--manual", action="store_true",
                        help="Include Programmers' Manual (24 HTML chapters)")
    args = parser.parse_args()

    from ._embed import get_embedding_function
    from .sources import get_tutorial_sources
    from .sources import HOME_SOURCES, HELP_SOURCES, TUTORIAL_SOURCES
    from .sources import READTHEDOCS_SOURCES, get_book_sources

    print("Loading embedding model...")
    model = get_embedding_function()

    print(f"ChromaDB path: {get_chroma_path()}")
    collection = get_collection(reset=args.reset)

    print("Fetching tutorial list from GSAS-II repository…")
    tutorial_sources = get_tutorial_sources()
    print(f"  {len(tutorial_sources)} tutorials found. ({len(TUTORIAL_SOURCES)} in hard-coded list)")

    #total_chunks = 0
    total_words = 0

    # add a notes to distinguish information sources
    # W: Web; T: Tutorial; M: Manual; (Help pages & Book already tagged.)
    for i in HOME_SOURCES:
        if 'title' in i:
            i['title'] += ' (W)'

    for i in tutorial_sources:
        if 'title' in i:
            i['title'] += ' (T)'
    
    html_sources = [HOME_SOURCES, HELP_SOURCES, tutorial_sources]
    if args.manual:
        for i in READTHEDOCS_SOURCES:
            if 'title' in i:
                i['title'] += ' (M)'

        print(f"  Adding Programmers' manual ({len(READTHEDOCS_SOURCES)} HTML pages)")
        html_sources = html_sources + [READTHEDOCS_SOURCES]
    if args.book:
        html_sources = html_sources + [get_book_sources()]

    print("\n=== Ingesting HTML pages ===")
    for pagelist in html_sources:
        source_chunks = 0
        source_words = 0
        title = ''
        for source in pagelist:
            if type(source) is str:
                title = source
                print(f"\n*** processing {source}")
                continue
            chunks,words = ingest_html_source(source, collection, model)
            source_chunks += chunks
            source_words += words
            #total_chunks += chunks
            total_words += words
        print(f"Totals for {title}: words={source_words}, chunks={source_chunks}")
    if not args.html_only:
        print("\n=== Ingesting PDFs ===")
        from .sources import PDF_SOURCES
        for source in PDF_SOURCES:
            chunks = ingest_pdf_source(source, collection, model)
            #total_chunks += chunks

    print("\nDone."+
              f"\n\tTotal words processed: {total_words}"+
              f"\n\tTotal chunks in collection: {collection.count()}")
    if FAILED_SOURCES:
        print(f"\nWARNING: {len(FAILED_SOURCES)} source page(s) could not be "
              "fetched and are missing from the index; check whether they "
              "have moved and update sources.py:")
        for url, reason in FAILED_SOURCES:
            print(f"  {url}\n      {reason}")


if __name__ == "__main__":
    multiprocessing.freeze_support()
    main()
