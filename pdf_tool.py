#!/usr/bin/env python
"""
pdf_tool.py - token-efficient, agent-safe PDF lookup for LLM agents.

Setup (once):
    .venv\\Scripts\\python.exe -m pip install pymupdf

Environment (optional):
    PDF_TOOL_ROOT   Allowed root directory for PDF access (default: script's directory)
    PDF_TOOL_CACHE  Central cache directory (default: <PDF_TOOL_ROOT>/.pdf_cache)

Usage (all page numbers are 1-indexed PDF page indices):
    pdf_tool.py search <dir_or_pdf> "keyword [more words]" [--max 12] [--width 90]
    pdf_tool.py toc    <file.pdf> [--depth 2] [--max-entries 80]
    pdf_tool.py pages  <file.pdf> <start> [end] [--max-chars 6000]
"""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile

try:
    import pymupdf as fitz  # modern import name
except ImportError:
    try:
        import fitz  # older PyMuPDF versions
    except ImportError:
        sys.exit("PyMuPDF missing. Run: .venv\\Scripts\\python.exe -m pip install pymupdf")

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# Bump whenever clean() or strip_repeated_edges() changes
CACHE_VERSION = 1

# Anchor ROOT to script directory (adjust to .parent.parent if script lives in scripts/)
SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("PDF_TOOL_ROOT", SCRIPT_DIR)).resolve()
CACHE_DIR = Path(os.environ.get("PDF_TOOL_CACHE", ROOT / ".pdf_cache")).resolve()

# Security & context-window limits
MAX_PAGES = 5
MAX_SEARCH_HITS = 25
MIN_WIDTH, MAX_WIDTH = 10, 200
MAX_CHARS_LIMIT = 12000
MAX_TOC_ENTRIES = 80
MIN_DPI, MAX_DPI = 72, 300
SKIP_DIRS = {".pdf_cache", ".git", ".venv", "venv", "node_modules", "__pycache__"}

# Pre-compiled regexes & targeted normalization (avoids NFKC so m², µ, Ω, ± stay intact)
RE_ANSI = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")
RE_CTRL = re.compile(
    r"[\x00-\x08\x0b\x0c\x0e-\x1f\x7f\u200b-\u200f\u202a-\u202e\u2060-\u206f\ufeff]"
)
RE_DEHYPHEN = re.compile(r"([a-z])-\n([a-z])")  # protects part numbers; may join split compounds
RE_HSPACE = re.compile(r"[ \t]+")
RE_BLANKLINES = re.compile(r"\n{3,}")
RE_WS = re.compile(r"\s+")
RE_DIGITS = re.compile(r"\d+")
RE_CLOSE_TAG = re.compile(r"</\s*pdf_content", re.IGNORECASE)

CHAR_NORM = str.maketrans({
    "\u00ad": "",    # soft hyphen
    "\u00a0": " ",   # non-breaking space
    "\u2007": " ",   # figure space
    "\u202f": " ",   # narrow no-break space
    "\u2212": "-",   # Unicode minus
    "\u2010": "-",   # hyphen
    "\u2011": "-",   # non-breaking hyphen
    "\u2013": "-",   # en-dash (common in spec ranges like -40–85 °C)
    "\ufb00": "ff",
    "\ufb01": "fi",
    "\ufb02": "fl",
    "\ufb03": "ffi",
    "\ufb04": "ffl",
})


def safe_path(raw: str, must_be_pdf: bool = True) -> Path:
    """Resolve path and enforce containment within ROOT."""
    p = Path(raw)
    if not p.is_absolute():
        # Try CWD first, then fall back to ROOT-relative
        cand = p.resolve()
        p = cand if cand.exists() else (ROOT / p).resolve()
    else:
        p = p.resolve()
    if not p.is_relative_to(ROOT):
        sys.exit(f"Access denied: path is outside allowed root ({ROOT}).")
    if not p.exists():
        sys.exit(f"Not found: {raw}")
    if must_be_pdf and (not p.is_file() or p.suffix.lower() != ".pdf"):
        sys.exit("Only .pdf files are allowed.")
    return p


def rel_label(p: Path) -> str:
    try:
        return str(p.relative_to(ROOT))
    except ValueError:
        return p.name


def clean(text: str) -> str:
    """Normalize PDF quirks and strip control/hidden chars while keeping line structure."""
    text = text.translate(CHAR_NORM)
    text = RE_ANSI.sub("", text)
    text = RE_CTRL.sub("", text)
    text = RE_DEHYPHEN.sub(r"\1\2", text)
    text = RE_HSPACE.sub(" ", text)
    text = RE_BLANKLINES.sub("\n\n", text)
    return text.strip()


def wrap_untrusted(source: str, body: str) -> str:
    """Wrap extracted PDF text in a neutralized untrusted-data tag."""
    safe_src = source.replace('"', "'")
    safe_body = RE_CLOSE_TAG.sub(r"<\/pdf_content", body)
    return f'<pdf_content source="{safe_src}">\n{safe_body}\n</pdf_content>'


def open_pdf(pdf: Path):
    """Open a PDF strictly as PDF and reject password-protected files."""
    doc = fitz.open(pdf, filetype="pdf")
    if doc.needs_pass:
        doc.close()
        raise ValueError("encrypted/password-protected PDF")
    return doc


def extract_page(page, page_num: int) -> str:
    """Extract sorted page text and flag scanned/image-only pages."""
    txt = clean(page.get_text("text", sort=True))
    if len(txt) < 20 and page.get_images():
        note = f"[p.{page_num}: scanned/image-only page - no extractable text]"
        return f"{txt}\n{note}".strip() if txt else note
    return txt


def strip_repeated_edges(pages: list[str]) -> list[str]:
    """Remove boilerplate headers/footers repeated across >=50% of pages."""
    if len(pages) < 4:
        return pages

    def norm(line: str) -> str:
        return RE_DIGITS.sub("#", line.strip())

    top_counts: Counter[str] = Counter()
    bot_counts: Counter[str] = Counter()
    split_pages = [p.splitlines() for p in pages]

    for lines in split_pages:
        non_empty = [ln for ln in lines if ln.strip()]
        for ln in non_empty[:2]:
            if len(ln) <= 120:
                top_counts[norm(ln)] += 1
        for ln in non_empty[-2:]:
            if len(ln) <= 120:
                bot_counts[norm(ln)] += 1

    threshold = max(3, int(len(pages) * 0.5))
    repeated_top = {k for k, v in top_counts.items() if v >= threshold}
    repeated_bot = {k for k, v in bot_counts.items() if v >= threshold}
    if not repeated_top and not repeated_bot:
        return pages

    cleaned = []
    for lines in split_pages:
        start, end = 0, len(lines)
        for _ in range(2):
            while start < end and not lines[start].strip():
                start += 1
            if start < end and len(lines[start]) <= 120 and norm(lines[start]) in repeated_top:
                start += 1
            else:
                break
        for _ in range(2):
            while end > start and not lines[end - 1].strip():
                end -= 1
            if end > start and len(lines[end - 1]) <= 120 and norm(lines[end - 1]) in repeated_bot:
                end -= 1
            else:
                break
        cleaned.append("\n".join(lines[start:end]).strip())
    return cleaned


def _cache_file(pdf: Path) -> Path:
    digest = hashlib.sha256(str(pdf.resolve()).encode("utf-8")).hexdigest()[:16]
    return CACHE_DIR / f"{pdf.stem}_{digest}.json"


def _file_sig(pdf: Path) -> tuple[int, int]:
    st = pdf.stat()
    return st.st_mtime_ns, st.st_size


def read_cache(pdf: Path) -> list[str] | None:
    cf = _cache_file(pdf)
    if not cf.exists():
        return None
    try:
        mtime_ns, size = _file_sig(pdf)
        data = json.loads(cf.read_text(encoding="utf-8"))
        if (
            data.get("v") == CACHE_VERSION
            and data.get("mtime_ns") == mtime_ns
            and data.get("size") == size
            and isinstance(data.get("pages"), list)
        ):
            return data["pages"]
    except Exception:
        pass
    return None


def write_cache(pdf: Path, pages: list[str]) -> None:
    cf = _cache_file(pdf)
    tmp_name = None
    try:
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        mtime_ns, size = _file_sig(pdf)
        payload = {"v": CACHE_VERSION, "mtime_ns": mtime_ns, "size": size, "pages": pages}
        with tempfile.NamedTemporaryFile(
            "w", encoding="utf-8", dir=CACHE_DIR, delete=False, suffix=".tmp"
        ) as tmp:
            tmp_name = tmp.name
            json.dump(payload, tmp, ensure_ascii=False)
        os.replace(tmp_name, cf)
    except OSError:
        if tmp_name:
            try:
                os.unlink(tmp_name)
            except OSError:
                pass


def load_pages(pdf: Path) -> list[str]:
    """Return consistent edge-stripped page texts (index 0 = page 1), cached centrally."""
    cached = read_cache(pdf)
    if cached is not None:
        return cached
    with open_pdf(pdf) as doc:
        print(f"[indexing] {rel_label(pdf)} ({len(doc)} pages)...", file=sys.stderr, flush=True)
        pages = [extract_page(p, i) for i, p in enumerate(doc, 1)]
    pages = strip_repeated_edges(pages)
    write_cache(pdf, pages)
    return pages


def find_pdfs(path: Path) -> list[Path]:
    if path.is_file():
        if path.suffix.lower() != ".pdf":
            sys.exit("Only .pdf files are allowed.")
        return [path]
    found: list[Path] = []
    for cur, dirs, files in os.walk(path, followlinks=False):
        dirs[:] = sorted(d for d in dirs if d not in SKIP_DIRS)
        for fname in sorted(files):
            if fname.lower().endswith(".pdf"):
                fp = (Path(cur) / fname).resolve()
                if fp.is_relative_to(ROOT) and fp.is_file():
                    found.append(fp)
    return found


def cmd_search(a):
    words = list(dict.fromkeys(w.lower() for w in a.keyword.translate(CHAR_NORM).split() if w.strip()))
    if not words:
        sys.exit("Empty keyword.")

    max_hits = max(1, min(a.max, MAX_SEARCH_HITS))
    width = max(MIN_WIDTH, min(a.width, MAX_WIDTH))
    target = safe_path(a.path, must_be_pdf=False)
    pdfs = find_pdfs(target)
    if not pdfs:
        sys.exit(f"No PDFs found in {rel_label(target)}")

    phrase = " ".join(words) if len(words) > 1 else ""
    hits = []

    for pdf in pdfs:
        label = rel_label(pdf)
        try:
            pages = load_pages(pdf)
        except Exception as e:
            print(f"[skip] {label}: {e}")
            continue
        for i, txt in enumerate(pages, 1):
            low = txt.lower()
            if all(w in low for w in words):
                counts = {w: low.count(w) for w in words}
                score = sum(min(c, 5) for c in counts.values())
                if phrase and phrase in low:
                    score += 3
                anchor = min(words, key=lambda w: counts[w])
                pos = low.find(anchor)
                s = max(0, pos - width // 2)
                snippet = RE_WS.sub(" ", txt[s : s + width * 2]).strip()
                hits.append((score, label, i, snippet))

    hits.sort(key=lambda h: (-h[0], h[1], h[2]))
    if not hits:
        print("No matches. Try fewer or different words (search is AND-based).")
        return
    lines = [f"{len(hits)} page(s) matched; showing top {min(len(hits), max_hits)}:"]
    for score, label, pg, snip in hits[:max_hits]:
        lines.append(f"{label} | p.{pg} | score:{score} | ...{snip}...")
    print(wrap_untrusted(rel_label(target), "\n".join(lines)))


def cmd_toc(a):
    pdf = safe_path(a.file, must_be_pdf=True)
    label = rel_label(pdf)
    depth = max(1, min(a.depth, 6))
    max_entries = max(1, min(a.max_entries, MAX_TOC_ENTRIES))

    try:
        doc = open_pdf(pdf)
    except Exception as e:
        sys.exit(f"Cannot open {label}: {e}")

    with doc:
        toc = doc.get_toc()
        n = len(doc)
        lines = [f"{label} - {n} pages"]

        if toc:
            filtered = [
                (lvl, clean(title), pg)
                for lvl, title, pg in toc
                if lvl <= depth and clean(title)
            ]
            for lvl, title, pg in filtered[:max_entries]:
                lines.append(f"{'  ' * (lvl - 1)}{title} .... p.{pg}")
            if len(filtered) > max_entries:
                lines.append(f"[truncated at {max_entries} of {len(filtered)} entries]")
            print(wrap_untrusted(label, "\n".join(lines)))
            return

        # Fallback: single-pass heuristic heading detection without decoding images
        lines.append("(no embedded TOC; heuristic headings)")
        flags = getattr(fitz, "TEXTFLAGS_DICT", None)
        if flags is not None:
            flags &= ~getattr(fitz, "TEXT_PRESERVE_IMAGES", 0)
        dict_kwargs = {"flags": flags} if flags is not None else {}

        sizes: Counter[int] = Counter()
        candidates: list[tuple[int, float, str]] = []
        for pno, p in enumerate(doc, 1):
            for b in p.get_text("dict", **dict_kwargs).get("blocks", []):
                for l in b.get("lines", []):
                    spans = l.get("spans", [])
                    if not spans:
                        continue
                    for s in spans:
                        sizes[round(s["size"])] += len(s["text"])
                    t = clean("".join(s["text"] for s in spans))
                    if 3 < len(t) < 90:
                        candidates.append((pno, spans[0]["size"], t))

        if not sizes:
            lines.append("(no extractable text - PDF may be scanned/image-only)")
            print(wrap_untrusted(label, "\n".join(lines)))
            return

        body = sizes.most_common(1)[0][0]
        raw_headings = [(pno, t) for pno, sz, t in candidates if sz >= body + 2]

        # Drop running titles repeated across >=25% of pages and consecutive duplicates
        repeat_limit = max(3, int(n * 0.25)) if n >= 8 else n + 1
        freq = Counter(t for _, t in raw_headings)
        headings: list[tuple[int, str]] = []
        prev = None
        for pno, t in raw_headings:
            if freq[t] >= repeat_limit or t == prev:
                continue
            headings.append((pno, t))
            prev = t

        for pno, t in headings[:max_entries]:
            lines.append(f"{t} .... p.{pno}")
        if len(headings) > max_entries:
            lines.append(f"[truncated at {max_entries} of {len(headings)} headings]")
        print(wrap_untrusted(label, "\n".join(lines)))


def cmd_pages(a):
    pdf = safe_path(a.file, must_be_pdf=True)
    label = rel_label(pdf)
    max_chars = max(200, min(a.max_chars, MAX_CHARS_LIMIT))
    req_end = a.end if a.end is not None else a.start
    if req_end < a.start:
        sys.exit(f"end ({req_end}) must be >= start ({a.start}).")

    try:
        pages = load_pages(pdf)
    except Exception as e:
        sys.exit(f"Cannot read {label}: {e}")

    n = len(pages)
    if a.start < 1 or a.start > n:
        sys.exit(f"{label} has {n} pages; start must be 1-{n}.")
    end = min(req_end, n, a.start + MAX_PAGES - 1)
    if req_end > end:
        print(f"[capped at {MAX_PAGES} pages; request the next range separately]")

    out = [f"--- {label} | p.{p} ---\n{pages[p - 1]}" for p in range(a.start, end + 1)]
    text = "\n\n".join(out)
    if len(text) > max_chars:
        text = text[:max_chars] + f"\n[truncated at {max_chars} chars]"
    print(wrap_untrusted(label, text))

def cmd_render(a):
    pdf = safe_path(a.file, must_be_pdf=True)
    label = rel_label(pdf)
    dpi = max(MIN_DPI, min(a.dpi, MAX_DPI))
    crop = None
    if a.crop:
        try:
            x0, y0, x1, y1 = (float(v) for v in a.crop.split(","))
        except ValueError:
            sys.exit("--crop must be x0,y0,x1,y1 (normalized 0..1).")
        if not (0.0 <= x0 < x1 <= 1.0 and 0.0 <= y0 < y1 <= 1.0):
            sys.exit("--crop values must satisfy 0 <= x0 < x1 <= 1 and 0 <= y0 < y1 <= 1.")
        crop = (x0, y0, x1, y1)

    with open_pdf(pdf) as doc:
        n = len(doc)
        if a.page < 1 or a.page > n:
            sys.exit(f"{label} has {n} pages; page must be 1-{n}.")
        mtime_ns, size = _file_sig(pdf)
        crop_tag = f"_{crop[0]:.3f}_{crop[1]:.3f}_{crop[2]:.3f}_{crop[3]:.3f}" if crop else ""
        key = hashlib.sha256(
            f"{pdf.resolve()}|{mtime_ns}|{size}|p{a.page}|d{dpi}{crop_tag}".encode("utf-8")
        ).hexdigest()[:16]
        out_dir = CACHE_DIR / "renders"
        out_dir.mkdir(parents=True, exist_ok=True)
        out_path = out_dir / f"{pdf.stem}_p{a.page}_{key}.png"

        if not out_path.exists():
            page = doc[a.page - 1]
            clip = None
            if crop:
                r = page.rect
                clip = fitz.Rect(
                    r.x0 + crop[0] * r.width, r.y0 + crop[1] * r.height,
                    r.x0 + crop[2] * r.width, r.y0 + crop[3] * r.height,
                )
            pix = page.get_pixmap(dpi=dpi, clip=clip, alpha=False)
            tmp_name = None
            try:
                with tempfile.NamedTemporaryFile(dir=out_dir, delete=False, suffix=".png") as tmp:
                    tmp_name = tmp.name
                pix.save(tmp_name)
                os.replace(tmp_name, out_path)
            except OSError:
                if tmp_name and os.path.exists(tmp_name):
                    os.unlink(tmp_name)
                raise

    print(f"{out_path} ({label} | p.{a.page} | {dpi} dpi{f' | crop={a.crop}' if a.crop else ''})")

def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("search")
    s.add_argument("path")
    s.add_argument("keyword")
    s.add_argument("--max", type=int, default=12)
    s.add_argument("--width", type=int, default=90)
    s.set_defaults(fn=cmd_search)

    t = sub.add_parser("toc")
    t.add_argument("file")
    t.add_argument("--depth", type=int, default=2)
    t.add_argument("--max-entries", type=int, default=80)
    t.set_defaults(fn=cmd_toc)

    g = sub.add_parser("pages")
    g.add_argument("file")
    g.add_argument("start", type=int)
    g.add_argument("end", type=int, nargs="?")
    g.add_argument("--max-chars", type=int, default=6000)
    g.set_defaults(fn=cmd_pages)
    
    r = sub.add_parser("render")
    r.add_argument("file")
    r.add_argument("page", type=int)
    r.add_argument("--dpi", type=int, default=150)
    r.add_argument("--crop", default=None, help="Normalized x0,y0,x1,y1 in 0..1")
    r.set_defaults(fn=cmd_render)

    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()