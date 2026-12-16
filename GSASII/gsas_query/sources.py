"""
Complete list of GSAS-II documentation sources.

All Home page, Help & Tutorial URLs resolve under:
    https://advancedphotonsource.github.io/GSAS-II-tutorials/
    URL lists in HOME_SOURCES and HELP_SOURCES; the tutorials are read from
    GSAS-II's tutorialIndex.py (get_tutorial_sources)

Additional HTML sources:
  - GSAS-II Programmer's Guide — 24 pages from readthedocs (https://gsas-ii.readthedocs.io/en/latest)
    URL list in READTHEDOCS_SOURCES
    
  - Powder Diffraction Crystallography book — 185 HTML pages (https://briantoby.github.io/PowderCrystallography)
    URL list in BOOK_HTML_SOURCES

Sources are selected based on the arguments supplied when ingest.py is run (e.g. --book includes BOOK_HTML_SOURCES)

"""

import os

BASE_URL = "https://advancedphotonsource.github.io/GSAS-II-tutorials"

# ── Home / installation pages (22) ────────────────────────────────────────────

HOME_SOURCES = [
    "GSAS-II Home pages",
    {"title": "GSAS-II Home",                    "url": f"{BASE_URL}/index.html",             "category": "Home"},
    {"title": "About GSAS-II",                   "url": f"{BASE_URL}/AboutGSASII.html",        "category": "Home"},
    {"title": "Documentation Overview",          "url": f"{BASE_URL}/documentation.html",      "category": "Home"},
    {"title": "Tutorials Index",                 "url": f"{BASE_URL}/tutorials.html",           "category": "Home"},
    {"title": "Help Overview",                   "url": f"{BASE_URL}/help.html",               "category": "Home"},
    {"title": "Miscellaneous Notes",             "url": f"{BASE_URL}/misc.html",               "category": "Home"},
    {"title": "Installation Overview",           "url": f"{BASE_URL}/install.html",            "category": "Installation"},
    {"title": "Install with pip",                "url": f"{BASE_URL}/install-pip.html",        "category": "Installation"},
    {"title": "Install with pixi",               "url": f"{BASE_URL}/install_pixi.html",       "category": "Installation"},
    {"title": "Install GSAS2Full (Mac)",         "url": f"{BASE_URL}/install-g2f-mac.html",    "category": "Installation"},
    {"title": "Install GSAS2Full (Linux)",       "url": f"{BASE_URL}/install-g2f-linux.html",  "category": "Installation"},
    {"title": "Install GSAS2Full (Windows)",     "url": f"{BASE_URL}/install-g2f-win.html",    "category": "Installation"},
    {"title": "Install for Developers",          "url": f"{BASE_URL}/install_dev.html",        "category": "Installation"},
    {"title": "Install External Programs",       "url": f"{BASE_URL}/install-external.html",   "category": "Installation"},
    {"title": "Install Python Manually",         "url": f"{BASE_URL}/install-python.html",     "category": "Installation"},
    {"title": "GSAS-II Options",                 "url": f"{BASE_URL}/options.html",            "category": "Home"},
    {"title": "Proxy Configuration",             "url": f"{BASE_URL}/proxy.html",              "category": "Installation"},
    {"title": "Developer Notes",                 "url": f"{BASE_URL}/developers.html",         "category": "Development"},
    {"title": "Compiling Extensions",            "url": f"{BASE_URL}/compile.html",            "category": "Development"},
    {"title": "Mailing List",                    "url": f"{BASE_URL}/mailinglist.html",        "category": "Home"},
    {"title": "Bug Reporting",                   "url": f"{BASE_URL}/bug.html",               "category": "Home"},
    {"title": "General Index",                   "url": f"{BASE_URL}/genindex.html",           "category": "Home"},
]
    
# ── Help pages (42, skipping 404.html) ────────────────────────────────────────

HELP_SOURCES = [
    "GSAS-II Help pages",
    {"title": "Help: Application Window",            "url": f"{BASE_URL}/help/applicationwindow.html",   "category": "Help"},
    {"title": "Help: Main Menu",                     "url": f"{BASE_URL}/help/mainmenu.html",            "category": "Help"},
    {"title": "Help: Data Tree",                     "url": f"{BASE_URL}/help/datatree.html",            "category": "Help"},
    {"title": "Help: Common Tree Items",             "url": f"{BASE_URL}/help/commontreeitems.html",     "category": "Help"},
    {"title": "Help: Preface",                       "url": f"{BASE_URL}/help/preface.html",             "category": "Help"},
    {"title": "Help: Others",                        "url": f"{BASE_URL}/help/others.html",              "category": "Help"},
    {"title": "Help: Powder Diffraction Overview",   "url": f"{BASE_URL}/help/powder.html",              "category": "Help: Powder"},
    {"title": "Help: Powder Parent",                 "url": f"{BASE_URL}/help/powderparent.html",        "category": "Help: Powder"},
    {"title": "Help: Powder Comments",               "url": f"{BASE_URL}/help/powdercomments.html",      "category": "Help: Powder"},
    {"title": "Help: Powder Instrument Parameters",  "url": f"{BASE_URL}/help/powderinst.html",          "category": "Help: Powder"},
    {"title": "Help: Powder Sample Parameters",      "url": f"{BASE_URL}/help/powdersample.html",        "category": "Help: Powder"},
    {"title": "Help: Powder Limits",                 "url": f"{BASE_URL}/help/powderlimits.html",        "category": "Help: Powder"},
    {"title": "Help: Powder Background",             "url": f"{BASE_URL}/help/powderbkg.html",           "category": "Help: Powder"},
    {"title": "Help: Powder Peaks",                  "url": f"{BASE_URL}/help/powderpeaks.html",         "category": "Help: Powder"},
    {"title": "Help: Powder Peak Indexing",          "url": f"{BASE_URL}/help/powderindexppeaks.html",   "category": "Help: Powder"},
    {"title": "Help: Powder Cells",                  "url": f"{BASE_URL}/help/powdercells.html",         "category": "Help: Powder"},
    {"title": "Help: Powder Reflections",            "url": f"{BASE_URL}/help/powderrefs.html",          "category": "Help: Powder"},
    {"title": "Help: Peak List",                     "url": f"{BASE_URL}/help/peaks.html",               "category": "Help: Powder"},
    {"title": "Help: Sequential Refinement",         "url": f"{BASE_URL}/help/sequential.html",          "category": "Help: Powder"},
    {"title": "Help: Phase Overview",                "url": f"{BASE_URL}/help/phaseoverview.html",       "category": "Help: Phase"},
    {"title": "Help: Phase General",                 "url": f"{BASE_URL}/help/phasegeneral.html",        "category": "Help: Phase"},
    {"title": "Help: Phase Atoms",                   "url": f"{BASE_URL}/help/phaseatoms.html",          "category": "Help: Phase"},
    {"title": "Help: Phase Data",                    "url": f"{BASE_URL}/help/phasedata.html",           "category": "Help: Phase"},
    {"title": "Help: Phase Draw Options",            "url": f"{BASE_URL}/help/phasedrawopts.html",       "category": "Help: Phase"},
    {"title": "Help: Phase Draw Atoms",              "url": f"{BASE_URL}/help/phasedrawatoms.html",      "category": "Help: Phase"},
    {"title": "Help: Phase Map Peaks",               "url": f"{BASE_URL}/help/phasemappeaks.html",       "category": "Help: Phase"},
    {"title": "Help: Phase Pawley",                  "url": f"{BASE_URL}/help/phasepawley.html",         "category": "Help: Phase"},
    {"title": "Help: Phase Texture",                 "url": f"{BASE_URL}/help/phasetexture.html",        "category": "Help: Phase"},
    {"title": "Help: Phase Layers (Stacking)",       "url": f"{BASE_URL}/help/phaselayers.html",         "category": "Help: Phase"},
    {"title": "Help: Phase Waves (Modulated)",       "url": f"{BASE_URL}/help/phasewave.html",           "category": "Help: Phase"},
    {"title": "Help: Phase Rigid Bodies",            "url": f"{BASE_URL}/help/phaseRB.html",             "category": "Help: Phase"},
    {"title": "Help: Phase RMC",                     "url": f"{BASE_URL}/help/phaseRMC.html",            "category": "Help: Phase"},
    {"title": "Help: Phase MCSA",                    "url": f"{BASE_URL}/help/phasemcsa.html",           "category": "Help: Phase"},
    {"title": "Help: Phase ISODISTORT",              "url": f"{BASE_URL}/help/phaseisodistort.html",     "category": "Help: Phase"},
    {"title": "Help: Phase DYSNOMIA",                "url": f"{BASE_URL}/help/phasedysnomia.html",       "category": "Help: Phase"},
    {"title": "Help: Single Crystal",                "url": f"{BASE_URL}/help/singlecrystal.html",       "category": "Help: Single Crystal"},
    {"title": "Help: Image Processing",              "url": f"{BASE_URL}/help/image.html",               "category": "Help: Image"},
    {"title": "Help: Small Angle Scattering",        "url": f"{BASE_URL}/help/smallanglescattering.html","category": "Help: SAXS"},
    {"title": "Help: Pair Distribution Function",    "url": f"{BASE_URL}/help/pairdistribution.html",    "category": "Help: PDF"},
    {"title": "Help: Reflectometry",                 "url": f"{BASE_URL}/help/reflectometry.html",       "category": "Help: Reflectometry"},
    {"title": "Help: Cluster Analysis",              "url": f"{BASE_URL}/help/cluster.html",             "category": "Help: Analysis"},
    {"title": "Help: Index",                         "url": f"{BASE_URL}/help/index.html",               "category": "Help"},
]

# ── Tutorials ─────────────────────────────────────────────────────────────────
# Not listed here: GSAS-II's tutorialIndex.py is the master list (see
# get_tutorial_sources below), so a tutorial added or renamed there is picked
# up at the next ingest.

# ── GSAS-II Programmer's Guide — readthedocs HTML (preferred over PDF) ────────

_RTD = "https://gsas-ii.readthedocs.io/en/latest"

READTHEDOCS_SOURCES = [
    "GSAS-II programmers' manual",
    {"title": "GSAS-II Packages Overview",          "url": f"{_RTD}/packages.html",          "category": "Programmer's Guide"},
    {"title": "GSAS-II Versioning",                 "url": f"{_RTD}/versioning.html",         "category": "Programmer's Guide"},
    {"title": "Object/Variable Organization",       "url": f"{_RTD}/objvarorg.html",          "category": "Programmer's Guide"},
    {"title": "GSASII module",                      "url": f"{_RTD}/GSASII.html",             "category": "Programmer's Guide"},
    {"title": "GSASIIobj module",                   "url": f"{_RTD}/GSASIIobj.html",          "category": "Programmer's Guide"},
    {"title": "GSASIIutil module",                  "url": f"{_RTD}/GSASIIutil.html",         "category": "Programmer's Guide"},
    {"title": "GSASIIGUIr module",                  "url": f"{_RTD}/GSASIIGUIr.html",         "category": "Programmer's Guide"},
    {"title": "GSASIIGUI module",                   "url": f"{_RTD}/GSASIIGUI.html",          "category": "Programmer's Guide"},
    {"title": "GSASIIdata module",                  "url": f"{_RTD}/GSASIIdata.html",         "category": "Programmer's Guide"},
    {"title": "GSASIIstruc module",                 "url": f"{_RTD}/GSASIIstruc.html",        "category": "Programmer's Guide"},
    {"title": "GSASIImapvars module",               "url": f"{_RTD}/GSASIImapvars.html",      "category": "Programmer's Guide"},
    {"title": "GSASIIimage module",                 "url": f"{_RTD}/GSASIIimage.html",        "category": "Programmer's Guide"},
    {"title": "GSASIImath module",                  "url": f"{_RTD}/GSASIImath.html",         "category": "Programmer's Guide"},
    {"title": "GSAS-II Index",                      "url": f"{_RTD}/GSASIIindex.html",        "category": "Programmer's Guide"},
    {"title": "Graphics modules",                   "url": f"{_RTD}/graphics.html",           "category": "Programmer's Guide"},
    {"title": "GSASIIpwd module",                   "url": f"{_RTD}/GSASIIpwd.html",          "category": "Programmer's Guide"},
    {"title": "Small Angle Scattering module",      "url": f"{_RTD}/SAS.html",                "category": "Programmer's Guide"},
    {"title": "GSASIIscriptable module",            "url": f"{_RTD}/GSASIIscriptable.html",   "category": "Programmer's Guide"},
    {"title": "GSASIIscripts module",               "url": f"{_RTD}/GSASIIscripts.html",      "category": "Programmer's Guide"},
    {"title": "GSASIIweb module",                   "url": f"{_RTD}/GSASIIweb.html",          "category": "Programmer's Guide"},
    {"title": "Import modules",                     "url": f"{_RTD}/imports.html",            "category": "Programmer's Guide"},
    {"title": "Export modules",                     "url": f"{_RTD}/exports.html",            "category": "Programmer's Guide"},
    {"title": "G2tools module",                     "url": f"{_RTD}/G2tools.html",            "category": "Programmer's Guide"},
    #{"title": "GSAS-II General Index",              "url": f"{_RTD}/indices.html",            "category": "Programmer's Guide"},
]

# ── PDF sources ────────────────────────────────────────────────────────────────

PDF_SOURCES = []  # Book and Programmer's Guide now available as HTML

# ── Powder Diffraction Crystallography book — 185 HTML pages (Brian Toby) ─────
# https://briantoby.github.io/PowderCrystallography/
# Pages are accessible by direct URL; include via `gsas2-query --setup --book`.

_BOOK_BASE = "https://briantoby.github.io/PowderCrystallography"

# Placeholder — populated lazily by get_book_sources() at ingest time, not import time.
BOOK_HTML_SOURCES = [
    "Powder Diff. Cryst. Book book",
    {"title": "Powder Diff. Cryst. Book (Contents)", "url": f"{_BOOK_BASE}/HTML-template.html", "category": "Powder Crystallography Book"},
]


def _url_exists(url):
    import requests
    try:
        response = requests.head(url, allow_redirects=True, timeout=5)
        return response.status_code == 200
    except requests.RequestException:
        return False


def get_book_sources():
    """Probe the Powder Crystallography book URLs and return the full source list.

    Called at ingest time (not import time) so that importing sources.py never
    makes network requests.  Returns a list with the string label as the first
    element, followed by one dict per discovered chapter/section page.
    """
    sources = [
        "Powder Diff. Cryst. Book book",
        {"title": "Powder Diff. Cryst. Book (Contents)", "url": f"{_BOOK_BASE}/HTML-template.html", "category": "Powder Crystallography Book"},
    ]

    _i = 0
    lastURL = ''
    while True:
        _i += 1
        url = f"{_BOOK_BASE}/HTML-templatech{_i}.html"
        if _url_exists(url):
            lastURL = url
            sources.append({
                "title": f"Powder Diff. Cryst. Book Chapter {_i}",
                "url": url,
                "category": "Powder Crystallography Book",
            })
        else:
            print(f'Last Powder Diff. Cryst. Book Chapter is {_i-1} ({lastURL})')
            break

    _i = 0
    lastURL = ''
    while True:
        _i += 1
        url = f"{_BOOK_BASE}/HTML-templatese{_i}.html"
        if _url_exists(url):
            lastURL = url
            sources.append({
                "title": f"Powder Diff. Cryst. Book Section {_i}",
                "url": url,
                "category": "Powder Crystallography Book",
            })
        else:
            print(f'Last Powder Diff. Cryst. Book Section is {_i-1}  ({lastURL})')
            break

    return sources
        
# ── Tutorial list from GSAS-II's tutorialIndex.py ────────────────────────────

_TUTORIAL_INDEX_URL = (
    "https://raw.githubusercontent.com/AdvancedPhotonSource/GSAS-II"
    "/main/GSASII/tutorialIndex.py"
)


def _parse_tutorial_index(text):
    """Return the tutorial sources listed in the text of tutorialIndex.py.

    Uses ast.literal_eval (not import or eval), so the file is never executed.
    Entries with one item are headings and are skipped; tutorials have four
    items: directory, web page, title and description.
    """
    import ast

    for node in ast.walk(ast.parse(text)):
        if (isinstance(node, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == "tutorialIndex"
                        for t in node.targets)):
            index = ast.literal_eval(node.value)
            break
    else:
        raise ValueError("no tutorialIndex found in tutorialIndex.py")

    sources = ["GSAS-II tutorials"]
    for entry in index:
        if len(entry) == 4:
            directory, filename, title, _ = entry
            sources.append({
                "title": title.strip(),
                # Plain (unencoded) paths, as in published indexes; requests
                # encodes spaces when fetching.
                "url": f"{BASE_URL}/{directory}/{filename}",
                "category": "Tutorial",
            })
    if len(sources) == 1:
        raise ValueError("tutorialIndex.py lists no tutorials")
    return sources


def _installed_tutorial_index():
    """Return the text of tutorialIndex.py from an installed GSAS-II, or None."""
    import importlib.util

    try:
        spec = importlib.util.find_spec("GSASII")
    except (ImportError, ValueError):
        return None
    for location in (spec.submodule_search_locations or []) if spec else []:
        path = os.path.join(location, "tutorialIndex.py")
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                return f.read()
    return None


def get_tutorial_sources():
    """Return the tutorial sources listed in GSAS-II's tutorialIndex.py.

    The copy on GitHub is read first, because the tutorial web pages are
    built from it.  If it cannot be fetched, the copy in an installed GSAS-II
    is used.  If neither can be read, ingestion stops: indexing tutorials
    from an out-of-date list would give citation links to pages that have
    been renamed.
    """
    import requests

    errors = []
    try:
        # requests (which carries its own CA certificates) rather than urllib,
        # which fails certificate checks on some Python installations.
        resp = requests.get(_TUTORIAL_INDEX_URL, timeout=20,
                            headers={"User-Agent": "gsas2-query"})
        resp.raise_for_status()
        return _parse_tutorial_index(resp.text)
    except Exception as e:
        errors.append(f"GitHub: {e}")

    try:
        text = _installed_tutorial_index()
        if text is not None:
            print("  Could not read tutorialIndex.py from GitHub; "
                  "using the copy in the installed GSAS-II.")
            return _parse_tutorial_index(text)
        errors.append("installed GSAS-II: not found")
    except Exception as e:
        errors.append(f"installed GSAS-II: {e}")

    raise RuntimeError("could not read GSAS-II's tutorial list (tutorialIndex.py); "
                       + "; ".join(errors))
