#!/usr/bin/env python3
"""Add and validate SEO metadata for every generated HTML page."""

from __future__ import annotations

import argparse
import hashlib
import html
import json
import re
import sys
from pathlib import Path
from urllib.parse import urljoin
from xml.etree import ElementTree

SITE_NAME = "dseams-plumed"
PAGE_DESCRIPTIONS = {
    ".": (
        "Count ice environments, cages and guest molecules with DSEAMS_CAGES in PLUMED. Read "
        "the counts at each step of a simulation."
    ),
    "cages": (
        "Use SIGNATURE to identify closed cages by the rings that form their faces. Add GUESTS "
        "to count the molecules inside each cage."
    ),
    "citation": (
        "Find the methods paper for d-SEAMS and the citation information for calculations with "
        "DSEAMS_CAGES in PLUMED."
    ),
    "install": (
        "Build the d-SEAMS shared module for an existing PLUMED installation or run the "
        "example from the PLUMED-NEST archive."
    ),
    "ions": (
        "Keep ions out of the hydrogen-bond network and use IONS to check how their positions "
        "affect the counts of ice cages."
    ),
    "keywords": (
        "Choose the atoms, neighbours and output components of DSEAMS_CAGES. Look up the "
        "keywords for CHILL+, cages, ions and topology keys."
    ),
    "lammps": (
        "Use fix plumed to record integer counts from DSEAMS_CAGES during a LAMMPS run. The "
        "counts have no derivatives."
    ),
    "tests": (
        "Run the five PLUMED driver checks registered by Meson and check which features the "
        "installed d-SEAMS engine provides."
    ),
    "topology": (
        "Classify oxygen environments by the neighbours within HOPS bonds. Compare topology "
        "keys with a library of known phases."
    ),
}
SITE_DESCRIPTION = PAGE_DESCRIPTIONS["."]
SITE_URL = "https://plumed.dseams.info/"
REPOSITORY = "https://github.com/d-SEAMS/dseams-plumed"
IMAGE = "https://dseams.info/images/og-card.png"
DOI = "https://doi.org/10.1021/acs.jcim.0c00031"
AGENT_SKILLS_SCHEMA = "https://schemas.agentskills.io/discovery/0.2.0/schema.json"
SKILL_SLUG = "dseams-plumed"
REPO_ROOT = Path(__file__).resolve().parent.parent
SECURITY_TXT_SRC = REPO_ROOT / "scripts" / "security.txt"

TITLE_RE = re.compile(r"<title\b[^>]*>(.*?)</title>", re.I | re.S)
HEAD_END_RE = re.compile(r"</head\s*>", re.I)
SEO_RE = [
    re.compile(r'<meta\b[^>]*(?:name|property)=["\'](?:description|color-scheme|og:[^"\']+|twitter:[^"\']+)["\'][^>]*>\s*', re.I),
    re.compile(r'<link\b[^>]*rel=["\']canonical["\'][^>]*>\s*', re.I),
    re.compile(r'<link\b[^>]*rel=["\']alternate["\'][^>]*type=["\']text/plain["\'][^>]*>\s*', re.I),
    re.compile(r'<script\b[^>]*id=["\']seo-json-ld["\'][^>]*>.*?</script>\s*', re.I | re.S),
    re.compile(r'<script\b[^>]*src=["\'][^"\']*webmcp\.js["\'][^>]*></script>\s*', re.I),
]

WEBMCP_JS = """/* Client-side WebMCP tool registration for dseams-plumed documentation. */
(function () {
  "use strict";
  function detectHost(win) {
    if (!win) return null;
    if (win.navigator && win.navigator.modelContext && typeof win.navigator.modelContext.registerTool === "function") return win.navigator.modelContext;
    if (win.document && win.document.modelContext && typeof win.document.modelContext.registerTool === "function") return win.document.modelContext;
    if (win.toolManager && typeof win.toolManager.registerTool === "function") return win.toolManager;
    return null;
  }
  function resolveRoot(doc, win) {
    var alt = doc && doc.querySelector ? doc.querySelector('link[rel="alternate"][type="text/plain"]') : null;
    if (alt && alt.getAttribute("href")) return alt.getAttribute("href").replace(/[^/]+$/, "");
    return (win && win.location ? win.location.origin + "/" : "/");
  }
  function readOverview(win) {
    var doc = win && win.document;
    var root = resolveRoot(doc, win);
    var desc = doc && doc.querySelector ? doc.querySelector('meta[name="description"]') : null;
    var canon = doc && doc.querySelector ? doc.querySelector('link[rel="canonical"]') : null;
    return {
      project: "dseams-plumed",
      title: doc ? doc.title : "",
      description: (desc && desc.getAttribute("content")) || "",
      canonicalUrl: (canon && canon.getAttribute("href")) || (win && win.location ? win.location.href : ""),
      siteUrl: root,
      repository: "https://github.com/d-SEAMS/dseams-plumed",
      llmsTxtUrl: root + "llms.txt",
      agentSkillsUrl: root + ".well-known/agent-skills/index.json"
    };
  }
  function parseLlms(text) {
    var out = [], lines = String(text || "").split(/\\r?\\n/);
    for (var i = 0; i < lines.length; i++) {
      var m = lines[i].match(/^\\s*-\\s+\\[([^\\]]+)\\]\\(([^)]+)\\)(?::\\s*(.*))?$/);
      if (m) out.push({ title: m[1].trim(), url: m[2].trim(), summary: (m[3] || "").trim() });
    }
    return out;
  }
  function readSections(win) {
    var doc = win && win.document;
    var c = doc && (doc.querySelector('article, main, [role="main"]') || doc.body);
    if (!c || !c.querySelectorAll) return [];
    var hs = c.querySelectorAll("h1, h2, h3, h4"), base = win.location.href.split("#")[0], out = [];
    for (var i = 0; i < hs.length; i++) {
      var el = hs[i], t = (el.textContent || "").replace(/\\s+/g, " ").trim();
      var id = el.id || (el.closest && el.closest("section[id]") ? el.closest("section[id]").id : "");
      if (t) out.push({ level: Number(el.tagName.slice(1)), id: id, text: t, href: id ? base + "#" + id : base });
    }
    return out;
  }
  function register(win) {
    var host = detectHost(win);
    if (!host) return null;
    var ctrl = typeof AbortController === "function" ? new AbortController() : null;
    var cache = null;
    async function pages() {
      if (cache !== null) return cache;
      try {
        var r = await win.fetch(readOverview(win).llmsTxtUrl);
        cache = r.ok ? parseLlms(await r.text()) : [];
      } catch (_e) { cache = []; }
      return cache;
    }
    var tools = [
      {
        name: "get_documentation_overview",
        description: "Return project metadata, canonical URL, repository, and discovery endpoints for dseams-plumed documentation.",
        inputSchema: { type: "object", properties: {}, additionalProperties: false },
        annotations: { readOnlyHint: true, idempotentHint: true, openWorldHint: false },
        async execute() { return readOverview(win); }
      },
      {
        name: "list_documentation_pages",
        description: "List or search pages indexed in llms.txt by keyword.",
        inputSchema: { type: "object", properties: { query: { type: "string" }, limit: { type: "integer", minimum: 1, maximum: 50 } }, additionalProperties: false },
        annotations: { readOnlyHint: true, idempotentHint: true, openWorldHint: false },
        async execute(args) {
          var q = String((args && args.query) || "").trim().toLowerCase();
          var lim = Math.min(50, Math.max(1, Number(args && args.limit) || 20));
          var all = await pages(), terms = q ? q.split(/\\s+/).filter(Boolean) : [];
          var matched = terms.length ? all.filter(function (p) { var h = (p.title + " " + p.url + " " + p.summary).toLowerCase(); return terms.every(function (t) { return h.indexOf(t) !== -1; }); }) : all;
          return { query: q, total: matched.length, pages: matched.slice(0, lim) };
        }
      },
      {
        name: "get_current_page_sections",
        description: "Return the heading outline of the currently open documentation page.",
        inputSchema: { type: "object", properties: {}, additionalProperties: false },
        annotations: { readOnlyHint: true, idempotentHint: true, openWorldHint: false },
        async execute() { var o = readOverview(win); return { title: o.title, canonicalUrl: o.canonicalUrl, sections: readSections(win) }; }
      }
    ];
    for (var i = 0; i < tools.length; i++) {
      try { ctrl ? host.registerTool(tools[i], { signal: ctrl.signal }) : host.registerTool(tools[i]); } catch (_e) {}
    }
    if (ctrl && win.addEventListener) win.addEventListener("pagehide", function () { ctrl.abort(); }, { once: true });
  }
  if (typeof window !== "undefined") register(window);
})();
"""


def pages(root: Path) -> list[Path]:
    return sorted(root.rglob("*.html"))


def canonical_url(root: Path, page: Path) -> str:
    rel = page.relative_to(root)
    if rel.name == "index.html":
        path = "" if rel.parent == Path(".") else rel.parent.as_posix() + "/"
    else:
        path = rel.as_posix()
    return urljoin(SITE_URL, path)


def page_title(text: str, page: Path, root: Path) -> str:
    rel = page.relative_to(root).as_posix()
    if rel == "404.html":
        return f"Page not found - {SITE_NAME}"
    match = TITLE_RE.search(text)
    title = re.sub(r"<[^>]+>", "", match.group(1)) if match else ""
    title = " ".join(html.unescape(title).split())
    if not title:
        title = page.relative_to(root).with_suffix("").as_posix().replace("/", " - ")
    return title


def is_error_page(root: Path, page: Path) -> bool:
    return page.relative_to(root).as_posix() == "404.html"


def metadata(title: str, description: str, canonical: str, rel_prefix: str = "") -> str:
    attr = lambda value: html.escape(value, quote=True)
    structured = {
        "@context": "https://schema.org",
        "@graph": [
            {
                "@type": "SoftwareApplication",
                "name": SITE_NAME,
                "description": SITE_DESCRIPTION,
                "url": SITE_URL,
                "applicationCategory": "DeveloperApplication",
                "citation": DOI,
            },
            {
                "@type": "SoftwareSourceCode",
                "name": SITE_NAME,
                "description": SITE_DESCRIPTION,
                "url": SITE_URL,
                "codeRepository": REPOSITORY,
                "programmingLanguage": ["C++", "PLUMED"],
                "license": "https://opensource.org/license/mit",
                "citation": DOI,
            },
        ],
    }
    tags = [
        '<meta name="color-scheme" content="light dark">',
        f'<meta name="description" content="{attr(description)}">',
        f'<link rel="canonical" href="{attr(canonical)}">',
        f'<link rel="alternate" type="text/plain" title="Manual index" href="{attr(urljoin(SITE_URL, "llms.txt"))}">',
        '<meta property="og:type" content="website">',
        f'<meta property="og:site_name" content="{attr(SITE_NAME)}">',
        f'<meta property="og:title" content="{attr(title)}">',
        f'<meta property="og:description" content="{attr(description)}">',
        f'<meta property="og:url" content="{attr(canonical)}">',
        f'<meta property="og:image" content="{attr(IMAGE)}">',
        '<meta name="twitter:card" content="summary_large_image">',
        f'<meta name="twitter:title" content="{attr(title)}">',
        f'<meta name="twitter:description" content="{attr(description)}">',
        f'<meta name="twitter:image" content="{attr(IMAGE)}">',
        '<script id="seo-json-ld" type="application/ld+json">'
        + json.dumps(structured, separators=(",", ":"), ensure_ascii=True)
        + "</script>",
        f'<script defer src="{attr(rel_prefix + "webmcp.js")}"></script>',
    ]
    return "\n".join(tags)


def publish_agent_assets(root: Path) -> None:
    (root / "webmcp.js").write_text(WEBMCP_JS, encoding="utf-8")
    if not SECURITY_TXT_SRC.is_file():
        raise RuntimeError(f"missing {SECURITY_TXT_SRC}")
    well_known = root / ".well-known"
    well_known.mkdir(parents=True, exist_ok=True)
    (well_known / "security.txt").write_text(
        SECURITY_TXT_SRC.read_text(encoding="utf-8"), encoding="utf-8"
    )
    skill_dir = well_known / "agent-skills" / SKILL_SLUG
    skill_dir.mkdir(parents=True, exist_ok=True)
    skill_body = (
        f"---\n"
        f"name: {SKILL_SLUG}\n"
        f'description: "Use {SITE_NAME} documentation ({SITE_URL}) to configure DSEAMS_CAGES in PLUMED and LAMMPS."\n'
        f"---\n\n"
        f"# {SITE_NAME}\n\n"
        f"{SITE_DESCRIPTION}\n\n"
        f"## Discovery Endpoints\n\n"
        f"- Documentation index: {urljoin(SITE_URL, 'llms.txt')}\n"
        f"- Sitemap: {urljoin(SITE_URL, 'sitemap.xml')}\n"
        f"- Source repository: {REPOSITORY}\n"
        f"- Citation DOI: {DOI}\n"
    )
    skill_bytes = skill_body.encode("utf-8")
    (skill_dir / "SKILL.md").write_bytes(skill_bytes)
    digest = "sha256:" + hashlib.sha256(skill_bytes).hexdigest()
    index = {
        "$schema": AGENT_SKILLS_SCHEMA,
        "skills": [
            {
                "name": SKILL_SLUG,
                "type": "skill-md",
                "description": SITE_DESCRIPTION,
                "url": urljoin(SITE_URL, f".well-known/agent-skills/{SKILL_SLUG}/SKILL.md"),
                "digest": digest,
            }
        ],
    }
    (well_known / "agent-skills" / "index.json").write_text(
        json.dumps(index, indent=2) + "\n", encoding="utf-8"
    )


def enhance_site(root: Path) -> None:
    root = root.resolve()
    html_pages = pages(root)
    if not html_pages:
        raise RuntimeError(f"no HTML pages found in {root}")
    seen: dict[str, Path] = {}
    for page in html_pages:
        text = page.read_text(encoding="utf-8")
        title = page_title(text, page, root)
        if title in seen:
            label = page.relative_to(root).with_suffix("").as_posix().replace("/", " - ")
            title = f"{title} ({label})"
        seen[title] = page
        relative = page.relative_to(root)
        section = relative.parent if relative.name == "index.html" else relative.with_suffix("")
        description = PAGE_DESCRIPTIONS.get(
            section.as_posix(),
            f"{title}. Using the d-SEAMS module to analyse water and ice in PLUMED.",
        )
        canonical = canonical_url(root, page)
        rel_prefix = "../" * (len(relative.parts) - 1)
        text = TITLE_RE.sub(f"<title>{html.escape(title)}</title>", text, count=1)
        for pattern in SEO_RE:
            text = pattern.sub("", text)
        if not HEAD_END_RE.search(text):
            raise RuntimeError(f"{page} has no closing head element")
        text = HEAD_END_RE.sub(
            lambda _m, t=title, d=description, c=canonical, p=rel_prefix: (
                metadata(t, d, c, p) + "\n</head>"
            ),
            text,
            count=1,
        )
        page.write_text(text, encoding="utf-8")
    sitemap = ElementTree.Element(
        "urlset", xmlns="http://www.sitemaps.org/schemas/sitemap/0.9"
    )
    for page in html_pages:
        if is_error_page(root, page):
            continue
        entry = ElementTree.SubElement(sitemap, "url")
        ElementTree.SubElement(entry, "loc").text = canonical_url(root, page)
    ElementTree.ElementTree(sitemap).write(
        root / "sitemap.xml", encoding="utf-8", xml_declaration=True
    )
    (root / "robots.txt").write_text(
        "User-agent: *\n"
        "Allow: /\n"
        "Content-Signal: search=yes, ai-input=yes, ai-train=yes\n"
        f"Sitemap: {urljoin(SITE_URL, 'sitemap.xml')}\n",
        encoding="utf-8",
    )
    publish_agent_assets(root)


def check_site(root: Path) -> None:
    root = root.resolve()
    html_pages = pages(root)
    if not html_pages:
        raise RuntimeError(f"no HTML pages found in {root}")
    titles: set[str] = set()
    descriptions: set[str] = set()
    canonicals: set[str] = set()
    sitemap_canonicals: set[str] = set()
    required = {
        ("name", "color-scheme"),
        ("name", "description"),
        ("property", "og:type"),
        ("property", "og:site_name"),
        ("property", "og:title"),
        ("property", "og:description"),
        ("property", "og:url"),
        ("property", "og:image"),
        ("name", "twitter:card"),
        ("name", "twitter:title"),
        ("name", "twitter:description"),
        ("name", "twitter:image"),
    }
    for page in html_pages:
        text = page.read_text(encoding="utf-8")
        title_matches = TITLE_RE.findall(text)
        if len(title_matches) != 1:
            raise RuntimeError(f"{page}: expected exactly one title")
        title = " ".join(html.unescape(title_matches[0]).split())
        tags = {
            (kind.lower(), name.lower()): value
            for kind, name, value in re.findall(
                r'<meta\b[^>]*(name|property)=["\']([^"\']+)["\'][^>]*content=["\']([^"\']*)["\'][^>]*>',
                text,
                re.I,
            )
        }
        missing = required - tags.keys()
        if missing:
            raise RuntimeError(f"{page}: missing metadata {sorted(missing)}")
        og_images = re.findall(
            r'<meta\b[^>]*property=["\']og:image["\'][^>]*content=["\']([^"\']*)["\'][^>]*>',
            text,
            re.I,
        )
        if og_images != [IMAGE]:
            raise RuntimeError(f"{page}: expected exactly one non-empty og:image")
        if tags[("name", "twitter:image")] != IMAGE:
            raise RuntimeError(f"{page}: twitter:image must be {IMAGE}")
        description = html.unescape(tags[("name", "description")])
        canonical_matches = re.findall(
            r'<link\b[^>]*rel=["\']canonical["\'][^>]*href=["\']([^"\']+)["\'][^>]*>',
            text,
            re.I,
        )
        expected = canonical_url(root, page)
        if canonical_matches != [expected]:
            raise RuntimeError(f"{page}: canonical is not {expected}")
        if tags[("property", "og:url")] != expected:
            raise RuntimeError(f"{page}: og:url does not match its canonical")
        if title in titles or description in descriptions or expected in canonicals:
            raise RuntimeError(f"{page}: title, description, and canonical must be unique")
        if page.relative_to(root).as_posix() == "index.html" and title != SITE_NAME:
            raise RuntimeError(f"{page}: home title must be {SITE_NAME!r}, got {title!r}")
        titles.add(title)
        descriptions.add(description)
        canonicals.add(expected)
        if not is_error_page(root, page):
            sitemap_canonicals.add(expected)
        scripts = re.findall(
            r'<script\b[^>]*type=["\']application/ld\+json["\'][^>]*>(.*?)</script>',
            text,
            re.I | re.S,
        )
        if not any(
            {item.get("@type") for item in json.loads(script).get("@graph", [])}
            >= {"SoftwareApplication", "SoftwareSourceCode"}
            and DOI in script
            for script in scripts
        ):
            raise RuntimeError(f"{page}: missing required software JSON-LD")
    sitemap = ElementTree.parse(root / "sitemap.xml")
    locations = {node.text for node in sitemap.findall(".//{*}loc")}
    if locations != sitemap_canonicals:
        raise RuntimeError("sitemap URLs do not match generated HTML canonicals")
    robots = (root / "robots.txt").read_text(encoding="utf-8").splitlines()
    if robots != [
        "User-agent: *",
        "Allow: /",
        "Content-Signal: search=yes, ai-input=yes, ai-train=yes",
        f"Sitemap: {urljoin(SITE_URL, 'sitemap.xml')}",
    ]:
        raise RuntimeError("robots.txt must allow crawling, declare Content-Signal, and name the custom-domain sitemap")
    for asset in (
        "webmcp.js",
        ".well-known/security.txt",
        ".well-known/agent-skills/index.json",
        f".well-known/agent-skills/{SKILL_SLUG}/SKILL.md",
    ):
        target = root / asset
        if not target.is_file() or target.stat().st_size == 0:
            raise RuntimeError(f"missing {asset}")
    idx = json.loads((root / ".well-known/agent-skills/index.json").read_text(encoding="utf-8"))
    skill_bytes = (root / f".well-known/agent-skills/{SKILL_SLUG}/SKILL.md").read_bytes()
    expected_digest = "sha256:" + hashlib.sha256(skill_bytes).hexdigest()
    if idx.get("skills", [{}])[0].get("digest") != expected_digest:
        raise RuntimeError("agent-skills index.json digest mismatch")
    print(f"SEO validated for {len(html_pages)} HTML pages")


def on_post_build(config, **kwargs) -> None:
    enhance_site(Path(config["site_dir"]))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("site", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    (check_site if args.check else enhance_site)(args.site)
    return 0


if __name__ == "__main__":
    sys.exit(main())
