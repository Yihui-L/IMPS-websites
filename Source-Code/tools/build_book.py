"""Rebuild the IMPS manual with Python 3.9+; --check validates without writing."""
import argparse
import json
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urlsplit

TOOLS = Path(__file__).resolve().parent
SRC = TOOLS.parent
ROOT = SRC.parent
SITE = "https://yihui-l.github.io/IMPS-websites/"
GITHUB = "https://github.com/Yihui-L/IMPS-websites"
PROGRAM_NAME = "Integrated Modeling Program for Stellarators"
PAGES = {
    "home": "IMPS · 仿星器集成建模程序",
    "index": "使用手册",
    "workflow": "IMPS框架流程图",
    "install": "程序下载与编译",
    "ipo": "模块间数据交接",
    "coupling": "正向平衡-输运迭代",
    "inverse": "逆向平衡-输运求源",
    "optimization": "外嵌优化",
    "vmec": "VMEC",
    "desc": "DESC",
    "t3d": "T3D",
    "sfincs": "SFINCS",
    "io": "IMPS-IO",
    "search": "搜索手册",
}
GROUPS = {
    "manual": ("使用手册", ("workflow", "install", "ipo")),
    "functions": ("功能介绍", ("coupling", "inverse", "optimization")),
    "modules": ("程序模块", ("vmec", "desc", "t3d", "sfincs", "io")),
}
PARENT = {key: group for group, (_, keys) in GROUPS.items() for key in keys}
CHAPTERS = ["home", "index", *PARENT]


def path(key):
    return ROOT / "index.html" if key == "home" else SRC / f"{key}.html"


def header_link(match):
    level, anchor, label = match.groups()
    return (f'<{level} id="{anchor}">{label}'
            f'<a class="headerlink" aria-label="链接至{label}" href="#{anchor}">¶</a></{level}>')


def render(key, body):
    prefix = "Source-Code/" if key == "home" else ""
    home = "index.html" if prefix else "../index.html"
    title = PAGES[key]
    page_title = f"{title} | {PROGRAM_NAME}" if key == "home" else f"{title} · IMPS 仿星器集成建模手册"
    canonical = SITE if prefix else SITE + "Source-Code/" + path(key).name

    def link(k, label=None, rel=""):
        here = ' aria-current="page"' if key == k else ""
        kind = f' rel="{rel}"' if rel else ""
        href = home if k == "home" else prefix + path(k).name
        return f'<a href="{href}"{here}{kind}>{label or PAGES[k]}</a>'

    def parent_link(group):
        if group == "manual":
            return link("index")
        return f'<a href="{prefix}index.html#{group}">{GROUPS[group][0]}</a>'

    groups = []
    for group, (_, keys) in GROUPS.items():
        items = "\n".join(f"        <li>{link(k)}</li>" for k in keys)
        groups.append(f'    <section><h2>{parent_link(group)}</h2>\n      <ul>\n{items}\n      </ul>\n    </section>')
    links = "\n".join(groups)
    crumbs = [link("home", "手册首页")]
    if key != "home":
        if key in PARENT:
            crumbs.append(parent_link(PARENT[key]))
        crumbs.append(title)
    trail = '<span aria-hidden="true">›</span>'.join(crumbs)
    scripts = order = ""
    if key == "search":
        scripts = '\n  <script defer src="search-index.js"></script>\n  <script defer src="search.js"></script>'
    else:
        i = CHAPTERS.index(key)
        prev_link = link(CHAPTERS[i - 1], "← " + PAGES[CHAPTERS[i - 1]], "prev") if i else ""
        next_link = (link(CHAPTERS[i + 1], PAGES[CHAPTERS[i + 1]] + " →", "next")
                     if i + 1 < len(CHAPTERS) else "")
        order = f'<nav aria-label="章节导览" class="reading-order">{prev_link}{next_link}</nav>'
    body = re.sub(r'<(h[23]) id="([\w-]+)">([^<>]*)</\1>', header_link, body)
    return f'''<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{page_title}</title>
  <link rel="canonical" href="{canonical}">
  <link rel="stylesheet" href="{prefix}styles.css">{scripts}
</head>
<body>
<a class="skip-link" href="#main">跳到正文</a>
<aside class="doc-sidebar sidebar" id="doc-sidebar" aria-label="手册目录">
  <div class="side-head">
    <a href="{home}" class="side-brand">
      <svg viewBox="0 0 40 40" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true">
        <ellipse cx="20" cy="20" rx="16" ry="9" transform="rotate(-30 20 20)"/>
        <ellipse cx="20" cy="20" rx="12" ry="6.5" transform="rotate(-30 20 20)"/>
        <ellipse cx="20" cy="20" rx="7.9" ry="4" transform="rotate(-30 20 20)"/>
      </svg><span>IMPS<small lang="en">{PROGRAM_NAME}</small></span>
    </a>
    <form class="side-search" role="search" action="{prefix}search.html" method="get">
      <input type="search" name="q" placeholder="搜索模块、输入或物理量" aria-label="搜索全部手册" required>
    </form>
  </div>
  <nav class="side-toc" aria-label="全站目录">
{links}
  </nav>
</aside>
<div class="doc-body" id="top"><div class="doc-sheet">
  <nav class="crumbs" aria-label="面包屑">{trail}</nav>
  <main id="main" class="document">
    <h1>{title}</h1>
    <div class="topic">
{body}
    </div>
    {order}
  </main>
  <footer class="doc-footer">
    <a href="{GITHUB}/tree/main/Source-Code/IMPS">IMPS 源码</a>
    <a href="{GITHUB}/blob/main/Source-Code/SOURCE_VERSION.md">版本与来源</a>
    <a href="#top">回到页首 ↑</a>
  </footer>
</div></div>
</body>
</html>
'''


class Chapter(HTMLParser):
    """Extract searchable chapters from the same fragments used to build pages."""
    def __init__(self, key, source):
        super().__init__()
        self.sections = []
        self.key = key
        self.title = self.anchor = ""
        self.words = []
        self.in_heading = False
        self.feed(source)
        self.close()
        self.flush()

    def flush(self):
        body = " ".join(" ".join(self.words).split())
        if self.title or body:
            url = "../index.html" if self.key == "home" else path(self.key).name
            page = PAGES[self.key]
            if self.key in PARENT:
                page = GROUPS[PARENT[self.key]][0] + " › " + page
            self.sections.append([url + self.anchor, page, self.title.strip(), body])
        self.words = []

    def handle_starttag(self, tag, attrs):
        if tag == "h2":
            self.flush()
            self.anchor = "#" + dict(attrs)["id"]
            self.in_heading = True
            self.title = ""

    def handle_data(self, data):
        if self.in_heading:
            self.title += data
        else:
            self.words.append(data)

    def handle_endtag(self, tag):
        if tag == "h2":
            self.in_heading = False


class Audit(HTMLParser):
    def __init__(self, filename, source):
        super().__init__()
        self.filename = filename
        self.ids = set()
        self.refs = []
        self.heading = 0
        self.in_main = False
        self.feed(source)
        self.close()
        if not self.heading:
            raise ValueError(f"{filename}: missing h1")

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "main":
            self.in_main = True
        if self.in_main and re.fullmatch("h[1-6]", tag):
            level = int(tag[1])
            if level > self.heading + 1 or (level == 1 and self.heading):
                raise ValueError(f"{self.filename}: bad heading hierarchy: {tag}")
            self.heading = level
        if "id" in attrs:
            name = attrs["id"]
            if name in self.ids:
                raise ValueError(f"{self.filename}: duplicate id: {name}")
            self.ids.add(name)
        for attr in ("src", "href", "action"):
            if attr in attrs:
                self.refs.append(attrs[attr])

    def handle_endtag(self, tag):
        if tag == "main":
            self.in_main = False


def build(check):
    pages = {}
    sections = []
    for key in PAGES:
        fragment = (TOOLS / "chapters" / f"{key}.inc").read_text(encoding="utf8").strip()
        fragment = fragment.replace("{{program_name}}", PROGRAM_NAME)
        pages[path(key)] = render(key, fragment)
        if key != "search":
            sections.extend(Chapter(key, fragment).sections)
    docs = {page: Audit(page, body) for page, body in pages.items()}
    docs[path("search")].refs.extend(item[0] for item in sections)
    pages[SRC / "search-index.js"] = "const impsIndex = " + json.dumps(sections, ensure_ascii=False, indent=2) + ";\n"
    for page, doc in docs.items():
        for ref in doc.refs:
            dest = urlsplit(ref)
            if dest.scheme == "https":
                for part in ("blob", "tree"):
                    prefix = f"{GITHUB}/{part}/main/"
                    if ref.startswith(prefix):
                        source = (ROOT / ref[len(prefix):].split("#")[0]).resolve()
                        if ROOT not in source.parents or not source.exists():
                            raise ValueError(f"{page.name}: missing public source {ref}")
                continue
            target = (page.parent / dest.path).resolve() if dest.path else page
            if (dest.scheme or dest.netloc or ROOT not in target.parents or
                    (target not in pages and not target.is_file()) or
                    (dest.fragment and (target not in docs or dest.fragment not in docs[target].ids))):
                raise ValueError(f"{page.name}: broken or nonportable link {ref}")
    for asset in re.findall(r'url\("([^"]+)"\)', (SRC / "styles.css").read_text(encoding="utf8")):
        if not (SRC / asset).is_file():
            raise ValueError(f"Missing asset: {asset}")
    for page, source in pages.items():
        if check:
            if not page.is_file() or page.read_bytes() != source.encode("utf8"):
                raise ValueError(f"Rebuild required: {page.name}")
        else:
            page.write_bytes(source.encode("utf8"))
    print(f"{'Verified' if check else 'Built'} {len(docs)} pages, {len(sections)} search entries, "
          f"{sum(len(d.refs) for d in docs.values())} references.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    build(parser.parse_args().check)
