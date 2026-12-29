"use strict";
(() => {
  const term = new URLSearchParams(location.search).get("q")?.trim() || "";
  const input = document.querySelector(".side-search input");
  const status = document.getElementById("matches");
  const list = document.getElementById("results");
  input.value = term;
  if (!term) return;
  const normalize = text => text.normalize("NFKC").toLowerCase().replace(/[‐‑–—]/g, "-");
  const words = normalize(term).split(/\s+/);
  const hits = [];
  for (const [url, page, section, content] of impsIndex) {
    const label = normalize(page + " " + section);
    const text = normalize(content);
    const positions = words.map(word => text.indexOf(word));
    if (words.some((word, i) => !label.includes(word) && positions[i] < 0)) continue;
    const rank = words.filter(word => label.includes(word)).length;
    const pos = Math.min(...positions.filter(value => value >= 0), text.length);
    const start = pos === text.length ? 0 : Math.max(0, pos - 28);
    const end = start + 135;
    const item = document.createElement("li");
    const link = document.createElement("a");
    link.href = url;
    link.textContent = section ? page + " › " + section : page;
    const description = document.createElement("p");
    description.textContent = (start ? "…" : "") + content.slice(start, end) + (end < content.length ? "…" : "");
    item.append(link, description);
    hits.push({rank, item});
  }
  hits.sort((a, b) => b.rank - a.rank);
  status.textContent = hits.length ? "“" + term + "”匹配 " + hits.length + " 个章节。"
      : "没有找到“" + term + "”。请试试模块名或单个参数名。";
  list.replaceChildren(...hits.map(hit => hit.item));
})();
