// Search dialog, on top of the Pagefind index built by Calepin.
// Same name as the script of the parent theme, which it replaces.
(() => {
  "use strict";
  const dialog = document.querySelector("[data-sv-search]");
  if (!dialog) return;

  const MAX_PAGES = 12, MAX_SECTIONS = 4, DELAY = 120;
  const input = dialog.querySelector("input");
  const list = dialog.querySelector("ul");
  const message = dialog.querySelector(".sv-search-message");
  const detail = dialog.querySelector("[data-sv-search-detail]");
  const bundle = new URL(dialog.dataset.bundle.replace(/\/?$/, "/"), location.href);
  const mac = /Mac|iPhone|iPad/.test(navigator.platform);
  let engine = null, timer = 0, token = 0, active = -1;

  if (mac) document.querySelectorAll("[data-sv-search-mod]").forEach((k) => { k.textContent = "⌘"; });

  // The index is only loaded when the dialog is opened for the first time
  function load() {
    engine ??= import(new URL("pagefind.js", bundle)).then(async (pagefind) => {
      await pagefind.options({ baseUrl: new URL("..", bundle).pathname });
      await pagefind.init();
      return pagefind;
    }).catch((error) => { engine = null; throw error; });
    return engine;
  }

  function open() {
    if (dialog.open) return;
    dialog.showModal();
    document.documentElement.classList.add("sv-search-open");
    input.select();
    load().catch(() => say("The search index could not be loaded."));
  }

  function say(text) {
    message.textContent = text;
    message.hidden = !text;
  }

  function select(index, scroll = true) {
    const items = list.children;
    items[active]?.setAttribute("aria-selected", "false");
    active = items.length ? (index + items.length) % items.length : -1;
    const item = items[active];
    if (!item) { input.removeAttribute("aria-activedescendant"); return; }
    item.setAttribute("aria-selected", "true");
    input.setAttribute("aria-activedescendant", item.id);
    if (scroll) item.scrollIntoView({ block: "nearest" });
  }

  function clear() {
    list.replaceChildren();
    input.setAttribute("aria-expanded", "false");
    select(0);
  }

  // One entry per matching section: "Page > Section"
  function entry(page, section, index) {
    const item = document.createElement("li");
    item.id = `sv-search-${index}`;
    item.setAttribute("role", "option");
    item.setAttribute("aria-selected", "false");
    const link = document.createElement("a");
    link.href = section.url;
    link.tabIndex = -1;
    const title = document.createElement("span");
    title.className = "sv-search-title";
    const names = section.title && section.title !== page ? [page, section.title] : [page];
    for (const name of names) {
      const part = document.createElement("span");
      part.textContent = name;
      title.append(part);
    }
    const excerpt = document.createElement("span");
    excerpt.className = "sv-search-excerpt";
    excerpt.innerHTML = section.excerpt; // Escaped by Pagefind, except for its <mark> tags
    link.append(title, excerpt);
    item.append(link);
    return item;
  }

  // Pagefind falls back on very short prefixes when a word is not in the index
  function matches(page, query) {
    const text = `${page.meta.title} ${page.content}`.toLowerCase();
    return query.toLowerCase().split(/\s+/).some((word) => text.includes(word.slice(0, Math.max(3, Math.ceil(0.6 * word.length)))));
  }
  // The release notes mention most of the functions: they come after the reference pages
  const isNews = (page) => Number(page.url.includes("/release_notes.html"));

  async function search() {
    const query = input.value.trim(), current = ++token;
    if (!query) { clear(); say(""); return; }
    try {
      const pagefind = await load();
      const found = await pagefind.search(query);
      const data = await Promise.all(found.results.slice(0, MAX_PAGES).map((r) => r.data()));
      if (current !== token) return;
      const pages = data.filter((page) => matches(page, query));
      pages.sort((a, b) => isNews(a) - isNews(b));
      const items = [];
      for (const page of pages) {
        const sections = page.sub_results.length ? page.sub_results.slice(0, MAX_SECTIONS) : [page];
        for (const section of sections) items.push(entry(page.meta.title, section, items.length));
      }
      list.replaceChildren(...items);
      list.scrollTop = 0;
      input.setAttribute("aria-expanded", String(items.length > 0));
      active = -1;
      select(0);
      say(items.length ? "" : `No results for “${query}”`);
    } catch {
      if (current === token) { clear(); say("The search index could not be loaded."); }
    }
  }

  function setDetail(on) {
    dialog.classList.toggle("is-detailed", on);
    detail.setAttribute("aria-pressed", String(on));
    try { localStorage.setItem("sv-search-detail", on ? "1" : "0"); } catch { /* storage disabled */ }
  }
  let detailed = true;
  try { detailed = localStorage.getItem("sv-search-detail") !== "0"; } catch { /* storage disabled */ }
  setDetail(detailed);

  document.querySelectorAll("[data-sv-search-open]").forEach((b) => b.addEventListener("click", open));
  dialog.querySelector("[data-sv-search-close]").addEventListener("click", () => dialog.close());
  dialog.querySelector("[data-sv-search-clear]").addEventListener("click", () => { input.value = ""; search(); input.focus(); });
  detail.addEventListener("click", () => { setDetail(!dialog.classList.contains("is-detailed")); input.focus(); });
  dialog.addEventListener("close", () => document.documentElement.classList.remove("sv-search-open"));
  dialog.addEventListener("click", (e) => {
    // A click on the backdrop targets the dialog itself
    const box = dialog.getBoundingClientRect();
    const inside = e.clientX >= box.left && e.clientX <= box.right && e.clientY >= box.top && e.clientY <= box.bottom;
    if ((e.target === dialog && !inside) || (e.target.closest("li a") && !e.metaKey && !e.ctrlKey && !e.shiftKey)) dialog.close();
  });

  input.addEventListener("input", () => { clearTimeout(timer); timer = setTimeout(search, DELAY); });
  input.addEventListener("keydown", (e) => {
    if (e.isComposing) return;
    if (e.key === "ArrowDown") { e.preventDefault(); select(active + 1); }
    else if (e.key === "ArrowUp") { e.preventDefault(); select(active - 1); }
    else if (e.key === "Enter") { e.preventDefault(); list.children[active]?.querySelector("a").click(); }
  });
  list.addEventListener("mousemove", (e) => {
    const index = [...list.children].indexOf(e.target.closest("li"));
    if (index >= 0 && index !== active) select(index, false);
  });

  document.addEventListener("keydown", (e) => {
    const typing = e.target.closest?.("input, textarea, select, [contenteditable]");
    const shortcut = (e.metaKey || e.ctrlKey) && !e.altKey && !e.shiftKey && e.key.toLowerCase() === "k";
    const slash = e.key === "/" && !e.metaKey && !e.ctrlKey && !e.altKey && !typing;
    if (!shortcut && !slash) return;
    e.preventDefault();
    if (shortcut && dialog.open) dialog.close(); else open();
  });
})();
