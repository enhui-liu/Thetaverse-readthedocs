// Documentation shell enhancements: accessible names, keyboard-scrollable
// regions, current-page navigation, and a browser chrome colour that follows
// the active Sphinx theme. The theme remains responsible for navigation and
// colour-mode behaviour.
document.addEventListener("DOMContentLoaded", () => {
  const root = document.documentElement;

  const searchDialog = document.querySelector("#pst-search-dialog");
  if (searchDialog && !searchDialog.getAttribute("aria-label")) {
    searchDialog.setAttribute("aria-label", "Search documentation");
  }

  for (const button of document.querySelectorAll(".search-button__button")) {
    const label = button.textContent?.replace(/\s+/g, " ").trim();
    if (label) button.setAttribute("aria-label", label);
  }

  for (const summary of document.querySelectorAll(".bd-sidenav summary")) {
    if (summary.getAttribute("aria-label")) continue;
    const link = summary.closest("li")?.querySelector(":scope > a");
    const label = link?.textContent?.trim();
    if (label) summary.setAttribute("aria-label", `Toggle ${label}`);
  }

  for (const link of document.querySelectorAll(".bd-links li.current:not(:has(li.current)) > a")) {
    link.setAttribute("aria-current", "page");
  }

  // A long dotted name of the navigation tree wraps after a dot, not inside a
  // word. The zero-width space only marks the break; copied text keeps the name.
  for (const link of document.querySelectorAll(".bd-links a.reference.internal")) {
    if (!/^\S+\.\S+$/.test(link.textContent || "")) continue;
    for (const node of link.childNodes) {
      if (node.nodeType === Node.TEXT_NODE && node.nodeValue.includes(".")) {
        node.nodeValue = node.nodeValue.replace(/\./g, ".\u200b");
      }
    }
  }

  let regionCounter = 0;
  const nextRegionLabel = (element, base) => {
    if (!element.dataset.tvRegionLabel) {
      regionCounter += 1;
      element.dataset.tvRegionLabel = `${base} ${regionCounter}`;
    }
    return element.dataset.tvRegionLabel;
  };

  const enableScrollableRegion = (element, label) => {
    if (!element) return;
    if (element.scrollWidth <= element.clientWidth) return;
    if (!element.hasAttribute("tabindex") || element.getAttribute("tabindex") === "-1") {
      element.setAttribute("tabindex", "0");
    }
    if (!element.hasAttribute("role")) element.setAttribute("role", "region");
    if (!element.hasAttribute("aria-label")) element.setAttribute("aria-label", label);
  };

  const observedScrollables = new WeakSet();
  const enhanceScrollable = (element, label) => {
    if (!element) return;
    enableScrollableRegion(element, label);
    if (!observedScrollables.has(element)) {
      observedScrollables.add(element);
      new MutationObserver(() => enableScrollableRegion(element, label)).observe(element, {
        attributes: true,
        attributeFilter: ["tabindex"],
      });
    }
  };

  const enhanceScrollableRegions = () => {
    for (const pre of document.querySelectorAll(".bd-content pre")) {
      enhanceScrollable(pre, nextRegionLabel(pre, "Scrollable code block"));
    }
    for (const wrapper of document.querySelectorAll(
      ".bd-content .table-wrapper, .bd-content .pst-scrollable-table-container"
    )) {
      enhanceScrollable(wrapper, nextRegionLabel(wrapper, "Scrollable table"));
    }
    for (const output of document.querySelectorAll(
      ".cell_output .output.text_html, .nboutput .output_area.rendered_html"
    )) {
      enhanceScrollable(output, nextRegionLabel(output, "Scrollable notebook output"));
    }
  };

  enhanceScrollableRegions();
  requestAnimationFrame(enhanceScrollableRegions);
  window.addEventListener("load", enhanceScrollableRegions);
  setTimeout(enhanceScrollableRegions, 0);
  if (document.fonts?.ready) document.fonts.ready.then(enhanceScrollableRegions);
  let focusAttempts = 0;
  const focusTimer = setInterval(() => {
    enhanceScrollableRegions();
    focusAttempts += 1;
    if (focusAttempts >= 40) clearInterval(focusTimer);
  }, 250);
  new MutationObserver(enhanceScrollableRegions).observe(document.body, {
    childList: true,
    subtree: true,
    attributes: true,
    attributeFilter: ["tabindex"],
  });
  let resizeFrame;
  window.addEventListener("resize", () => {
    cancelAnimationFrame(resizeFrame);
    resizeFrame = requestAnimationFrame(enhanceScrollableRegions);
  });

  const themeMeta = document.querySelector('meta[name="theme-color"]');
  const syncThemeColor = () => {
    if (!themeMeta) return;
    const canvas = getComputedStyle(root).getPropertyValue("--tv-canvas").trim();
    if (canvas) themeMeta.setAttribute("content", canvas);
  };
  syncThemeColor();
  new MutationObserver(syncThemeColor).observe(root, {
    attributes: true,
    attributeFilter: ["data-theme"],
  });
});
