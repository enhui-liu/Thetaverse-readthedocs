// Theme preference for the independent website. The documentation keeps the
// Sphinx theme switcher; this script provides the same explicit light/dark
// choice without depending on the documentation build.
const root = document.documentElement;
const themeButtons = [...document.querySelectorAll("[data-theme-toggle]")];
const themeMeta = document.querySelector('meta[name="theme-color"]');
const systemTheme = window.matchMedia("(prefers-color-scheme: dark)");
const storageKey = "thetaverse-site-theme";

const readStoredTheme = () => {
  try {
    const value = window.localStorage.getItem(storageKey);
    return value === "light" || value === "dark" ? value : null;
  } catch {
    return null;
  }
};

const storeTheme = (theme) => {
  try {
    window.localStorage.setItem(storageKey, theme);
  } catch {
    // The selected theme still applies when storage is unavailable.
  }
};

const applyTheme = (theme) => {
  root.dataset.theme = theme;
  const nextTheme = theme === "dark" ? "light" : "dark";
  for (const button of themeButtons) {
    button.setAttribute("aria-label", `Switch to ${nextTheme} theme`);
    const label = button.querySelector("[data-theme-label]");
    const icon = button.querySelector("[data-theme-icon]");
    if (label) label.textContent = nextTheme === "dark" ? "Dark" : "Light";
    if (icon) icon.textContent = theme === "dark" ? "☀" : "☾";
  }
  if (themeMeta) {
    const canvas = getComputedStyle(root).getPropertyValue("--tv-canvas").trim();
    if (canvas) themeMeta.setAttribute("content", canvas);
  }
};

applyTheme(readStoredTheme() ?? "light");

for (const button of themeButtons) {
  button.addEventListener("click", () => {
    const theme = root.dataset.theme === "dark" ? "light" : "dark";
    storeTheme(theme);
    applyTheme(theme);
  });
}

const followSystemTheme = (event) => {
  if (!readStoredTheme()) applyTheme(event.matches ? "dark" : "light");
};

if (systemTheme.addEventListener) {
  systemTheme.addEventListener("change", followSystemTheme);
} else if (systemTheme.addListener) {
  systemTheme.addListener(followSystemTheme);
}

window.addEventListener("storage", (event) => {
  if (event.key !== storageKey) return;
  applyTheme(readStoredTheme() ?? "light");
});
