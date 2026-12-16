const buttons = [...document.querySelectorAll("[data-filter]")];
const topics = [...document.querySelectorAll("[data-topic]")];
const result = document.querySelector("#filter-result");
if (buttons.length) {
  document.querySelector(".filters").hidden = false;
  for (const button of buttons) {
    button.addEventListener("click", () => {
      const category = button.dataset.filter;
      for (const option of buttons) {
        option.setAttribute("aria-pressed", String(option === button));
      }
      let shown = 0;
      for (const topic of topics) {
        topic.hidden = category !== "all" && !topic.dataset.topic.split(" ").includes(category);
        if (!topic.hidden) shown++;
      }
      result.textContent = `${shown} analysis topics shown`;
    });
  }
}

const menu = document.querySelector(".mobile-menu");
menu?.addEventListener("click", (event) => {
  if (event.target.closest("a")) menu.open = false;
});
menu?.addEventListener("keydown", (event) => {
  if (event.key === "Escape" && menu.open) {
    menu.open = false;
    menu.querySelector("summary").focus();
  }
});

const copy = document.querySelector("#copy-install");
const feedback = document.querySelector("#copy-feedback");
if (copy && navigator.clipboard?.writeText) {
  copy.hidden = false;
  copy.addEventListener("click", async () => {
    try {
      await navigator.clipboard.writeText(document.querySelector("#install-command").textContent);
      feedback.textContent = "Installation command copied.";
      copy.textContent = "Copied";
    } catch {
      feedback.textContent = "Select and copy the installation command.";
    }
  });
}
