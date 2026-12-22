"""Render a ThetaVerse-native capability-category figure from the runtime catalog."""

from __future__ import annotations

import contextlib
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from thetaverse.capabilities import AUDIT_DATE, capability_matrix

for font_path in (
    r"C:\Windows\Fonts\arial.ttf",
    r"C:\Windows\Fonts\arialbd.ttf",
    r"C:\Windows\Fonts\ariali.ttf",
):
    with contextlib.suppress(Exception):
        fm.fontManager.addfont(font_path)

plt.rcParams["font.family"] = "Arial"
plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["pdf.fonttype"] = 42

LIGHT = "#EAF2F8"
NAVY = "#1F4560"
CELL = "#2E5F78"
INK = "#000000"
FOOT = "#41596B"
WHITE = "#FFFFFF"

FIG_W = 11.6
MARGIN_X = 0.32
TABLE_W = FIG_W - 2 * MARGIN_X
COL_CATEGORY, COL_CAPABILITY, COL_IMPLEMENTATION = 1.55, 2.05, 7.36
X_CATEGORY = MARGIN_X
X_CAPABILITY = X_CATEGORY + COL_CATEGORY
X_IMPLEMENTATION = X_CAPABILITY + COL_CAPABILITY
TABLE_R = X_IMPLEMENTATION + COL_IMPLEMENTATION
assert abs(TABLE_R - (MARGIN_X + TABLE_W)) < 1e-9

HEADER_H = 0.92
ROW_BASE, ROW_PER_LINE, ROW_MIN = 0.14, 0.155, 0.42
BODY_FS, CAPABILITY_FS, CATEGORY_FS, SMALL_FS = 8.2, 8.4, 7.8, 7.0

ROWS = [(row["category"], row["capability"], row["thetaverse"]) for row in capability_matrix()]


def wrap(text: str, width: int) -> list[str]:
    return textwrap.wrap(
        text,
        width=width,
        break_long_words=True,
        break_on_hyphens=False,
    ) or [""]


row_lines = []
for category, capability, implementation in ROWS:
    category_lines = wrap(category, 18)
    capability_lines = wrap(capability, 24)
    implementation_lines = wrap(implementation, 92)
    line_count = max(len(category_lines), len(capability_lines), len(implementation_lines))
    height = max(ROW_MIN, ROW_PER_LINE * line_count + ROW_BASE)
    row_lines.append((category_lines, capability_lines, implementation_lines, height))

categories = []
for category, *_ in ROWS:
    if not categories or categories[-1] != category:
        categories.append(category)

category_spans: dict[str, tuple[int, int]] = {}
for index, (category, *_) in enumerate(ROWS):
    low, high = category_spans.get(category, (index, index))
    category_spans[category] = (low, max(high, index))

body_h = sum(row[3] for row in row_lines)
foot_lines = [
    f"Catalog audit date: {AUDIT_DATE}. Rows are generated from the ThetaVerse runtime capability catalog.",
    "Interface availability is not biological validation, complete workflow execution or equivalence to another implementation.",
    "Optional adapters require separately installed tools and databases; real-tool evidence is recorded by external.verification_matrix().",
    "Evidence and validation boundaries: docs/usage/capability-matrix.md and docs/usage/evidence.md.",
]
FOOT_H = 0.28 + 0.16 * len(foot_lines)
FIG_H = HEADER_H + body_h + FOOT_H + 0.28


def y_from_top(value: float) -> float:
    return FIG_H - value


fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=300)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, FIG_W)
ax.set_ylim(0, FIG_H)
ax.axis("off")

ax.add_patch(
    Rectangle(
        (X_CATEGORY, y_from_top(HEADER_H)),
        TABLE_W,
        HEADER_H,
        facecolor=LIGHT,
        edgecolor="none",
    )
)
ax.text(
    (X_CATEGORY + X_CAPABILITY) / 2,
    y_from_top(0.40),
    "Category",
    ha="center",
    va="center",
    fontsize=10.5,
    fontweight="bold",
    color=NAVY,
)
ax.text(
    (X_CAPABILITY + X_IMPLEMENTATION) / 2,
    y_from_top(0.40),
    "Capability",
    ha="center",
    va="center",
    fontsize=10.5,
    fontweight="bold",
    color=NAVY,
)
ax.text(
    (X_IMPLEMENTATION + TABLE_R) / 2,
    y_from_top(0.36),
    "ThetaVerse implementation",
    ha="center",
    va="center",
    fontsize=15.0,
    fontweight="bold",
    color=NAVY,
)
ax.text(
    (X_IMPLEMENTATION + TABLE_R) / 2,
    y_from_top(0.68),
    "Native analysis, readers, adapters and explicit evidence boundaries",
    ha="center",
    va="center",
    fontsize=8.0,
    color=NAVY,
)

y = HEADER_H
for _, (_, _, _, height) in zip(ROWS, row_lines):
    bottom = y + height
    ax.add_patch(
        Rectangle(
            (X_CAPABILITY, y_from_top(bottom)),
            COL_CAPABILITY,
            height,
            facecolor=CELL,
            edgecolor="none",
        )
    )
    ax.add_patch(
        Rectangle(
            (X_IMPLEMENTATION, y_from_top(bottom)),
            COL_IMPLEMENTATION,
            height,
            facecolor=CELL,
            edgecolor="none",
        )
    )
    middle = y_from_top(y + height / 2)
    ax.text(
        (X_CAPABILITY + X_IMPLEMENTATION) / 2,
        middle,
        "\n".join(capability_lines),
        ha="center",
        va="center",
        fontsize=CAPABILITY_FS,
        color=WHITE,
        linespacing=1.28,
    )
    ax.text(
        (X_IMPLEMENTATION + TABLE_R) / 2,
        middle,
        "\n".join(implementation_lines),
        ha="center",
        va="center",
        fontsize=BODY_FS,
        color=WHITE,
        linespacing=1.28,
    )
    y = bottom

body_bottom = y
y = HEADER_H
for index, ((category, *_), (_, _, _, height)) in enumerate(zip(ROWS, row_lines)):
    y += height
    is_last = index == len(ROWS) - 1 or ROWS[index + 1][0] != category
    if not is_last:
        ax.plot([X_CAPABILITY, TABLE_R], [y_from_top(y), y_from_top(y)], color=INK, lw=0.45)

for category in categories:
    low, high = category_spans[category]
    block_h = sum(row_lines[index][3] for index in range(low, high + 1))
    top = y
    y += block_h
    ax.add_patch(
        Rectangle(
            (X_CATEGORY, y_from_top(y)),
            COL_CATEGORY,
            block_h,
            facecolor=LIGHT,
            edgecolor="none",
        )
    )
    ax.plot([X_CATEGORY, TABLE_R], [y_from_top(y), y_from_top(y)], color=INK, lw=1.5)
    label_lines = wrap(category, 18)
    label_y = y_from_top(top + min(0.42, block_h / 2))
    ax.text(
        X_CATEGORY + COL_CATEGORY / 2,
        label_y,
        "\n".join(label_lines),
        ha="center",
        va="center",
        fontsize=CATEGORY_FS,
        fontweight="bold",
        color=NAVY,
        linespacing=1.22,
    )

for x_value in (X_CATEGORY, X_CAPABILITY, X_IMPLEMENTATION):
    ax.plot(
        [x_value, x_value],
        [y_from_top(body_bottom), y_from_top(HEADER_H)],
        color=INK,
        lw=0.5,
    )
ax.add_patch(
    Rectangle(
        (X_CATEGORY, y_from_top(body_bottom)),
        TABLE_W,
        body_bottom,
        facecolor="none",
        edgecolor=INK,
        lw=1.3,
    )
)
ax.plot([X_CATEGORY, TABLE_R], [y_from_top(HEADER_H), y_from_top(HEADER_H)], color=INK, lw=1.5)

foot_y = body_bottom + 0.16
for line in foot_lines:
    for sub_line in wrap(line, 145):
        ax.text(
            X_CATEGORY,
            y_from_top(foot_y),
            sub_line,
            ha="left",
            va="top",
            fontsize=SMALL_FS,
            color=FOOT,
        )
        foot_y += 0.14
    foot_y += 0.035

output_dir = Path(__file__).resolve().parent
fig.savefig(output_dir / "capability_categories.png", dpi=300)
fig.savefig(output_dir / "capability_categories.svg")
svg_path = output_dir / "capability_categories.svg"
svg_path.write_text(
    "\n".join(line.rstrip() for line in svg_path.read_text(encoding="utf-8").splitlines()) + "\n",
    encoding="utf-8",
)
fig.savefig(output_dir / "capability_categories.pdf")
print(f"rows={len(ROWS)} categories={len(categories)} size={FIG_W:.2f}x{FIG_H:.2f}in")
print(f"px~{FIG_W * 300:.0f}x{FIG_H * 300:.0f}")
