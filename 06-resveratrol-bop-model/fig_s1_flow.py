"""Figure S1: PRISMA 2020 flow diagram (counts from the screening log in data/supporting/)."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({"font.family": "DejaVu Sans", "savefig.dpi": 300})
fig, ax = plt.subplots(figsize=(7.6, 8.6))
ax.axis("off")
ax.set_xlim(0, 10)
ax.set_ylim(-1.2, 15.6)


def box(x, y, w, h, t, fc="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02", fc=fc, ec="black", lw=0.8))
    ax.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=7.6)


def arr(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", lw=0.8))


ax.text(0.1, 15.35, "Database search (23 October 2026)", fontsize=8.4, weight="bold")
box(
    0.1,
    14.0,
    5.4,
    1.1,
    "Records identified\nPubMed n = 99; Web of Science n = 149; Scopus n = 202\nTotal n = 450",
)
box(0.3, 12.5, 5.0, 0.9, "Unique records after de-duplication\nn = 265")
box(6.1, 12.5, 3.6, 0.9, "Duplicates removed\nn = 185")
box(0.3, 11.0, 5.0, 0.9, "Full texts sought\nn = 91")
box(6.1, 11.0, 3.6, 0.9, "Excluded on title/abstract\nn = 174")
box(0.3, 9.5, 5.0, 0.9, "Full texts assessed\nn = 84")
box(6.1, 9.5, 3.6, 0.9, "Full text not retrieved, n = 7\n(Chinese-language, 5)")
box(0.3, 7.9, 5.0, 0.9, "Studies meeting eligibility criteria\nn = 67", fc="#f7f4ea")
box(
    6.1,
    7.5,
    3.8,
    1.6,
    "Excluded, n = 17\nnon-allergic/non-viral stimulus (8)\nnon-respiratory host cell (4)\nno pure-RES arm or no original data (4)\nformulation only (1)",
)
box(6.1, 6.2, 3.8, 0.9, "Identified by other methods\n(additional PubMed search), n = 1")
for a in [
    (2.8, 14.0, 2.8, 13.4),
    (5.3, 12.95, 6.1, 12.95),
    (2.8, 12.5, 2.8, 11.9),
    (5.3, 11.45, 6.1, 11.45),
    (2.8, 11.0, 2.8, 10.4),
    (5.3, 9.95, 6.1, 9.95),
    (2.8, 9.5, 2.8, 8.8),
    (5.3, 8.3, 6.1, 8.3),
]:
    arr(*a)
box(0.3, 5.0, 5.0, 0.9, "Studies included\nn = 68", fc="#e8eef7")
arr(2.8, 7.9, 2.8, 5.9)
arr(6.1, 6.65, 4.2, 5.9)
box(
    0.1,
    2.9,
    3.1,
    1.3,
    "Pre-clinical studies\n(primary analysis set)\nn = 60; 1,204 outcome rows\n178 experimental arms",
    fc="#e8eef7",
)
box(
    3.5,
    2.9,
    3.0,
    1.3,
    "External validation\n(sensitivity set)\nclinical n = 6\nin vivo, impure RES n = 1",
    fc="#f3f3f3",
)
box(6.8, 2.9, 3.1, 1.3, "Excluded as duplicate\ntrial report*\nn = 1", fc="#f3f3f3")
arr(1.8, 5.0, 1.65, 4.2)
arr(3.2, 5.0, 5.0, 4.2)
arr(4.6, 5.0, 8.3, 4.2)
box(
    0.1,
    0.9,
    3.1,
    1.3,
    "Encoded in the network\n1,012 rows\n(192 rows outside\nthe network domains)",
    fc="#f3f3f3",
)
arr(1.65, 2.9, 1.65, 2.2)
ax.text(
    0.1,
    0.2,
    "*R078 shares the trial registration of R079 and was excluded as a duplicate population.",
    fontsize=7,
)
fig.savefig("FigS1_flow.png", bbox_inches="tight")
plt.close(fig)
