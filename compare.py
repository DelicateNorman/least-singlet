"""Show the two corrections, with the common leading term removed."""

from itertools import islice
import matplotlib.pyplot as plt
from octa import table

data = list(islice(table(), 8))
n = [z[0] for z in data]
fig, ax = plt.subplots(figsize=(8, 3.45))
fig.subplots_adjust(left=0.12, right=0.83, bottom=0.21, top=0.85)
ink = "#162f4c"
ax.set_title(
    "Same second moment, different singlet probabilities",
    loc="left",
    pad=13,
    fontsize=14,
    color=ink,
    weight="bold",
)
ax.set_xscale("log", base=2)
for name, ix, limit, col, mark in [
    ("Octahedron", 4, -2.25, "#ad490f", "s"),
    ("Tetrahedron", 3, -2.5, "#056457", "o"),
]:
    ax.axhline(limit, lw=1, ls=(0, (3, 3)), color=col, alpha=0.7)
    ax.plot(n, [z[ix] for z in data], marker=mark, ms=5, color=col, lw=2)
    ax.text(
        2100, limit + 0.04, name, fontsize=11, weight="bold", color=col, va="center"
    )
    ax.text(
        2100,
        limit - 0.025,
        "limit  " + str(limit).replace("-", "−"),
        fontsize=10,
        color=col,
        va="center",
    )
ax.set_xlim(9, 1830)
ax.set_ylim(-2.58, -1.8)
ax.set_xticks(n, labels=n)
ax.set_yticks([-2.5, -2.25, -2, -1.85])
ax.set_xlabel("Number of spins  $N$", labelpad=6, color=ink)
ax.set_ylabel(r"$N\,(N^{3/2}p/L_0-1)$", color=ink, fontsize=12)
ax.spines[:].set_visible(False)
ax.tick_params(length=0, labelcolor=ink)
ax.set_axisbelow(True)
ax.grid(axis="x", lw=0.6, color="#d9e1e8")
fig.savefig("compare.png", dpi=240, bbox_inches="tight", pad_inches=0.12)
