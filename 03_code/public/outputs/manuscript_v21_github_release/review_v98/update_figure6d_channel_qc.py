# Public source snapshot: replace <PROJECT_ROOT> with the workspace root before running.
from pathlib import Path
import csv
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.stats import ttest_ind

ROOT = Path(r"<PROJECT_ROOT>/outputs/manuscript_v21_github_release")
DATA = ROOT / "04_data/processed/wetlab/antibacterial_counts_20261022.csv"
FIGURE = ROOT / "02_figures/main/Figure_06.png"
TIFF = ROOT / "02_figures/high_resolution_tiff/Figure_06.tif"
AUDIT = ROOT / "07_audit/antibacterial_channel_fix_20261031"
AUDIT.mkdir(parents=True, exist_ok=True)

values = {"Control": [], "Baicalein": [], "SHXD formula 125": []}
with open(DATA, encoding="utf-8-sig", newline="") as handle:
    for row in csv.DictReader(handle):
        if row["assay"] == "live_dead_red":
            values[row["group"]].append(int(re.search(r"(\d+) spots", row["result"]).group(1)))
expected = {"Control": [0, 0], "Baicalein": [618, 565], "SHXD formula 125": [514, 470, 671]}
assert values == expected, values
order = ["Control", "Baicalein", "SHXD formula 125"]
arrays = [np.asarray(values[group], dtype=float) for group in order]
means = np.asarray([a.mean() for a in arrays])
sds = np.asarray([a.std(ddof=1) for a in arrays])
p_control_baicalein = ttest_ind(arrays[0], arrays[1], equal_var=False).pvalue
p_control_formula = ttest_ind(arrays[0], arrays[2], equal_var=False).pvalue
p_baicalein_formula = ttest_ind(arrays[1], arrays[2], equal_var=False).pvalue
assert p_control_baicalein < 0.05 and p_control_formula < 0.05 and p_baicalein_formula > 0.05

plt.rcParams.update({"font.family": "Arial", "axes.unicode_minus": False})
fig, ax = plt.subplots(figsize=(12.86, 11.30), dpi=100)
x = np.arange(3)
ax.bar(x, means, yerr=sds, width=0.62, color=["#222222", "#8C8C8C", "#C00000"],
       edgecolor="black", linewidth=2.0, capsize=12,
       error_kw={"elinewidth": 2.2, "capthick": 2.2})
ax.set_xticks(x, ["Control", "Baicalein", "SHXD\nformula"])
ax.set_ylabel("Dead bacteria (red spots/field)", fontsize=28, labelpad=18)
ax.set_ylim(0, 1000)
ax.set_yticks([0, 200, 400, 600, 800])
ax.tick_params(axis="x", labelsize=26, length=0, pad=14)
ax.tick_params(axis="y", labelsize=26, direction="out", length=10, width=2.0, pad=10)
for side in ["top", "right"]:
    ax.spines[side].set_visible(False)
for side in ["left", "bottom"]:
    ax.spines[side].set_linewidth(2.2)
ax.text(0, 28, "0 detected", ha="center", va="bottom", fontsize=20, color="#333333")

# Welch tests: Control vs baicalein, Control vs formula, and baicalein vs formula.
brackets = [
    (0, 1, 755, "*"),
    (1, 2, 845, "ns"),
    (0, 2, 935, "*"),
]
for x1, x2, y, label in brackets:
    ax.plot([x1, x1, x2, x2], [y - 35, y, y, y - 35], color="black", linewidth=2.2, clip_on=False)
    ax.text((x1 + x2) / 2, y + 18, label, ha="center", va="bottom", fontsize=30)
fig.subplots_adjust(left=0.19, right=0.985, top=0.965, bottom=0.19)
fig.canvas.draw()
panel = Image.frombuffer("RGBA", fig.canvas.get_width_height(), fig.canvas.buffer_rgba()).convert("RGB")
plt.close(fig)
assert panel.size == (1286, 1130), panel.size
panel.save(AUDIT / "Figure_06D_corrected.png", dpi=(300, 300))

source = Image.open(FIGURE).convert("RGB")
assert source.size == (3976, 3466), source.size
corrected = source.copy()
corrected.paste(panel, (2690, 1200))
corrected.save(FIGURE, format="PNG", optimize=True, dpi=(300, 300))
corrected.save(TIFF, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
corrected.crop((2650, 1100, 3976, 2330)).save(AUDIT / "Figure_06D_crop_after.png")
print("means:", means.tolist())
print("SD:", sds.tolist())
print("Welch P:", p_control_baicalein, p_control_formula, p_baicalein_formula)
print(FIGURE)
print(TIFF)
