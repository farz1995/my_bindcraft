
#!/usr/bin/env python
"""
Quick-n-dirty data explorer for BindCraft output folders
author: YOU
"""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

# >>> 1.  EDIT THIS <<<
ROOT_DIR = Path("CD40L/")   # same as target_settings["design_path"]

# ---------------------------------------------------------------------------
def collect_runs(root: Path):
    """Return folders that look like finished BindCraft runs
       (identified by the three CSV files BindCraft writes)."""
    for csv in root.rglob("mpnn_design_stats.csv"):
        run = csv.parent
        if (run / "trajectory_stats.csv").exists() and (run / "final_design_stats.csv").exists():
            yield run

# 1) ingest ------------------------------------------------------------------
frames = []
for run in collect_runs(ROOT_DIR):
    traj   = pd.read_csv(run / "trajectory_stats.csv")
    mpnn   = pd.read_csv(run / "mpnn_design_stats.csv")
    final  = pd.read_csv(run / "final_design_stats.csv")

    accepted          = set(final["Design"])
    mpnn["Accepted"]  = mpnn["Design"].isin(accepted)
    mpnn["Run"]       = run.name
    if "Length" not in mpnn.columns:
        mpnn["Length"] = mpnn["Sequence"].str.len()

    frames.append(mpnn)

data = pd.concat(frames, ignore_index=True)
print(f"Parsed {len(data)} designs from {len(frames)} run folders.")

# 2) simple scoreboard -------------------------------------------------------
BEST = (data
        .sort_values("i_pTM", ascending=False)   # same ranking BindCraft uses
        .head(25)
        .reset_index(drop=True))
BEST.to_csv("best25.csv", index=False)
print("Wrote best25.csv")

# 3) plotting helper ---------------------------------------------------------
def scatter(x, y, xlabel, ylabel, filter_line=None):
    fig, ax = plt.subplots()  # single plot per figure (house style guideline)

    rej = data[~data["Accepted"]]
    acc = data[data["Accepted"]]

    ax.scatter(rej[x], rej[y], alpha=0.25, label="Rejected")
    ax.scatter(acc[x], acc[y], marker="*", s=85, label="Accepted")

    if filter_line is not None:
        ax.axhline(filter_line, linestyle="--", linewidth=1,
                   label=f"{ylabel} filter ({filter_line})")

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend()
    fig.tight_layout()
    fig.savefig(f"{x}_vs_{y}.png", dpi=300)

# pLDDT vs length (dashed line at 80 = default pLDDT filter)
scatter("Length", "pLDDT", "binder length (aa)", "pLDDT", filter_line=80)

# ipTM vs pLDDT
scatter("i_pTM", "pLDDT", "interface pTM", "pLDDT")

# buried interface area vs length
if "dSASA" in data.columns:
    scatter("Length", "dSASA", "binder length (aa)", "buried dSASA")

plt.show()