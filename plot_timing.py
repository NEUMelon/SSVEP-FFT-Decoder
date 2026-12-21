"""Draw the timing comparison from the CSV output of audit_limits.m."""
from pathlib import Path
import csv

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib import font_manager


def draw(source, output):
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    cjk = next((n for n in ["Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC",
                            "Source Han Sans SC", "SimHei"] if n in fonts), None)
    if not cjk:
        raise RuntimeError("Install Noto Sans CJK SC to render Chinese text.")
    mpl.rcParams.update({"font.family": cjk, "font.size": 10, "axes.unicode_minus": False})
    with source.open(encoding="utf-8-sig") as stream:
        data = [r for r in csv.DictReader(stream) if int(r["Seconds"]) == 5]
    x = [int(r["LagMs"]) for r in data]
    assert x == [0, 4, 8, 12]
    fig, ax = plt.subplots(figsize=(6.38, 2.85))
    fig.subplots_adjust(left=.09, right=.95, top=.82, bottom=.20)
    for key, label, color, marker, style in [
        ("TestOnly", "仅测试窗后移", "#bc4a1c", "o", "-"),
        ("BothShifted", "校准窗与测试窗同步后移", "#076c6b", "s", "-"),
        ("TestOnlyNoPhase", "仅测试窗后移，去掉相位加权", "#49596d", "^", "--"),
    ]:
        y = [100 * int(r[key]) / 240 for r in data]
        ax.plot(x, y, style, color=color, linewidth=1.7, label=label, marker=marker, zorder=4 if key=="TestOnly" else 3,
                markersize=5, markeredgecolor="white", markeredgewidth=.6)
        if key == "TestOnly":
            for j, v in enumerate(y):
                ax.annotate(f"{v:.2f}%", (x[j], v),
                            xytext=[(14, 10), (-3, -16), (-14, -16), (-3, -16)][j],
                            textcoords="offset points", color=color, fontsize=9.8,
                            ha="center", fontweight="bold", zorder=5)
    ax.set(xlim=(-.45, 12.55), ylim=(0, 103), xticks=x, yticks=range(0, 101, 20))
    ax.set_xlabel("窗口后移量（ms）", labelpad=3)
    ax.set_ylabel("准确率（%）", labelpad=2)
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.115), ncol=3, frameon=False,
              handlelength=1.6, handletextpad=.4, columnspacing=1, fontsize=9.1, borderaxespad=0)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#98a6ae")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#d9e0e3", linewidth=.6)
    ax.tick_params(length=0, pad=4, labelsize=9.3)
    fig.savefig(output, dpi=360, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    draw(root / "results" / "limits_timing.csv", root / "results" / "timing.png")
