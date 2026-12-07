"""One consistent look for all figures."""
import matplotlib.pyplot as plt

COLORS = ["#2a6fb0", "#e08a2c", "#c4413b", "#3a9a5b", "#7b5ea7", "#7f7f7f"]


def apply_style():
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 160, "savefig.bbox": "tight",
        "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": 0.3, "legend.frameon": False,
        "axes.prop_cycle": plt.cycler(color=COLORS),
    })
