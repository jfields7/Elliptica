"""Plot the CSV produced by evaluate.py without a graphical display."""

import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


def plot(rows, output, endpoints=False, absolute_mass_error=False):
    if endpoints:
        rows = [row for i, row in enumerate(rows)
                if i == len(rows) - 1 or row["grid"] != rows[i+1]["grid"]]
        for row in rows:
            row["virial_percent"] = 100 * float(row["Virial_error"])
    steps = range(len(rows)) if endpoints else [int(row["iteration"]) for row in rows]
    binary = not endpoints and "NS1_error_percent" in rows[0]
    height = 8.8 if binary else 3.2
    fig, axes = plt.subplots(3 if binary else 1, 2, figsize=(10, height),
                             squeeze=False, layout="constrained")

    def panel(ax, title, series, log=False):
        ax.set_title(title, loc="left", fontsize=12, color="#182b42", weight="bold")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        ax.grid(axis="y", color="#dee6ee")
        ax.spines[["top", "right"]].set_visible(False)
        for i, (key, label) in enumerate(series):
            values = [float(row[key]) for row in rows]
            ax.plot(steps, values, ["o-", "x--", "^:"][i], markersize=5, markevery=max(1, len(rows) // 25),
                    color=["#165898", "#b54813", "#117467"][i], label=label)
        if log and all(float(row[key]) > 0 for row in rows for key, _ in series):
            ax.set_yscale("log")
        if len(series) > 1:
            ax.legend(frameon=False, fontsize=9)
        if endpoints:
            ax.set_xticks(steps, [row["grid"].replace("x", "×") for row in rows], fontsize=9)
            return
        for i in range(1, len(rows)):
            if any(rows[i][key] != rows[i-1][key] for key in ("grid", "patches")):
                ax.axvline((steps[i-1] + steps[i]) / 2, color="#8997a5", ls=":", lw=1)

    if endpoints:
        panel(axes[0, 0], "Maximum absolute residual",
              [("ham1", "Hamiltonian"), ("psi_eq_residual", "ψ equation")], log=True)
        panel(axes[0, 1], "ADM–Komar difference (%)", [("virial_percent", "Relative difference")])
        axes[0, 1].set_ylim(bottom=0)
    elif binary:
        masses = [("NS1_error_percent", "NS1"), ("NS2_error_percent", "NS2")]
        if absolute_mass_error:
            for row in rows:
                for key, _ in masses:
                    row[key] = abs(float(row[key]))
            panel(axes[0, 0], "Absolute baryonic mass error (%)", masses, log=True)
        else:
            panel(axes[0, 0], "Baryonic mass error (%)", masses)
        panel(axes[0, 1], "Angular velocity (code units)", [("angular_velocity", "Ω")])
        panel(axes[1, 0], "Spin along z (code units)", [("NS1_spin_z", "NS1"), ("NS2_spin_z", "NS2")])
        panel(axes[1, 1], "ADM linear momentum magnitude", [("P_ADM", "P")], log=True)
        panel(axes[2, 0], "Maximum absolute residual",
              [("ham1", "Hamiltonian"), ("psi_eq_residual", "ψ equation")], log=True)
        panel(axes[2, 1], "Momentum constraint maxima",
              [(f"mom1_U{i}", axis) for i, axis in enumerate("xyz")], log=True)
    else:
        for row in rows:
            row["difference"] = abs(float(row["ADM_mass"]) - float(row["irreducible_mass"]))
        panel(axes[0, 0], "Absolute ADM–irreducible mass difference",
              [("difference", "Mass difference")], log=True)
        panel(axes[0, 1], "Hamiltonian constraint maximum", [("ham1", "Hamiltonian")], log=True)
    for ax in axes[-1]:
        ax.set_xlabel("Requested grid" if endpoints else "Outer iteration")
    fig.savefig(output, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", help="history CSV")
    parser.add_argument("output", help="image filename, e.g. history.png")
    parser.add_argument("--endpoints", action="store_true",
                        help="compare the last NSNS record on each successive grid")
    parser.add_argument("--absolute-mass-error", action="store_true",
                        help="plot unsigned NSNS mass errors on a log scale when nonzero")
    args = parser.parse_args()
    with open(args.history, newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        parser.error("No history records")
    if args.endpoints and "Virial_error" not in rows[0]:
        parser.error("--endpoints requires an NSNS history")
    plot(rows, args.output, args.endpoints, args.absolute_mass_error)
