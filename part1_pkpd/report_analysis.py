"""Generate Part 1 report figures and sensitivity results from the full MATLAB fit."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "pk-pd"
FIGURES = ROOT / "figures" / "pk-pd"
FAMILIES = {"fixed": "Fixed plateau", "zero": "Dynamic, zero unbinding",
            "dynamic": "Dynamic, fitted unbinding"}
KILLING = {"linear": "Linear", "hill1": "Hill, n = 1", "hill": "Hill, fitted n"}
COLORS = dict(zip(FAMILIES, ["#757575", "#007b83", "#7b3294"]))
MARKERS = dict(zip(KILLING, ["o", "s", "^"]))
NODES, WEIGHTS = leggauss(4)
NODES, WEIGHTS = (NODES + 1) / 2, WEIGHTS / 2


def partial_weights():
    weights = []
    for node in NODES:
        others = NODES[NODES != node]
        basis = Polynomial.fromroots(others) / np.prod(node - others)
        integral = basis.integ()
        weights.append(integral(NODES) - integral(0))
    return np.array(weights)


PARTIAL = partial_weights()


def panel_mesh(group):
    times = group.time_h.to_numpy()
    wash = group.wash_h.iloc[0]
    cuts = np.unique(np.r_[times, wash, 2.0])
    cuts = cuts[(cuts >= times[0]) & (cuts <= times[-1])]
    edges = [cuts[:1]]
    for left, right in zip(cuts[:-1], cuts[1:]):
        step = 0.0625 if right <= 2 else 0.5
        count = int(np.ceil((right - left) / step))
        edges.append(np.linspace(left, right, count + 1)[1:])
    edges = np.concatenate(edges)
    dt = np.diff(edges)
    return (group.panel.iloc[0], group.dose_nM.iloc[0], wash,
            edges[:-1, None] + dt[:, None] * NODES, dt,
            np.searchsorted(edges, times), group.cells.to_numpy())


def bound_drug(t, dose, wash, kbf):
    """Analytical reversible-binding solution used in fig3_pk.m."""
    kfe, kfb = 1.25, 0.21
    uptake = (3.5e-6 * 250 / 0.004629) * dose
    gap = np.sqrt((kfe + kfb - kbf)**2 + 4 * kfb * kbf)
    fast = (kfe + kfb + kbf + gap) / 2
    slow = kfe * kbf / fast
    exposure, elapsed = np.minimum(t, wash), np.maximum(t - wash, 0)
    bound = uptake * kfb / gap * (
        -np.expm1(-slow * exposure) / slow + np.expm1(-fast * exposure) / fast)
    slope = uptake * kfb / gap * np.exp(-slow * exposure) * -np.expm1(-gap * exposure)
    mix = -np.expm1(-gap * elapsed) / gap
    return np.exp(-slow * elapsed) * (bound * (1 + slow * mix) + slope * mix)


def sse(params, panels):
    total = 0.0
    for panel, dose, wash, nodes, dt, indices, cells in panels:
        cb = bound_drug(nodes, dose, wash, params["kBF"])
        kill = params["Kmax"] / (1 + (params["Khalf"] / cb)**params["n"])
        growth = params["kp"] - kill
        integral = np.r_[0, np.cumsum(dt * (growth @ WEIGHTS))]
        at_nodes = integral[:-1, None] + dt[:, None] * (growth @ PARTIAL)
        density = np.r_[0, np.cumsum(dt * (np.exp(at_nodes) @ WEIGHTS))]
        n0 = cells[0]
        predicted = n0 * np.exp(integral[indices]) / (
            1 + params["kp"] * n0 * density[indices] / params[f"theta_{panel}"])
        total += np.sum(((predicted - cells) / cells.max())**2)
    return total


def save_figure(fig, name):
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES / f"{name}.{suffix}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_sensitivity(table, baseline):
    labels = {"kp": r"$k_p$", "Kmax": r"$K_{max}$", "Khalf": r"$K_{half}$",
              "n": r"$n$", "kBF": r"$k_{BF}$"}
    pivot = table.pivot(index="parameter", columns="change_pct", values="delta_sse")
    pivot = pivot.loc[pivot.abs().max(axis=1).sort_values().index]
    y = np.arange(len(pivot))
    fig, ax = plt.subplots(figsize=(7.1, 5.2), layout="constrained")
    for change, offset, color in [(10, 0.19, "#246c9e"), (-10, -0.19, "#c26025")]:
        bars = ax.barh(y + offset, pivot[change], height=0.34, color=color,
                       label=f"{change:+d}%")
        ax.bar_label(bars, labels=[f"{v:+.3f}" for v in pivot[change]], padding=3, fontsize=8)
    ax.set_yticks(y, [labels.get(p, rf"$\theta_{{{p[-1]}}}$") for p in pivot.index])
    ax.axvline(0, color="#333333", linewidth=0.8)
    ax.margins(x=0.14)
    ax.set_xlabel(f"Change in scaled SSE (baseline {baseline:.6f})")
    ax.legend(title="Parameter change", loc="lower right")
    save_figure(fig, "part1_parameter_sensitivity")


def plot_complexity(summary):
    fig, ax = plt.subplots(figsize=(7.1, 4.5), layout="constrained")
    offsets = {"fixed": -0.13, "zero": 0, "dynamic": 0.13}
    for family, label in FAMILIES.items():
        rows = summary[summary.model.str.startswith(family + "_")]
        xs = rows.free_parameters + offsets[family]
        ax.plot(xs, rows.SSE, color=COLORS[family], label=label, zorder=1)
        for x, (_, row) in zip(xs, rows.iterrows()):
            kind = row.model.split("_", 1)[1]
            ax.scatter(x, row.SSE, marker=MARKERS[kind], color=COLORS[family], s=51, zorder=3)
    family_legend = ax.legend(loc="upper right", fontsize=9)
    ax.add_artist(family_legend)
    for kind, label in KILLING.items():
        ax.scatter([], [], marker=MARKERS[kind], color="#333333", label=label)
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[-3:], labels[-3:], loc="lower left", fontsize=9)
    ax.set_xticks(sorted(summary.free_parameters.unique()))
    ax.set_xlabel("Number of fitted parameters")
    ax.set_ylabel("Scaled training SSE")
    ax.grid(axis="y", alpha=0.25)
    save_figure(fig, "part1_complexity_sse")


def main():
    observations = pd.read_csv(ROOT / "data" / "observations.csv")
    panels = [panel_mesh(group.sort_values("time_h"))
              for _, group in observations.groupby("panel")]
    summary = pd.read_csv(RESULTS / "summary.csv")
    estimates = pd.read_csv(RESULTS / "parameters.csv")
    params = estimates.query("model == 'dynamic_hill'").set_index("parameter").estimate.to_dict()
    baseline = sse(params, panels)
    expected = summary.query("model == 'dynamic_hill'").SSE.item()
    if not np.isclose(baseline, expected, rtol=0, atol=1e-9):
        raise ValueError(f"Reconstructed SSE {baseline} differs from MATLAB SSE {expected}")
    rows = []
    for parameter, estimate in params.items():
        for change in (-10, 10):
            value = estimate * (1 + change / 100)
            perturbed = sse({**params, parameter: value}, panels)
            rows.append(dict(parameter=parameter, change_pct=change, estimate=estimate,
                             perturbed_value=value, baseline_sse=baseline,
                             sse=perturbed, delta_sse=perturbed - baseline))
    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "part1_parameter_sensitivity.csv", index=False)
    FIGURES.mkdir(parents=True, exist_ok=True)
    plot_sensitivity(table, baseline)
    plot_complexity(summary)
    print(f"Validated {len(params)} fitted parameters and {len(observations)} observations. "
          f"Baseline SSE = {baseline:.15g}")


if __name__ == "__main__":
    main()
