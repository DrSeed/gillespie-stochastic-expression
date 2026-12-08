# Self-contained demo: four promoters with the same mean output and different burstiness.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gillespie import telegraph_ssa, snapshot, theory

GAMMA, T_END, CELLS = 1.0, 10.0, 300


def settings():
    yield "constitutive (Poisson)", dict(k_on=1.0, k_off=0.0, k_tx=20.0, always_on=True)
    k_off = 50.0
    for burst in (2, 5, 20):
        k_tx = burst * k_off
        yield f"bursty, burst size {burst}", dict(k_on=20 * k_off / (k_tx - 20), k_off=k_off, k_tx=k_tx, always_on=False)


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(17)
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
    rows, colours = [], ["#444444", "#1f77b4", "#ff7f0e", "#c0504d"]
    for (name, p), c in zip(settings(), colours):
        snaps, trace = [], None
        for cell in range(CELLS):
            times, counts, _ = telegraph_ssa(p["k_on"], p["k_off"], p["k_tx"], GAMMA, T_END, rng, p["always_on"])
            snaps.append(snapshot(times, counts, T_END))
            if trace is None:
                trace = (times, counts)
        snaps = np.array(snaps)
        mean_th, fano_th = (20.0, 1.0) if p["always_on"] else theory(p["k_on"], p["k_off"], p["k_tx"], GAMMA)
        rows.append({"promoter": name, "k_on": round(p["k_on"], 3), "k_off": p["k_off"], "k_tx": p["k_tx"],
                     "mean_sim": round(snaps.mean(), 2), "mean_theory": round(mean_th, 2),
                     "fano_sim": round(snaps.var() / snaps.mean(), 2), "fano_theory": round(fano_th, 2),
                     "pct_cells_zero": round(100 * np.mean(snaps == 0), 1)})
        axes[0].step(trace[0], trace[1], where="post", color=c, lw=1, label=name)
        axes[1].hist(snaps, bins=np.arange(0, 90, 2), histtype="step", lw=1.8, color=c, density=True, label=name)
    table = pd.DataFrame(rows)
    table.to_csv("results/summary.csv", index=False)
    axes[0].set_xlabel("time (mRNA lifetimes)")
    axes[0].set_ylabel("mRNA molecules")
    axes[0].set_title("One cell each: same average, different rhythm")
    axes[0].legend(fontsize=8)
    axes[1].set_xlabel("mRNA molecules per cell (snapshot)")
    axes[1].set_ylabel("fraction of cells")
    axes[1].set_title(f"{CELLS} cells: the distributions differ")
    x = np.arange(len(table))
    axes[2].bar(x - 0.2, table["fano_sim"], 0.4, label="simulated", color="#2a7f62")
    axes[2].bar(x + 0.2, table["fano_theory"], 0.4, label="theory", color="#bbbbbb")
    axes[2].set_xticks(x, [n.replace(", ", "\n") for n in table["promoter"]], fontsize=8)
    axes[2].set_ylabel("Fano factor (variance / mean)")
    axes[2].set_title("Noise grows with burst size")
    axes[2].legend()
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=120)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
