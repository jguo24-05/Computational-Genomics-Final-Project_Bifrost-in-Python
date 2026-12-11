from pathlib import Path
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, FuncFormatter
import pandas as pd

RESULTS_DIR = (
    Path(__file__).resolve().parent
    / "results"
    / "ccdbg"
)

FIGURES_DIR = RESULTS_DIR / "figures"

def plot_metric(
    df,
    metric,
    ylabel,
    title,
    filename,
    error=None,
    log_y=False
):
    fig, ax = plt.subplots(figsize=(9, 5.5))

    styles = {
        "bifrost": {
            "color": "#2563A6",
            "marker": "o",
            "linestyle": "-",
            "markersize": 9,
            "markerfacecolor": "none",
            "markeredgewidth": 1.8,
            "zorder": 3
        },
        "naive": {
            "color": "#D97736",
            "marker": "s",
            "linestyle": "--",
            "markersize": 5,
            "zorder": 2
        }
    }

    for name, group in df.groupby("implementation"):
        group = group.sort_values("total_bases")
        ax.errorbar(
            group["total_bases"],
            group[metric],
            yerr=group[error] if error else None,
            label="Python Bifrost" if name == "bifrost" else "Naive",
            linewidth=2,
            capsize=4,
            **styles[name]
        )

    # figure title and axis labels
    ax.set_title(title, fontsize=15, fontweight="semibold", pad=15)
    ax.set_xlabel("Total Input Bases", fontsize=12, labelpad=10)
    ax.set_ylabel(ylabel, fontsize=12, labelpad=10)

    # use linear scales and start axes at zero
    ax.set_xscale("linear")
    ax.set_yscale("linear")

    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    # increase the number of axis labels
    ax.xaxis.set_major_locator(MaxNLocator(nbins=8))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8))

    # format large numbers with commas
    ax.xaxis.set_major_formatter(
        FuncFormatter(lambda x, pos: f"{x:,.0f}")
    )

    # keep accuracy plots between 0% and 100%
    if metric == "accuracy_percent":
        ax.set_ylim(0, 105)
        ax.set_yticks(range(0, 101, 10))

    # improve readability
    ax.tick_params(axis="both", labelsize=10)
    ax.grid(True, linestyle="--", linewidth=0.7, alpha=0.35)
    ax.set_axisbelow(True)

    # remove unnecessary borders
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(
        fontsize=11,
        frameon=False,
        loc="best"
    )

    fig.tight_layout()

    fig.savefig(
        FIGURES_DIR / filename,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)


def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    construction = pd.read_csv(RESULTS_DIR / "construction.csv")
    memory = pd.read_csv(RESULTS_DIR / "memory.csv")
    correctness = pd.read_csv(RESULTS_DIR / "correctness.csv")
    queries = pd.read_csv(RESULTS_DIR / "queries.csv")
    colors = pd.read_csv(RESULTS_DIR / "colors.csv")

    # construction runtime
    plot_metric(
        construction,
        "mean",
        "Construction time (seconds)",
        "ccDBG Construction Runtime",
        "construction_time.png",
        error="std",
        log_y=True
    )

    # peak memory
    plot_metric(
        memory,
        "mean_peak_mib",
        "Peak memory (MiB)",
        "Peak Memory During Construction",
        "peak_memory.png",
        error="std_peak_mib",
        log_y=True
    )

    # retained memory
    plot_metric(
        memory,
        "median_retained_mib",
        "Retained memory (MiB)",
        "Memory After Construction",
        "retained_memory.png",
        log_y=True
    )

    # memory after clearing minimizer cache
    plot_metric(
        memory,
        "median_post_cache_mib",
        "Retained memory (MiB)",
        "Memory After Cache Clearing",
        "post_cache_memory.png",
        log_y=True
    )

    # number of unitigs
    plot_metric(
        correctness,
        "num_unitigs",
        "Number of unitigs",
        "Graph Unitig Count",
        "unitig_count.png"
    )

    # number of canonical k-mers
    plot_metric(
        correctness,
        "actual_kmers",
        "Number of canonical k-mers",
        "Retained Canonical K-mers",
        "kmer_count.png"
    )

    # membership and color query performance
    for category, df in [
        ("membership", queries),
        ("color", colors)
    ]:

        for query_type, group in df.groupby("query_type"):

            group = group.copy()

            plot_metric(
                group,
                "latency_us",
                "Latency (microseconds/query)",
                f"{category.capitalize()} Latency: {query_type}",
                f"{category}_latency_{query_type}.png",
                log_y=True
            )

            plot_metric(
                group,
                "queries_per_second",
                "Queries per second",
                f"{category.capitalize()} Throughput: {query_type}",
                f"{category}_throughput_{query_type}.png",
                log_y=True
            )

            group["accuracy_percent"] = (
                group["accuracy"] * 100
            )

            plot_metric(
                group,
                "accuracy_percent",
                "Accuracy (%)",
                f"{category.capitalize()} Accuracy: {query_type}",
                f"{category}_accuracy_{query_type}.png"
            )

    print("Figures saved to:", FIGURES_DIR)


if __name__ == "__main__":
    main()