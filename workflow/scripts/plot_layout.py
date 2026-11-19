"""
Layout helpers shared by the plotting scripts:
  sample_heatmap   feature x sample heatmap that puts the samples on the y-axis when the plot would
                   otherwise get too wide (many samples)
  plain_log_axis   log axis labelled 1, 2, 5, 10, 20, ... instead of 10^0, 2x10^0, ...
  thin_ticklabels  drops tick labels that would overlap a neighbour (major ticks are kept first)
"""
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
from matplotlib.transforms import Bbox


def plain_log_axis(ax, axis="x"):
    """Plain numbers on a log axis; minor ticks at 2x and 5x a power of ten get a label as well."""
    a = ax.xaxis if axis == "x" else ax.yaxis
    a.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    a.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if f"{v:.0e}"[0] in "25" else ""))


def thin_ticklabels(ax, axis="x", pad=3):
    """
    Hide tick labels that overlap an already kept one, keeping the major ticks first. Call it after the
    final layout (tight_layout) and before savefig: it measures the labels as they are drawn.
    """
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    a = ax.xaxis if axis == "x" else ax.yaxis
    lo, hi = sorted(ax.get_xlim() if axis == "x" else ax.get_ylim())

    candidates = []
    for priority, ticks in enumerate((a.get_major_ticks(), a.get_minor_ticks())):
        for t in ticks:
            label, loc = t.label1, t.get_loc()
            if label.get_visible() and label.get_text() and lo <= loc <= hi:
                candidates.append((priority, loc, label.get_text(), label.get_window_extent(renderer)))
    kept = []
    for priority, loc, text, bb in sorted(candidates, key=lambda c: (c[0], c[1])):
        bb = Bbox.from_extents(bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad)
        if not any(bb.overlaps(k[3]) for k in kept):
            kept.append((priority, loc, text, bb))

    texts = {loc: text for _, loc, text, _ in kept}
    all_locs = {t.get_loc() for t in a.get_major_ticks()} | {t.get_loc() for t in a.get_minor_ticks()}
    # fixed locators, so the choice survives the redraws of savefig
    a.set_major_locator(FixedLocator(sorted(texts)))
    a.set_major_formatter(FuncFormatter(lambda v, _: texts.get(v, "")))
    a.set_minor_locator(FixedLocator(sorted(all_locs - set(texts))))
    a.set_minor_formatter(NullFormatter())


def species_breaks(samples):
    """Indices on the sample axis where the species changes; samples: [(sample, species)]."""
    species = [sp for _, sp in samples]
    return [i for i in range(1, len(species)) if species[i] != species[i - 1]]


def turn_vertical(n_samples, width, height, vertical_from_samples, max_aspect=1.5):
    """Samples go on the y-axis from this many samples on, if the plot would be too wide otherwise."""
    return n_samples >= vertical_from_samples and width > max_aspect * height


def sample_heatmap(path, values, samples, *, annot=False, title="", feature_label="", vertical_from_samples=15,
                   sample_width=0.9, feature_height=0.6, label_width=4.0, feature_breaks=(), feature_fontsize=8,
                   annot_fontsize=8, facecolor="#e6e6e6", linewidths=1.0, title_fontsize=10, dpi=200, **heatmap_kw):
    """
    Heatmap of values (DataFrame: features x samples, columns in the order of samples). The samples are on
    the x-axis; from vertical_from_samples samples on, and if the figure would be more than 1.5 times as wide
    as tall, they go on the y-axis (one row per sample), so many samples make the plot longer, not wider.
    Lines separate the species (samples: [(sample, species)]) and the features at feature_breaks.
    Returns True if the plot was turned vertical.
    """
    n_features, n_samples = values.shape
    width = max(6, sample_width * n_samples + label_width + 2)
    height = max(3, feature_height * n_features + 2)
    vertical = turn_vertical(n_samples, width, height, vertical_from_samples)
    if vertical:
        values = values.T
        if isinstance(annot, pd.DataFrame):
            annot = annot.T
        longest_feature = max((len(str(c)) for c in values.columns), default=10)
        longest_sample = max((len(str(i)) for i in values.index), default=10)
        width = max(6, sample_width * n_features + 0.08 * longest_sample + 3)
        height = max(3, feature_height * n_samples + 0.06 * longest_feature + 2)

    fig, ax = plt.subplots(figsize=(width, height))
    ax.set_facecolor(facecolor)   # cells without a value
    sns.heatmap(values, mask=values.isna(), annot=annot, fmt="", linewidths=linewidths, linecolor="white",
                annot_kws={"fontsize": annot_fontsize}, xticklabels=True, yticklabels=True, ax=ax, **heatmap_kw)
    sample_line, feature_line = (ax.axhline, ax.axvline) if vertical else (ax.axvline, ax.axhline)
    for i in species_breaks(samples):
        sample_line(i, color="black", linewidth=1.5)
    for i in feature_breaks:
        feature_line(i, color="black", linewidth=1)
    ax.set_title(title, fontsize=title_fontsize)
    if vertical:
        ax.set_xlabel(feature_label)
        ax.set_ylabel("Sample (species)")
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor", fontsize=feature_fontsize)
        plt.setp(ax.get_yticklabels(), rotation=0, fontsize=8)
    else:
        ax.set_xlabel("Sample (species)")
        ax.set_ylabel(feature_label)
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
        plt.setp(ax.get_yticklabels(), rotation=0, fontsize=feature_fontsize)
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return vertical
