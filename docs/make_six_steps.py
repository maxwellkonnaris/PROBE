"""Build docs/six-steps.gif, the animated example in the README.

    python -m pip install matplotlib numpy pillow
    python docs/make_six_steps.py            # writes docs/six-steps.gif
    python docs/make_six_steps.py other.gif  # writes somewhere else

All values are made up. Edit PIPELINES or GAMMA and the intervals, range,
verdicts and percentages are recalculated. The step text in STEPS is typed by
hand, so check() stops the build if it no longer matches the numbers.
"""

import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle
from PIL import Image

# workflow, setting, log2 fold change, variance from samples, variance from read counts
PIPELINES = [
    ("DADA2", "standard settings", 2.30, 0.26, 0.05),
    ("DADA2", "pooled samples", 1.80, 0.24, 0.05),
    ("UNOISE", "standard settings", 1.55, 0.27, 0.06),
    ("UNOISE", "minimum abundance 4", 1.95, 0.26, 0.06),
    ("OTU", "standard settings", 1.30, 0.25, 0.05),
    ("OTU", "identity 99%", 1.90, 0.28, 0.06),
    ("Swarm", "standard settings", 1.60, 0.26, 0.05),
    ("mothur", "standard settings", 2.35, 0.30, 0.07),
    ("Deblur", "standard settings", 0.95, 0.33, 0.09),
]
GAMMA = 0.5  # scale uncertainty, as in PROBE
MOST = 10  # largest sample multiplier in step 6

QUESTION = "Example question: is one bacterium more abundant in treated samples than in controls?"
STEPS = [
    (
        "Start with one pipeline",
        "DADA2 finds a difference: its 95% interval (the line) stays above zero.\n"
        "But that interval ignores the choice of pipeline. Another one could give a different answer.",
    ),
    (
        "Run other reasonable pipelines",
        "A pipeline is a workflow, such as DADA2 or mothur, plus its settings. Same reads, nine pipelines:\n"
        "seven find a difference, and two do not, because their intervals reach zero.",
    ),
    (
        "The true effect is unknown",
        "So PROBE does not say which pipeline is right.\nIt measures how much they disagree.",
    ),
    (
        "Join the intervals into one range",
        "If at least one of these pipelines is right, this range contains the true effect at least 95% of the time.\n"
        "Here it reaches zero, so this finding depends on the pipeline.",
    ),
    (
        "See where the uncertainty comes from",
        "The combined interval is centered on the average pipeline and adds up every source of uncertainty.\n"
        "Here, 27% of that uncertainty comes from preprocessing: the workflow and its settings.",
    ),
    (
        "Add more samples",
        "The sampling parts shrink, so preprocessing makes up more of what is left: 44% instead of 27%.\n"
        "The combined interval now clears zero, but the full range does not: Deblur still shows no clear difference.",
    ),
]
SOURCES = ["Samples", "Read counts", "Unknown true totals (scale)", "Workflow", "Settings"]
SOURCE_COLORS = ["#4aa3df", "#a5d8f3", "#b9a2ee", "#f28c4e", "#ffc3a0"]
KEY_WIDTHS = [128, 196, 300, 128, 0]

WIDTH, HEIGHT = 1200, 836
NAVY, MINT, YELLOW, WHITE = "#102e42", "#73ebd2", "#fcce7a", "#ffffff"
SOFT, BODY, FAINT = "#b9d0dc", "#dbe9f1", "#3a5d74"
RANGE_Y, COMBINED_Y, BAR_Y, BAR_WIDTH = 552, 588, 720, 1104


def pick_font():
    """Inter if it is installed, otherwise the font that ships with matplotlib."""
    for path in font_manager.findSystemFonts():
        if Path(path).name.startswith("Inter-"):
            font_manager.fontManager.addfont(path)
    names = {f.name for f in font_manager.fontManager.ttflist}
    return ("Inter", 0.72) if "Inter" in names else ("DejaVu Sans", 0.63)


FONT, POINTS = pick_font()


def calculate(multiplier=1):
    """Pipeline intervals, full range, combined interval and share of variance by source."""
    intervals, groups = [], {}
    for workflow, _, effect, samples, counts in PIPELINES:
        half = 1.96 * math.sqrt((samples + counts) / multiplier + GAMMA**2)
        intervals.append((effect, effect - half, effect + half))
        groups.setdefault(workflow, []).append((effect, samples / multiplier, counts / multiplier))
    # Workflows count equally, and pipelines count equally within a workflow.
    means = {w: np.mean([r[0] for r in rows]) for w, rows in groups.items()}
    center = np.mean(list(means.values()))
    variance = np.array(
        [
            np.mean([np.mean([r[1] for r in rows]) for rows in groups.values()]),
            np.mean([np.mean([r[2] for r in rows]) for rows in groups.values()]),
            GAMMA**2,
            np.mean([(m - center) ** 2 for m in means.values()]),
            np.mean([np.mean([(r[0] - means[w]) ** 2 for r in rows]) for w, rows in groups.items()]),
        ]
    )
    low = min(i[1] for i in intervals)
    high = max(i[2] for i in intervals)
    half = 1.96 * math.sqrt(variance.sum())
    return intervals, (low, high), (center, center - half, center + half), variance / variance.sum()


def check():
    """Stop if the typed step text no longer matches the numbers."""
    now, full, combined, share = calculate()
    later, later_full, later_combined, later_share = calculate(MOST)
    assert len(PIPELINES) == 9 and sum(i[1] > 0 for i in now) == 7, "Update the text of step 2."
    assert now[0][1] > 0, "Update the text of step 1."
    assert full[0] < 0, "Update the text of step 4."
    assert later_full[0] < 0 < later_combined[1], "Update the text of step 6."
    assert [PIPELINES[i][0] for i, x in enumerate(later) if x[1] < 0] == ["Deblur"], "Update the text of step 6."
    assert round(100 * share[3:].sum()) == 27, "Update the text of steps 5 and 6."
    assert round(100 * later_share[3:].sum()) == 44, "Update the text of step 6."


def ease(t):
    t = min(1, max(0, t))
    return t * t * (3 - 2 * t)


def x_at(value):
    return 372 + (value + 1) * 558 / 5


def y_at(row):
    return 240 + row * 33


def draw(s):
    """Draw one frame from a state (see START)."""
    fig = plt.figure(figsize=(WIDTH / 100, HEIGHT / 100), dpi=100, facecolor=NAVY)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.axis("off")

    def text(x, y, words, size=20, color=WHITE, alpha=1, ha="left", weight="regular", va="center", **more):
        ax.text(
            x, y, words, fontsize=size * POINTS, color=color, alpha=alpha,
            ha=ha, va=va, fontweight=weight, family=FONT, **more,
        )  # fmt: skip

    intervals, (low, high), combined, share = calculate(s["samples"])
    dim = s["dim"]

    # Heading
    text(48, 38, QUESTION, 20, MINT, weight="medium")
    text(1152, 38, "Made-up values", 18, SOFT, ha="right")
    title, body = STEPS[s["step"]]
    text(48, 92, str(s["step"] + 1), 38, YELLOW, s["text"], weight="bold")
    text(86, 92, title, 38, WHITE, s["text"], weight="bold")
    text(48, 122, body, 21, BODY, s["text"], va="top", linespacing=1.4)
    for i in range(6):
        color = YELLOW if i == s["step"] else MINT if i < s["step"] else FAINT
        ax.add_patch(Circle((992 + i * 31, 92), 8 if i == s["step"] else 6, color=color, lw=0, alpha=1 - s["slider"]))

    # Axis
    ax.plot([x_at(0)] * 2, [222, COMBINED_Y + 16], color=SOFT, lw=1.4, ls=(0, (4, 4)), alpha=0.8, zorder=1)
    text(x_at(0), 209, "No difference", 18, SOFT, ha="center")
    for value in range(-1, 5):
        text(x_at(value), COMBINED_Y + 34, str(value).replace("-", "\u2212"), 18, SOFT, ha="center")
    text(x_at(-1) + 30, COMBINED_Y + 61, "\u2190 Less in treated", 18, SOFT, ha="center")
    text(x_at(1.5), COMBINED_Y + 61, "Log2 fold change", 18, SOFT, ha="center")
    text(x_at(4) - 30, COMBINED_Y + 61, "More in treated \u2192", 18, SOFT, ha="center")

    # One row per pipeline
    for i, (workflow, setting, *_) in enumerate(PIPELINES):
        alpha, grow = s["show"][i] * dim, s["grow"][i]
        if alpha <= 0:
            continue
        effect, left, right = intervals[i]
        found = left > 0 or right < 0
        color = MINT if found else YELLOW
        text(48, y_at(i), workflow, 20, WHITE, alpha, weight="semibold")
        text(133, y_at(i), setting, 19, SOFT, alpha)
        ends = [x_at(effect - (effect - left) * grow), x_at(effect + (right - effect) * grow)]
        ax.plot(ends, [y_at(i)] * 2, color=color, lw=3.4, alpha=alpha, solid_capstyle="butt", zorder=2)
        ax.add_patch(Circle((x_at(effect), y_at(i)), 6.5, color=color, alpha=alpha, lw=0, zorder=3))
        verdict = "Difference" if found else "No clear difference"
        text(1152, y_at(i), verdict, 19, color, alpha * ease((grow - 0.8) / 0.2), ha="right")

    # Step 3: the unknown true effect moves back and forth
    if s["truth"] > 0:
        x = x_at(s["truth_at"])
        ax.plot([x, x], [224, RANGE_Y - 19], color=WHITE, lw=2.4, ls=(0, (5, 3)), alpha=s["truth"], zorder=4)
        box = FancyBboxPatch(
            (x - 80, RANGE_Y - 19), 160, 31, boxstyle="round,pad=0,rounding_size=15",
            fc=WHITE, ec="none", alpha=s["truth"], zorder=4,
        )  # fmt: skip
        ax.add_patch(box)
        text(x, RANGE_Y - 3.5, "True effect = ?", 19, NAVY, s["truth"], ha="center", weight="semibold", zorder=5)

    # Step 4: the full range, from the lowest interval end to the highest
    if s["range"] > 0:
        drop, spread = min(1, s["range"] * 2), max(0, s["range"] * 2 - 1)
        lowest = min(range(len(intervals)), key=lambda i: intervals[i][1])
        highest = max(range(len(intervals)), key=lambda i: intervals[i][2])
        for i, x in ((lowest, x_at(low)), (highest, x_at(high))):
            ax.plot([x, x], [y_at(i), y_at(i) + (RANGE_Y - y_at(i)) * drop], color=WHITE, lw=1.4, alpha=0.75 * dim)
        if spread > 0:
            middle, half = (x_at(low) + x_at(high)) / 2, (x_at(high) - x_at(low)) / 2 * spread
            ax.add_patch(Rectangle((middle - half, RANGE_Y - 6), 2 * half, 12, color=WHITE, lw=0, zorder=3))
        verdict = "Difference" if low > 0 or high < 0 else "No clear difference"
        text(48, RANGE_Y, "Full range", 20, WHITE, min(1, spread * 1.5), weight="bold")
        text(168, RANGE_Y, "lowest to highest", 19, SOFT, min(1, spread * 1.5))
        text(1152, RANGE_Y, verdict, 19, WHITE, min(1, spread * 1.5), ha="right", weight="bold")

    # Step 5: the combined interval, whose variance the bar splits by source
    if s["bar"] > 0:
        grow, (middle, left, right) = ease(s["bar"] * 2), combined
        ends = [x_at(middle - (middle - left) * grow), x_at(middle + (right - middle) * grow)]
        ax.plot(ends, [COMBINED_Y] * 2, color=WHITE, lw=3.4, alpha=grow, solid_capstyle="butt", zorder=3)
        ax.add_patch(Circle((x_at(middle), COMBINED_Y), 8, color=WHITE, alpha=grow, lw=0, zorder=4))
        verdict = "Difference" if left > 0 or right < 0 else "No clear difference"
        text(48, COMBINED_Y, "Combined", 20, WHITE, grow, weight="bold")
        text(168, COMBINED_Y, "average pipeline", 19, SOFT, grow)
        text(1152, COMBINED_Y, verdict, 19, WHITE, grow, ha="right", weight="bold")

    # Steps 5 and 6: uncertainty by source. The bar always fills the full width.
    if s["bar"] > 0:
        shown = min(1, s["bar"] * 2)
        text(48, BAR_Y - 20, "Combined uncertainty by source", 19, WHITE, shown, weight="semibold")
        widths, x, key_x = BAR_WIDTH * share, 48, 48
        for j, width in enumerate(widths):
            visible = max(0, min(width, 48 + BAR_WIDTH * s["bar"] - x))
            if visible > 0:
                ax.add_patch(Rectangle((x, BAR_Y), max(0, visible - 2), 36, color=SOURCE_COLORS[j], lw=0))
            if visible >= width - 1 and width > 50:
                text(x + (width - 2) / 2, BAR_Y + 18.5, f"{100 * share[j]:.0f}%", 19, NAVY, ha="center", weight="semibold")
            x += width
            small = f" {100 * share[j]:.0f}%" if width <= 50 else ""
            ax.add_patch(Rectangle((key_x, BAR_Y + 59), 14, 14, color=SOURCE_COLORS[j], alpha=shown, lw=0))
            text(key_x + 22, BAR_Y + 66.5, SOURCES[j] + small, 19, BODY, shown)
            key_x += KEY_WIDTHS[j]
        done, start = ease((s["bar"] - 0.9) / 0.1), 48 + widths[:3].sum()
        ax.plot([start, x - 2], [BAR_Y - 5] * 2, color=WHITE, lw=2.2, alpha=done)
        label = f"Preprocessing {100 * share[3:].sum():.0f}%"
        text((start + x) / 2, BAR_Y - 20, label, 19, WHITE, done, ha="center", weight="semibold")

    # Step 6: sample slider
    if s["slider"] > 0:
        a, x0, x1 = s["slider"], 880, 1080
        x = x0 + (x1 - x0) * (s["samples"] - 1) / (MOST - 1)
        ax.plot([x0, x1], [92, 92], color="#4b6b80", lw=5, alpha=a, solid_capstyle="round", zorder=2)
        ax.plot([x0, x], [92, 92], color=MINT, lw=5, alpha=a, solid_capstyle="round", zorder=3)
        ax.add_patch(Circle((x, 92), 11, color=WHITE, alpha=a, lw=0, zorder=4))
        text(862, 92, "Samples", 19, SOFT, a, ha="right")
        text(1152, 92, f"{s['samples']:.0f}\u00d7", 25, WHITE, a, ha="right", weight="bold")

    fig.canvas.draw()
    image = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
    plt.close(fig)
    return image


N = len(PIPELINES)
START = {
    "step": 0,
    "text": 1,  # opacity of the heading text
    "show": [1] + [0] * (N - 1),  # opacity of each pipeline
    "grow": [1] + [0] * (N - 1),  # how far each interval is drawn
    "truth": 0,
    "truth_at": 1.7,
    "range": 0,
    "dim": 1,
    "bar": 0,
    "slider": 0,
    "samples": 1,
}


def timeline():
    """List of (state, milliseconds)."""
    state, frames = dict(START), []

    def add(ms=40, **changes):
        state.update(changes)
        frames.append((dict(state), ms))

    def move(count, change, ms=40):
        for k in range(1, count + 1):
            add(ms, **change(k / count))

    def next_step(step):
        add(text=0.5)
        add(text=0)
        state["step"] = step

    def pipelines(t):
        progress = [t * 2.6 - (i - 1) * 0.2 for i in range(1, N)]
        return {
            "text": ease(t * 3),
            "show": [1] + [ease(u * 2) for u in progress],
            "grow": [1] + [ease(u * 2 - 0.8) for u in progress],
        }

    add(3000)
    next_step(1)
    move(36, pipelines)
    add(5100, text=1)
    next_step(2)
    move(
        50,
        lambda t: {
            "text": ease(t * 8),
            "truth": ease(t * 8) * (1 - ease((t - 0.94) / 0.06)),
            "truth_at": 1.7 + 1.5 * math.sin(t * 4 * math.pi),
        },
        ms=80,
    )
    add(1560, text=1)
    next_step(3)
    move(28, lambda t: {"text": ease(t * 3), "truth": 0, "range": ease((t - 0.1) / 0.9)})
    add(5500, text=1)
    next_step(4)
    move(28, lambda t: {"text": ease(t * 3), "dim": 1 - 0.6 * ease(t * 3), "bar": ease((t - 0.15) / 0.85)})
    add(5500, text=1)
    next_step(5)
    move(10, lambda t: {"text": ease(t * 2), "dim": 0.4 + 0.6 * ease(t), "slider": ease(t)})
    add(1560, text=1)
    move(50, lambda t: {"samples": 1 + (MOST - 1) * ease(t)})
    add(5500)
    return frames


def main():
    check()
    output = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("six-steps.gif")
    frames = timeline()
    images = [draw(state) for state, _ in frames]
    times = [ms for _, ms in frames]
    # One shared set of 128 colors keeps the file small and stops flicker.
    held = [image for image, ms in zip(images, times) if ms > 1000]
    sheet = Image.new("RGB", (WIDTH, HEIGHT * len(held)))
    for i, image in enumerate(held):
        sheet.paste(image, (0, i * HEIGHT))
    palette = sheet.quantize(128, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    images = [i.quantize(palette=palette, dither=Image.Dither.NONE) for i in images]
    images[0].save(
        output, save_all=True, append_images=images[1:], duration=times, loop=0, optimize=False, disposal=1
    )
    print(f"{output}: {output.stat().st_size / 1e6:.1f} MB, {sum(times) / 1000:.0f} s, font {FONT}")


if __name__ == "__main__":
    main()