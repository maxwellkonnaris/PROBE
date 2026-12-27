"""Build docs/uncertainty-split.gif, the second animated example in the README.

    python -m pip install matplotlib numpy pillow
    python docs/make_uncertainty_split.py            # writes docs/uncertainty-split.gif
    python docs/make_uncertainty_split.py other.gif  # writes somewhere else

It splits preprocessing uncertainty into workflow and settings, which add up to 100%.
Step 1 lists the settings PROBE really varies (MENU). The results after it are made up:
edit PIPELINES and every number is recalculated. The step text
in STEPS is typed by hand, so check() stops the build if it no longer matches.
Colors and font come from make_six_steps.py.
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from make_six_steps import BODY, FAINT, FONT, MINT, NAVY, POINTS, SOFT, SOURCE_COLORS, WHITE, WIDTH, YELLOW, ease
from matplotlib.patches import Circle, Rectangle
from PIL import Image

# workflow: {setting: log2 fold change of the same bacterium}, from lowest to highest
PIPELINES = {
    "DADA2": {"shorter reads": 1.46, "standard": 2.10, "pooled samples": 2.44},
    "UNOISE": {"minimum 10 reads": 1.46, "standard": 1.70, "minimum 4 reads": 2.24},
    "OTU": {"0.5 errors allowed": 1.07, "97% identity": 1.46, "99% identity": 1.67},
    "Deblur": {"5 mismatches": 0.63, "10 mismatches": 0.75, "30 mismatches": 1.02},
}
# Main settings PROBE varies by default for paired reads, from settings.py. The first value is the standard one.
MENU = {
    "DADA2": [
        ("Read cut length", "automatic, \u00b120 bases"),
        ("Allowed errors", "2:2, 1:1, 2:5, 2:8"),
        ("Quality cutoff", "2, 11"),
        ("Sample pooling", "none, pseudo, full"),
        ("Chimera ratio", "default, 1, 4"),
    ],
    "UNOISE": [
        ("Merge mismatches", "10, 5, 30"),
        ("Allowed errors", "1, 0.5, 0.01 per base"),
        ("Minimum reads", "8, 4, 10"),
        ("Reads counted", "all, filtered only"),
    ],
    "OTU": [
        ("Merge mismatches", "10, 5, 30"),
        ("Allowed errors", "1, 0.5, 0.01 per base"),
        ("Identity", "97%, 99%"),
        ("Reads counted", "all, filtered only"),
    ],
    "Swarm": [
        ("Merge mismatches", "10, 5, 30"),
        ("Small clusters", "attached, separate"),
        ("Clusters kept", "supported, all"),
    ],
    "mothur": [("Longest repeat", "8, 12 bases"), ("Chimeras removed", "per sample, everywhere")],
    "Deblur": [("Merge mismatches", "10, 5, 30")],
}
STEPS = [
    ("Six workflows, each with its own settings", ""),  # DEFINITIONS are shown here
    (
        "The same reads give different results",
        "Example: one bacterium in 12 of these pipelines.\nEach dot is the result from one workflow with one choice of settings.",
    ),
    (
        "Workflow and settings each move the result",
        "Example: DADA2 with pooled samples is 0.94 above the overall average.\n"
        "Choosing DADA2 moves it up 0.50. Pooling the samples moves it up another 0.44.",
    ),
    (
        "Measure both moves for all 12 pipelines",
        "Orange: from the overall average to the workflow's mean. Peach: from that mean to each pipeline.\n"
        "Square the moves, so up and down both count, then average them.",
    ),
    (
        "Here, workflow matters more: 70% vs 30%",
        "Every pipeline is one workflow move plus one settings move.\n"
        "So the two parts add up to the whole preprocessing uncertainty: 0.21 + 0.09 = 0.30.",
    ),
]
DEFINITIONS = [
    ("Workflow", "the method that turns reads into counts. You choose one."),
    ("Settings", "the options within that method. The first value listed is the standard one."),
]
FOCUS = ("DADA2", "pooled samples")  # the example in step 3
HEIGHT = 816
WORKFLOW, SETTINGS = SOURCE_COLORS[3:]


def calculate():
    """Workflow means, overall average, and the workflow part, settings part and whole."""
    values = [np.array(list(v.values())) for v in PIPELINES.values()]
    means = np.array([v.mean() for v in values])
    center = means.mean()  # workflows count equally
    settings = np.mean([np.mean((v - m) ** 2) for v, m in zip(values, means)])
    whole = np.mean([np.mean((v - center) ** 2) for v in values])  # measured directly, not as a sum
    return means, center, np.mean((means - center) ** 2), settings, whole


def check():
    """Stop if the typed step text, or arithmetic on the rounded numbers, no longer holds."""
    means, center, workflow, settings, whole = calculate()
    mean, value = means[list(PIPELINES).index(FOCUS[0])], PIPELINES[FOCUS[0]][FOCUS[1]]
    moves = [f"{v:.2f}" for v in (value - center, mean - center, value - mean)]
    assert moves == ["0.94", "0.50", "0.44"], "Update the text of step 3."
    assert sum(map(len, PIPELINES.values())) == 12, "Update the text of steps 2 and 4."
    assert abs(workflow + settings - whole) < 1e-12, "The two parts must add up to the whole."
    assert [f"{v:.2f}" for v in (workflow, settings, whole)] == ["0.21", "0.09", "0.30"], "Update the text of step 5."
    assert round(100 * workflow / whole) == 70 and round(100 * settings / whole) == 30, "Update the title of step 5."


def x_at(value):
    return 180 + value * 290


def y_at(row):
    return 240 + row * 88


def finish(fig):
    fig.canvas.draw()
    image = Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy())
    plt.close(fig)
    return image


def draw(s):
    """Draw one frame from a state (see START)."""
    fig = plt.figure(figsize=(WIDTH / 100, HEIGHT / 100), dpi=100, facecolor=NAVY)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.axis("off")

    def text(x, y, words, size=20, color=WHITE, alpha=1, ha="left", weight="regular", va="center", **more):
        if alpha > 0:
            ax.text(
                x, y, words, fontsize=size * POINTS, color=color, alpha=alpha,
                ha=ha, va=va, fontweight=weight, family=FONT, **more,
            )  # fmt: skip

    # Heading
    title, body = STEPS[s["step"]]
    text(48, 52, str(s["step"] + 1), 38, YELLOW, s["text"], weight="bold")
    text(86, 52, title, 38, WHITE, s["text"], weight="bold")
    text(48, 86, body, 22, BODY, s["text"], va="top", linespacing=1.4)
    for i, (word, meaning) in enumerate(DEFINITIONS if s["step"] == 0 else ()):
        text(48, 102 + i * 34, word, 22, (WORKFLOW, SETTINGS)[i], s["text"], weight="bold")
        text(164, 102 + i * 34, meaning, 22, BODY, s["text"])
    for i in range(len(STEPS)):
        color = YELLOW if i == s["step"] else MINT if i < s["step"] else FAINT
        ax.add_patch(Circle((1145 - (len(STEPS) - 1 - i) * 29, 46), 8 if i == s["step"] else 6, color=color, lw=0))
    text(1152, 74, "Made-up values", 18, SOFT, float(s["step"] > 0), ha="right")  # the settings in step 1 are real

    # Step 1: every workflow and the settings PROBE varies
    if s["menu"] > 0.5:
        a = 2 * s["menu"] - 1
        for i, (name, options) in enumerate(MENU.items()):
            y = 212 + i * 90
            ax.plot([48, 1152], [y - 33, y - 33], color=FAINT, lw=1.2, alpha=a)
            text(48, y, name, 23, WORKFLOW, a, weight="bold")
            for k, (setting, values) in enumerate(options):
                text(164 + k * 206, y - 12, setting, 19, SETTINGS, a, weight="semibold")
                text(164 + k * 206, y + 14, values, 18, BODY, a)
        ax.plot([48, 1152], [719, 719], color=FAINT, lw=1.2, alpha=a)
        note = "With extra inputs, PROBE also varies primer removal, chimera references and cleanup of the counts."
        text(48, 752, note, 19, SOFT, a)
        return finish(fig)
    if s["menu"] > 0:  # the plot fades in behind this cover
        ax.add_patch(Rectangle((0, 160), WIDTH, HEIGHT, color=NAVY, alpha=2 * s["menu"], lw=0, zorder=10))

    # One row per workflow, one dot per pipeline
    means, center, workflow, settings, whole = calculate()
    text(x_at(center), 186, "Overall average", 19, WHITE, s["center"], ha="center")
    ax.plot([x_at(center)] * 2, [201, 552], color=WHITE, lw=1.8, ls=(0, (4, 3)), alpha=s["center"], zorder=1)
    for i, (name, options) in enumerate(PIPELINES.items()):
        y, mark, chosen = y_at(i), x_at(means[i]), name == FOCUS[0]
        rest = 1 - 0.8 * s["focus"]  # everything but the example is faint in step 3
        text(48, y, name, 23, WORKFLOW, 1 if chosen else rest, weight="bold")
        # Workflow move: overall average to the workflow's mean
        grow = max(s["example"] * 2 if chosen else 0, s["all"] * 2.4)
        if grow > 0:
            ends = [x_at(center), x_at(center) + (mark - x_at(center)) * ease(grow)]
            ax.plot(ends, [y, y], color=WORKFLOW, lw=10, solid_capstyle="butt", zorder=2)
            ax.plot([mark] * 2, [y - 19, y + 19], color=WORKFLOW, lw=5, alpha=ease(grow * 2 - 1), zorder=4)
        # Settings move: the workflow's mean to each pipeline
        for k, (option, value) in enumerate(options.items()):
            focus = (name, option) == FOCUS
            dot_y, shade = y + (-9, 9, -9)[k], 1 if focus else rest
            grow = ease(max(s["example"] * 2 - 1 if focus else 0, s["all"] * 2.4 - 1.2))
            if grow > 0:
                ends = [mark, mark + (x_at(value) - mark) * grow]
                ax.plot(ends, [dot_y] * 2, color=SETTINGS, lw=3.5, zorder=3)
            ax.add_patch(Circle((x_at(value), dot_y), 8, fc=SETTINGS, ec=NAVY, lw=1.2, alpha=shade, zorder=5))
            x, side = x_at(value) + (10, 0, -10)[k], ("right", "center", "left")[k]
            shown = max(s["labels"], s["focus"]) if focus else s["labels"]
            text(x, y + (-29, 33, -29)[k], option, 18, SETTINGS, shown, ha=side)
            if focus:  # the two moves and their sum, written under the example
                a, b = s["focus"] * ease(s["example"] * 4 - 1), s["focus"] * ease(s["example"] * 4 - 3)
                text((x_at(center) + mark) / 2, y + 33, f"{means[i] - center:.2f}", 21, WORKFLOW, a, "center", "bold")
                text((mark + x_at(value)) / 2, y + 33, f"{value - means[i]:.2f}", 21, SETTINGS, b, "center", "bold")
                ax.plot([x_at(center), x_at(value)], [y + 52] * 2, color=WHITE, lw=2.4, alpha=b)
                text(x_at(value) + 14, y + 52, f"{value - center:.2f} in all", 21, WHITE, b, weight="bold")
    ax.plot([x_at(0), x_at(3)], [554, 554], color=FAINT, lw=1.4)
    for value in range(4):
        text(x_at(value), 571, str(value), 18, SOFT, ha="center")
    text(x_at(1.5), 571, "Log2 fold change", 18, SOFT, ha="center")

    # The two parts, and the whole measured directly
    rows = (
        ("Workflow", "average squared move, overall average to workflow mean", workflow, WORKFLOW, s["all"] * 4 - 2),
        ("Settings", "average squared move, workflow mean to pipeline", settings, SETTINGS, s["all"] * 4 - 3),
        ("Preprocessing", "average squared distance, overall average to pipeline", whole, WHITE, s["split"] * 3),
    )
    for i, (name, how, value, color, shown) in enumerate(rows):
        y, shown = 616 + i * 37 + (i == 2) * 8, ease(shown)
        text(48, y, name, 22, color, shown, weight="bold")
        text(220, y, how, 20, BODY, shown)
        text(940, y, f"{value:.2f}", 22, WHITE, shown, ha="right", weight="semibold")
        text(1152, y, f"{100 * value / whole:.0f}%", 26, color, ease(s["split"] * 3 - 0.6), ha="right", weight="bold")
    ax.plot([880, 1152], [674, 674], color=SOFT, lw=1.4, alpha=ease(s["split"] * 3))

    # The whole bar is the preprocessing uncertainty
    end = 48 + 1104 * ease(s["split"] * 1.8 - 0.8)
    middle = 48 + 1104 * workflow / whole
    for start, stop, color, name, value in (
        (48, middle, WORKFLOW, "Workflow", workflow),
        (middle + 3, 1152, SETTINGS, "Settings", settings),
    ):
        if end > start:
            ax.add_patch(Rectangle((start, 738), min(stop, end) - start, 48, color=color, lw=0))
        label = f"{name} {100 * value / whole:.0f}%"
        text((start + stop) / 2, 763, label, 22, NAVY, ease((s["split"] - 0.85) / 0.15), ha="center", weight="bold")

    return finish(fig)


START = {
    "step": 0,
    "text": 1,  # opacity of the heading text
    "menu": 1,  # 1 for the list of settings, 0 for the plot
    "labels": 1,  # opacity of the setting names
    "center": 0,  # opacity of the overall average
    "focus": 0,  # 1 while only the example is highlighted
    "example": 0,  # progress of step 3
    "all": 0,  # progress of step 4
    "split": 0,  # progress of step 5
}


def timeline():
    """List of (state, milliseconds)."""
    state, frames = dict(START), []

    def add(ms=40, **changes):
        state.update(changes)
        frames.append((dict(state), ms))

    def step(number, count, hold, change):
        add(text=0)
        state["step"] = number
        for k in range(1, count + 1):
            add(text=ease(3 * k / count), **change(k / count))
        add(hold)

    add(5600)  # time to read the list of settings
    step(1, 12, 2700, lambda t: {"menu": 1 - t})
    step(2, 24, 3000, lambda t: {"focus": ease(t * 4), "labels": 1 - ease(t * 4), "center": ease(t * 4), "example": t})
    step(3, 20, 2800, lambda t: {"focus": 1 - ease(t * 4), "all": t})
    step(4, 16, 2800, lambda t: {"split": t})
    return frames


def main():
    check()
    output = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("uncertainty-split.gif")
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
    print(f"{output}: {output.stat().st_size / 1e6:.1f} MB, {sum(times) / 1000:.1f} s, font {FONT}")


if __name__ == "__main__":
    main()
