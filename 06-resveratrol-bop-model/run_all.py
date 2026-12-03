"""Reproduce every number, table and figure of the article from the data in ./data.

Usage:  python run_all.py
Outputs go to ./out (JSON and CSV) and ./fig (PNG); the run takes well under a minute on a laptop.
After the run, `python verify_manuscript.py` checks the values reported in the article against ./out.
"""

import os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [
    [
        "analysis.py",
        "out",
    ],  # network, KER tables, queries, LOSO, Hedges' g, dose translation, sensitivity
    [
        "robustness.py",
        "out",
    ],  # metric agreement and refits, within-study dose, clinical trials by formulation, routes
    [
        "extra2.py"
    ],  # SYRCLE-based sensitivity, nanoparticle/no-stimulus exclusions, Egger tests, Figure S7
    ["figures.py"],  # Figures 1-3 and S2-S5
    ["fig_s6.py", "out", "fig/FigS6_metric_dose.png"],  # Figure S6
    ["fig_s1_flow.py"],  # Figure S1
]


def main():
    env = dict(os.environ, PYTHONPATH=HERE + os.pathsep + os.environ.get("PYTHONPATH", ""))
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "fig"), exist_ok=True)
    for step in STEPS:
        t = time.time()
        p = subprocess.run(
            [sys.executable] + step, cwd=HERE, env=env, capture_output=True, text=True
        )
        print(f"{' '.join(step):45s} exit {p.returncode}  {time.time() - t:5.1f} s")
        if p.returncode != 0:
            print(p.stderr[-3000:])
            sys.exit(p.returncode)
    print("Done. Now run: python verify_manuscript.py")


if __name__ == "__main__":
    main()
