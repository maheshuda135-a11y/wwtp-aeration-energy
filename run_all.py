"""Run the whole project in order. Total time about 20 minutes on a 4-core laptop."""
import subprocess
import sys

steps = [
    ("Part A: real plant data (Melbourne)", ["analyze_plant_data.py"]),
    ("Part B+C: plant simulations (15 scenarios, slow part)", ["run_scenarios.py"]),
    ("Part B: check against published benchmark", ["validate.py"]),
    ("Part C: scenario figures", ["make_figures.py"]),
]
for title, cmd in steps:
    print(f"\n=== {title} ===", flush=True)
    subprocess.run([sys.executable, "-W", "ignore", *cmd], check=True)
print("\nDone. Figures and numbers are in results/.")
