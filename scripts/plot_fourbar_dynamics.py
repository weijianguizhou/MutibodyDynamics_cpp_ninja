from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
plt.rcParams["axes.unicode_minus"] = False

root = Path(__file__).resolve().parents[1]
data = pd.read_csv(root / "results" / "fourbar_dynamics.csv")

fig, axes = plt.subplots(2, 2, figsize=(11, 7))

ax = axes[0, 0]
for column, label in [
    ("x1", r"$x_1$"),
    ("y1", r"$y_1$"),
    ("x2", r"$x_2$"),
    ("y2", r"$y_2$"),
]:
    ax.plot(data["t"], data[column], label=label)
ax.set_xlabel("t / s")
ax.set_ylabel("q / m")
ax.set_title("(a) 广义坐标")
ax.grid(True)
ax.legend(ncol=2)

ax = axes[0, 1]
for column, label in [
    ("x1d", r"$\dot{x}_1$"),
    ("y1d", r"$\dot{y}_1$"),
    ("x2d", r"$\dot{x}_2$"),
    ("y2d", r"$\dot{y}_2$"),
]:
    ax.plot(data["t"], data[column], label=label)
ax.set_xlabel("t / s")
ax.set_ylabel(r"$\dot{q}$ / (m/s)")
ax.set_title("(b) 广义速度")
ax.grid(True)
ax.legend(ncol=2)

ax = axes[1, 0]
ax.plot(data["t"], data["total_energy"] - data["total_energy"].iloc[0])
ax.set_xlabel("t / s")
ax.set_ylabel(r"$E - E_0$ / J")
ax.set_title("(c) 能量漂移")
ax.grid(True)

ax = axes[1, 1]
ax.semilogy(data["t"], data["constraint_norm"].clip(lower=1e-18))
ax.set_xlabel("t / s")
ax.set_ylabel(r"$\|c\|_2$")
ax.set_title("(d) 约束违约")
ax.grid(True, which="both")

fig.tight_layout()
output = root / "results" / "fourbar_dynamics.png"
fig.savefig(output, dpi=300)
print(f"已保存: {output}")
