from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
plt.rcParams["axes.unicode_minus"] = False

root = Path(__file__).resolve().parents[1]
data = pd.read_csv(root / "results" / "composite_dynamics.csv")

fig, axes = plt.subplots(2, 2, figsize=(11, 7))

ax = axes[0, 0]
for column, label in [("x", "$x$"), ("y", "$y$"), ("z", "$z$")]:
    ax.plot(data["t"], data[column], label=label)
ax.set_xlabel("t / s")
ax.set_ylabel("r / m")
ax.set_title("(a) 位置")
ax.grid(True)
ax.legend()

ax = axes[0, 1]
for column, label in [
    ("theta1", r"$\theta_1$"),
    ("theta2", r"$\theta_2$"),
    ("theta3", r"$\theta_3$"),
]:
    ax.plot(data["t"], data[column], label=label)
ax.set_xlabel("t / s")
ax.set_ylabel(r"$\theta$ / rad")
ax.set_title("(b) 姿态角")
ax.grid(True)
ax.legend()

ax = axes[1, 0]
for column, label in [
    ("theta1d", r"$\dot{\theta}_1$"),
    ("theta2d", r"$\dot{\theta}_2$"),
    ("theta3d", r"$\dot{\theta}_3$"),
]:
    ax.plot(data["t"], data[column], label=label)
ax.set_xlabel("t / s")
ax.set_ylabel(r"$\dot{\theta}$ / (rad/s)")
ax.set_title("(c) 角速度")
ax.grid(True)
ax.legend()

ax = axes[1, 1]
ax.plot(data["t"], data["total_energy"] - data["total_energy"].iloc[0])
ax.set_xlabel("t / s")
ax.set_ylabel(r"$E - E_0$ / J")
ax.set_title("(d) 能量漂移")
ax.grid(True)

fig.tight_layout()
output = root / "results" / "composite_dynamics.png"
fig.show()
fig.savefig(output, dpi=300)
print(f"已保存: {output}")
