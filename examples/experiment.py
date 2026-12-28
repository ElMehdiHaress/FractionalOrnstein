"""Common-noise comparison of mean reversion. Run from the repository root."""
import numpy as np
import matplotlib.pyplot as plt


def main():
    np.random.seed(42)
    colors = ("#00766e", "#c55324", "#344e93")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", alpha=.2)
        ax.set_prop_cycle(color=colors)
    rng = np.random.default_rng(42)
    n, horizon, h = 512, 4, .4
    t = np.linspace(0, horizon, n+1)
    dt = horizon/n
    k = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    cov = .5 * dt**(2*h) * (abs(k-1)**(2*h) + (k+1)**(2*h) - 2*k**(2*h))
    noise = np.linalg.cholesky(cov) @ rng.standard_normal((n, 500))
    for theta in (1, 3, 6):
        x = np.zeros((n+1, 500))
        decay = np.exp(-theta*dt)
        for j in range(n):
            x[j+1] = decay * (x[j] + 2*noise[j])
        a.plot(t, x[:, 0], label=f"θ = {theta}", lw=1)
        b.plot(t, np.mean(x*x, axis=1), label=f"θ = {theta}")
        print(theta, np.mean(x[n//2:]**2))
    a.set(title="One shared noise realisation", xlabel="Time", ylabel="State")
    b.set(title="Mean square across 500 paths", xlabel="Time", ylabel="Mean square state")
    for ax in (a, b):
        if ax.get_legend_handles_labels()[0]:
            ax.legend(frameon=False, fontsize=9)
    fig.savefig("experiment.png", dpi=170)


if __name__ == "__main__":
    main()
