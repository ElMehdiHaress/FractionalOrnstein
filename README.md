# Estimating the fractional Ornstein–Uhlenbeck model

**El Mehdi Haress and Yaozhong Hu** · [Statistical Inference for Stochastic Processes (2021)](https://doi.org/10.1007/s11203-020-09235-z)

These MATLAB and GNU Octave routines study estimation of the mean-reversion rate, diffusion coefficient and Hurst index from discrete observations.

## Simulate the driving noise

Run from the repository directory.

```matlab
rng(42)
M = 1024;
T = 1;
B = fbm1d(0.6, M, T);
assert(numel(B) == M + 1 && B(1) == 0)
plot(linspace(0,T,M+1), B)
xlabel('Time')
ylabel('Fractional Brownian motion')
```

## From simulation to estimation

- [Fractional noise](fbm1d.m) provides the driving path. [Moment quantities](eta_quantities.m) feed the [Newton iteration](Newton2.m).
- [Almost sure convergence](Almostsureconvergence_test.m) and [asymptotic distribution](Asymptoticdistribution_test.m) contain the diagnostic experiments. The large simulation loops are commented out for continuous integration.
- [Mathematical notes](ParameteEstimation.pdf) accompany the implementation. For a more general drift model, see [parameter estimation for fractional SDEs](https://github.com/ElMehdiHaress/estimation-for-SDEs).

The Fourier coefficients now use the full increment variance. Earlier versions gave half the intended variance. The [variance check](variance_test.m) tests the Brownian case at two time horizons.

## How strongly does the process return to equilibrium?

The fractional Ornstein–Uhlenbeck model has a linear restoring force,

$$
dX_t=-\theta X_t\,dt+\sigma\,dB_t^H.
$$

The parameter $\theta$ controls how quickly earlier disturbances decay, $\sigma$ scales the noise and $H$ controls the dependence of its increments. Holding the noise fixed lets us see the effect of changing one parameter.

![Three paths driven by identical noise and their mean square state over 500 simulations.](experiment.png)

The simulation starts at zero and uses $H=0.4$, $\sigma=2$ and 512 steps over four time units. Within each trial, all three trajectories use exactly the same fractional increments. A disturbance visible on the green curve also appears on the other two curves, but its effect decays more quickly as $\theta$ increases.

| Mean reversion | Mean square state over the second half |
| ---: | ---: |
| 1 | 1.947 |
| 3 | 0.769 |
| 6 | 0.426 |

The right panel averages the squared state at each time across 500 trials. The table also averages over times 2 through 4. These finite-time measurements help explain why a second moment carries information about the drift. Changing the noise amplitude would also change this moment, so one number alone cannot identify all three parameters.

### How this relates to the MATLAB code

The companion Python script draws fractional increments by factoring their covariance matrix. This provides a small-grid reference independent of the FFT implementation in `fbm1d.m`. The dense factorisation becomes expensive on fine grids. Both the script and `eta_quantities.m` use the update

$$
X_{j+1}=e^{-\theta\Delta t}(X_j+\sigma\Delta B_j^H).
$$

The MATLAB estimation routine also uses lagged products. In `Newton2.m`, the calls at spacings 0.1 and 1 supply three moment conditions. The simulation parameters inside `eta_quantities.m` are fixed separately from the starting values supplied to the Newton iteration. Check both locations before changing a recovery experiment.

### Reproduce this experiment

Run the [figure script](examples/experiment.py) from the repository root in a fresh Python environment.

```bash
python -m pip install numpy matplotlib
python examples/experiment.py
```

The script uses seed 42, prints the numerical summaries and writes `experiment.png`. The figures and rounded values here come from a Python 3.13 run.
