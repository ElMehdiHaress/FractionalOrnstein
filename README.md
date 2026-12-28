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
