% For H = 1/2, M independent increments have variance T/M.
rng(42);
M = 4096;
for T = [1, 4]
    increments = diff(fbm1d(0.5, M, T));
    ratio = sum(increments.^2) / T;
    assert(abs(ratio - 1) < 0.12, 'Unexpected Brownian increment variance');
end
