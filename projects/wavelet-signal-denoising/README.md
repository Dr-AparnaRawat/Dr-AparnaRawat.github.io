# Wavelet-Based Signal Denoising

A small numerical study of noise removal from a signal containing both smooth oscillations and abrupt changes. It compares conventional smoothing with multiscale wavelet methods.

## Objective

Remove additive Gaussian noise while preserving signal structure. Compare methods using root mean square error (RMSE) against a known clean signal.

## Methods

1. Moving-average smoothing (9-point centred window with reflected boundaries).
2. Five-level orthonormal Haar wavelet decomposition, universal soft threshold.
3. Adaptive Haar soft thresholding with 16 circular shifts and inverse-shift averaging (cycle spinning).

For consecutive samples x and y, Haar approximation and detail coefficients are (x+y)/√2 and (x−y)/√2. Soft thresholding shrinks details toward zero. Noise standard deviation is estimated from the finest-scale details using the median absolute deviation divided by 0.67448975. The standard threshold is σ√(2 log N). The adaptive method uses a separate threshold for each detail band based on estimated signal variance, max(mean(detail²)−σ²,0); if the variance is zero, the entire band is suppressed. Cycle spinning reduces dependence on the alignment of the Haar grid.

## Experiment

- 1,024 samples over a unit interval.
- Clean signal: a mixture of sinusoids and rectangular pulses.
- Independent additive Gaussian noise at three standard deviations.
- 30 trials per noise level; NumPy seed 42.
- Each method receives exactly the same noisy signal in a given trial.
- Metric: average of per-trial RMSE values. Lower is better.

## Results

| Noise standard deviation | Noisy input | Moving average | Standard Haar | Adaptive Haar + cycle spinning |
| --- | ---: | ---: | ---: | ---: |
| 0.15 | 0.1506 | 0.0774 | 0.1432 | 0.0615 |
| 0.35 | 0.3499 | 0.1299 | 0.2210 | 0.1049 |
| 0.60 | 0.6032 | 0.2095 | 0.2715 | 0.1514 |

![RMSE comparison for three noise levels](results.svg)

At the highest tested noise level, adaptive Haar with cycle spinning reduced average RMSE by approximately 27.7% relative to moving-average smoothing. Standard Haar thresholding was less effective than moving-average smoothing on this example.

## Reproduce

Requires Python 3 and NumPy. In the project directory:

    python -m pip install -r requirements.txt
    python experiment.py

The script prints a CSV table and checks that denoising preserves constant signals and returns the correct number of samples. The tested implementation expects a one-dimensional signal with length divisible by 2**levels.

## Limitations

This is an educational computational study, not a claim of algorithmic novelty. The adaptive thresholding and cycle spinning are established techniques. Results apply to this particular synthetic signal, noise model and fixed parameter settings; no claim is made about real biomedical signals or other datasets. The two enhancements are evaluated together, so their individual effects cannot be separated. The comparison does not tune each method for optimal performance.

## References

- D. L. Donoho and I. M. Johnstone (1994). Ideal spatial adaptation by wavelet shrinkage. Biometrika, 81(3), 425–455.
- R. R. Coifman and D. L. Donoho (1995). Translation-invariant de-noising. In Wavelets and Statistics, Springer.
- S. G. Chang, B. Yu and M. Vetterli (2000). Adaptive wavelet thresholding for image denoising and compression. IEEE Transactions on Image Processing, 9(9), 1532–1546.

## Files

- experiment.py — signal generation, denoising methods and validation
- results.csv — measured average errors
- results.svg — comparison chart derived from results.csv
- requirements.txt — dependency list
