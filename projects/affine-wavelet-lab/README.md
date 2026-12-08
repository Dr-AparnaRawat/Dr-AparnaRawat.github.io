# Affine Wavelet Lab

An interactive mathematical demonstration of how signal translation and dilation affect the Mexican Hat continuous wavelet transform (CWT).

[Open the interactive lab](https://dr-aparnarawat.github.io/projects/affine-wavelet-lab/)

## Research question

How does a localized signal's time–scale representation change when the signal is shifted or stretched? Can the transformed wavelet coefficients be predicted from the original coefficients?

## Mathematical model

The signal is a synthetic mixture of two Gaussian pulses, with amplitudes 1 and -0.65, centres -1 and 0.8, and widths 0.22 and 0.42. The Mexican Hat wavelet is

$$\psi(t)=\frac{2}{\sqrt{3}\pi^{1/4}}(1-t^2)e^{-t^2/2}.$$

We use the unitary affine transformation and the L2-normalized CWT:

$$U(d,h)f(t)=d^{-1/2}f((t-h)/d),\quad d>0,$$

$$W_\psi f(a,b)=a^{-1/2}\int_{\mathbb R} f(t)\psi((t-b)/a)\,dt.$$

The standard covariance identity is

$$W_\psi(U(d,h)f)(a,b)=W_\psi f(a/d,(b-h)/d).$$

For a single Gaussian pulse of amplitude c, centre m and width s, writing v=a²+s² and z=(b-m)²/v, its CWT is

$$W_\psi f(a,b)=\frac{2\sqrt{2\pi}}{\sqrt{3}\pi^{1/4}}\frac{cs a^{5/2}}{v^{3/2}}(1-z)e^{-z/2}.$$

This follows by differentiating the Gaussian convolution with respect to b twice. Linearity gives the coefficients of the mixture. Under U(d,h), the pulse parameters become (c/√d, dm+h, ds).

## Experiment

- Adjust dilation and translation independently in the browser.
- Compare the original and transformed signals and their wavelet-energy maps, using a shared colour scale.
- Check covariance on the sampled time–scale grid.
- Independently validate the closed-form coefficients by trapezoidal numerical integration in Python.

### Reproduce the Python experiment

From this directory:

    python -m pip install -r requirements.txt
    python experiment.py

The script prints errors and generates scalograms.png (signed coefficients). The interactive page uses squared coefficients (energy).

### Validation results

For d=1.4 and h=0.6, one local run produced:

| Test | Maximum absolute error |
| --- | ---: |
| Direct quadrature vs. closed form (9 points) | 1.110e-16 |
| Affine covariance (100 × 401 grid) | 4.441e-16 |

Minor floating-point differences across platforms are expected. The script checks tolerances of 1e-8 and 1e-10 respectively.

## Interpretation and limitations

Translation moves localized wavelet structures; dilation moves them along the scale axis as well as the location axis. The identity holds for the full continuous transform under the specified normalization. Finite display windows may crop the structures. The demonstration uses synthetic Gaussian pulses and a known mathematical identity; it is not a novel theorem, a statistical data augmentation study, or validation on real-world signals.

## Files

- index.html — standalone interactive demonstration (no external libraries)
- experiment.py — reproducible Python calculation and figure generation
- requirements.txt — Python dependencies

