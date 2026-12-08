"""Mexican Hat CWT of Gaussian pulses and affine covariance."""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

K = 2 / (np.sqrt(3) * np.pi**0.25)
MU = np.array([-1.0, 0.8])
SIGMA = np.array([0.22, 0.42])
AMP = np.array([1.0, -0.65])


def signal(t, d=1.0, h=0.0):
    t = (np.asarray(t) - h) / d
    return sum(c * np.exp(-0.5 * ((t-m)/s)**2)
               for c, m, s in zip(AMP, MU, SIGMA)) / np.sqrt(d)


def cwt(a, b, d=1.0, h=0.0):
    a, b = np.asarray(a), np.asarray(b)
    out = np.zeros(np.broadcast_shapes(a.shape, b.shape))
    for c, m, s in zip(AMP, MU, SIGMA):
        s, m, c = d*s, d*m+h, c/np.sqrt(d)
        v = a*a+s*s
        z = (b-m)**2/v
        out += K*np.sqrt(2*np.pi)*c*s*a**2.5/v**1.5*(1-z)*np.exp(-z/2)
    return out


def main():
    d, h = 1.4, 0.6
    t = np.linspace(-16, 16, 32001)
    errors = []
    for a in (0.15, 0.4, 0.9):
        for b in (-1.0, 0.0, 1.2):
            u = (t-b)/a
            y = signal(t,d,h)*K*(1-u*u)*np.exp(-u*u/2)/np.sqrt(a)
            numerical = np.sum((y[:-1]+y[1:])/2*np.diff(t))
            errors.append(abs(numerical-cwt(a,b,d,h)))
    a = np.geomspace(0.12, 1.6, 100)[:,None]
    b = np.linspace(-4, 4, 401)[None,:]
    reference = cwt(a,b)
    transformed = cwt(a,b,d,h)
    predicted = cwt(a/d,(b-h)/d)
    covariance_error = np.max(np.abs(transformed-predicted))
    print(f'Max quadrature error (9 points): {max(errors):.3e}')
    print(f'Max covariance error: {covariance_error:.3e}')
    assert max(errors)<1e-8 and covariance_error<1e-10
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    limit = max(np.abs(reference).max(), np.abs(transformed).max())
    for axis, data, title in zip(ax,[reference,transformed],['Original signal','Dilated and translated signal']):
        im = axis.pcolormesh(b.ravel(), a.ravel(), data, shading='auto', cmap='RdBu_r', vmin=-limit, vmax=limit)
        axis.set(xlabel='Location b', ylabel='Scale a', title=title, yscale='log')
    fig.colorbar(im, ax=ax, label='Signed CWT coefficient')
    fig.savefig(Path(__file__).with_name('scalograms.png'), dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()
