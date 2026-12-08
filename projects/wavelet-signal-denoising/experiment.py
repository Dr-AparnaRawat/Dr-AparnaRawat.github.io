import numpy as np


def clean_signal(n=1024):
    t = np.arange(n)/n
    return (np.sin(2*np.pi*4*t) + .3*np.sin(2*np.pi*11*t)
            + 1.25*((t>=.30)&(t<.43)) - .9*((t>=.66)&(t<.78)))


def haar_denoise(y, levels=5, adaptive=False):
    a = np.asarray(y, dtype=float).copy()
    details = []
    for _ in range(levels):
        details.append((a[::2]-a[1::2])/np.sqrt(2))
        a = (a[::2]+a[1::2])/np.sqrt(2)
    sigma = np.median(np.abs(details[0]-np.median(details[0])))/.67448975
    threshold = sigma*np.sqrt(2*np.log(len(y)))
    for d in reversed(details):
        tau = threshold
        if adaptive:
            variance = max(np.mean(d*d)-sigma*sigma, 0)
            tau = sigma*sigma/np.sqrt(variance) if variance > 0 else np.max(np.abs(d))
        d = np.sign(d)*np.maximum(np.abs(d)-tau, 0)
        a = np.column_stack(((a+d)/np.sqrt(2),(a-d)/np.sqrt(2))).ravel()
    return a


def cycle_denoise(y):
    return np.mean([np.roll(haar_denoise(np.roll(y,k), adaptive=True),-k) for k in range(16)],axis=0)


def moving_average(y, width=9):
    return np.convolve(np.pad(y, width//2, mode='reflect'), np.ones(width)/width, mode='valid')


def rmse(x, y):
    return np.sqrt(np.mean((x-y)**2))


def main():
    x = clean_signal()
    rng = np.random.default_rng(42)
    print('noise_sd,noisy_rmse,moving_average_rmse,haar_rmse,cycle_spin_rmse')
    for s in (.15,.35,.60):
        values = []
        for _ in range(30):
            y = x+s*rng.standard_normal(len(x))
            values.append([rmse(x,y),rmse(x,moving_average(y)),rmse(x,haar_denoise(y)),rmse(x,cycle_denoise(y))])
        print(f'{s:.2f},'+','.join(f'{v:.4f}' for v in np.mean(values,axis=0)))
    assert np.allclose(haar_denoise(np.ones(1024)),1)
    assert len(haar_denoise(x)) == len(x)


if __name__ == '__main__':
    main()
