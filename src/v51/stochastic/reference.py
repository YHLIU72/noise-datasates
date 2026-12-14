"""Reference utilities for V5.1-S. Not a complete HVAC solver or calibrated model."""
from __future__ import annotations
import hashlib
import json
import numpy as np
from scipy.signal import welch, lfilter

P0 = 2e-5

def rng_for(seed, *keys):
    payload = json.dumps([int(seed), *keys], ensure_ascii=False,
                         separators=(',', ':'), sort_keys=True).encode('utf-8')
    words = np.frombuffer(hashlib.sha256(payload).digest(), dtype='<u4').tolist()
    return np.random.default_rng(np.random.SeedSequence(words))


def integral(f, s):
    f, s = np.asarray(f, float), np.asarray(s, float)
    if (f.ndim != 1 or len(f) < 2 or s.shape != f.shape or
        not np.all(np.diff(f) > 0) or not np.isfinite(f).all() or
        not np.isfinite(s).all() or np.any(s < 0)):
        raise ValueError('bad frequency grid or source')
    return float(np.sum(np.diff(f) * (s[:-1] + s[1:]) / 2))


def freeze_reference(f, raw_ref, W_ref):
    """Per-source conversion constants from ONE fixed reference; unit = W / raw integral."""
    if set(raw_ref) != set(W_ref):
        raise ValueError('source keys mismatch')
    scales = {}
    for k, raw in raw_ref.items():
        I = integral(f, raw)
        if I <= 0 or not np.isfinite(W_ref[k]) or W_ref[k] <= 0:
            raise ValueError(f'no valid nonzero reference for {k}')
        scales[k] = float(W_ref[k] / I)
    return scales


def source_psd(f, raw, scales):
    if set(raw) != set(scales):
        raise ValueError('source keys mismatch')
    out, power = {}, {}
    for k, shape in raw.items():
        if not np.isfinite(scales[k]) or scales[k] <= 0:
            raise ValueError('invalid scale')
        out[k] = np.asarray(shape, float) * scales[k]
        power[k] = integral(f, out[k])
    return out, power


def normalized_shape(f, raw):
    """Only for mechanisms whose total power is specified independently."""
    I = integral(f, raw)
    if I <= 0:
        raise ValueError('zero shape integral')
    return np.asarray(raw, float) / I


def budget_source(f, shape, available_W, eta):
    """Source W/Hz from a named available power and an explicit efficiency."""
    if not np.isfinite(available_W) or available_W < 0 or not 0 <= eta <= 1:
        raise ValueError('invalid source energy budget')
    return available_W * eta * normalized_shape(f, shape)


def blade_order_factor(k, angles_rad, relative_load):
    """Uniform identical blades => 1 at k=mZ, 0 at other integer orders."""
    k = np.atleast_1d(np.asarray(k, float))
    theta, a = np.asarray(angles_rad, float), np.asarray(relative_load, float)
    if theta.ndim != 1 or len(theta) == 0 or a.shape != theta.shape:
        raise ValueError('blade array shape mismatch')
    if not np.isfinite(theta).all() or not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError('invalid blade data')
    return np.exp(-1j * k[:, None] * theta[None, :]) @ a / len(theta)


def corcos_block(f, auto_psd, x_m, z_m, Uc, ax, az):
    """Single homogeneous convecting wall-pressure block; Pa^2/Hz."""
    f = np.asarray(f, float)
    p = np.asarray(auto_psd, float)
    x, z = np.asarray(x_m, float), np.asarray(z_m, float)
    if (p.shape != (len(f), len(x)) or z.shape != x.shape or Uc <= 0
        or ax < 0 or az < 0 or np.any(p < 0) or not np.isfinite(p).all()):
        raise ValueError('bad CSD inputs')
    dx, dz = x[:, None]-x[None, :], z[:, None]-z[None, :]
    k = 2*np.pi*f[:, None, None]/Uc
    C = np.exp(-k*(ax*np.abs(dx)+az*np.abs(dz)) - 1j*k*dx)
    return np.sqrt(p[:, :, None]*p[:, None, :])*C


def pressure_psd(H, S):
    H, S = np.asarray(H, complex), np.asarray(S, complex)
    if H.ndim != 2 or S.shape != (H.shape[0], H.shape[1], H.shape[1]):
        raise ValueError('H/S mismatch')
    if not np.isfinite(S).all() or not np.isfinite(H).all():
        raise ValueError('nonfinite H/S')
    scale = np.maximum(np.max(np.abs(S), axis=(1, 2)), 1e-300)
    if np.any(np.max(np.abs(S-S.swapaxes(1,2).conj()),axis=(1,2)) > 1e-9*scale):
        raise ValueError('non-Hermitian CSD')
    S = (S+S.swapaxes(1,2).conj())/2
    if np.any(np.linalg.eigvalsh(S)[:, 0] < -1e-9*scale):
        raise ValueError('non-PSD CSD')
    p = np.einsum('fi,fij,fj->f', H, S, H.conj()).real
    return np.maximum(p, 0.0)


def modal_response(f, fn, zeta, modal_mass, generalized_force):
    """Complex modal displacement (m) for RMS generalized force (N)."""
    w = 2*np.pi*np.asarray(f, float)[:, None]
    wn = 2*np.pi*np.asarray(fn, float)[None, :]
    zeta = np.asarray(zeta, float)[None, :]
    m = np.asarray(modal_mass, float)[None, :]
    F = np.asarray(generalized_force, complex)
    if np.any(wn <= 0) or np.any(zeta <= 0) or np.any(m <= 0):
        raise ValueError('nonphysical mode')
    if F.shape != (len(w), wn.shape[1]):
        raise ValueError('force shape mismatch')
    return F/(m*(wn**2-w**2+2j*zeta*wn*w))


def ou_process(n, fs, tau, sigma, rng):
    """Stationary OU: sigma is stationary standard deviation, not diffusion amplitude."""
    if n < 1 or fs <= 0 or tau <= 0 or sigma < 0:
        raise ValueError('invalid OU parameters')
    a = np.exp(-1/(fs*tau))
    innovation = sigma*np.sqrt(-np.expm1(-2/(fs*tau)))
    # lfilter's first output = b*x[0] + zi. Start from stationary previous state.
    y, _ = lfilter([innovation], [1, -a], rng.standard_normal(n),
                   zi=[a*rng.normal(0, sigma)])
    return y


def colored_gaussian_from_psd(f, S, fs, n, rng):
    """Real zero-mean Gaussian sample with one-sided target PSD in Pa^2/Hz.
    Interpolation is linear in power; outside supplied band assumed zero.
    DC/Nyquist omitted deliberately. No Hann leakage applied at this stage.
    """
    integral(f, S)
    if fs <= 0 or n < 2 or f[0] < 0 or f[-1] > fs/2:
        raise ValueError('invalid sampling range')
    ff = np.fft.rfftfreq(n, 1/fs)
    s = np.interp(ff, f, S, left=0.0, right=0.0)
    X = np.sqrt(fs*n*s/4)*(rng.standard_normal(len(ff)) +
                             1j*rng.standard_normal(len(ff)))
    X[0] = 0
    if n % 2 == 0:
        X[-1] = 0
    return np.fft.irfft(X, n=n)


def virtual_record(f, broadband_pa2_hz, tones, rpm_mean, seed, record_key,
                   fs=51200, duration_s=20., rpm_sd=0., rpm_tau_s=0.3):
    """Minimal microphone-domain recording kernel; PSD already includes transfers.
    tones: list of (integer order, complex RMS pressure Pa), same rotor reference.
    Tone pressure assumed locally constant over speed jitter; no pre-broadened tones.
    background/self-noise must already be included in broadband_pa2_hz exactly once.
    """
    n = int(round(fs*duration_s))
    if not np.isfinite(rpm_mean) or rpm_mean <= 0:
        raise ValueError('invalid nominal speed')
    rpm = rpm_mean + ou_process(n, fs, rpm_tau_s, rpm_sd,
                                rng_for(seed, record_key, 'rpm'))
    if np.any(rpm <= 0):
        raise ValueError('nonpositive speed draw; reject or use bounded physical model')
    theta = 2*np.pi*np.cumsum(rpm)/(60*fs)
    theta += rng_for(seed, record_key, 'phase').uniform(0, 2*np.pi)
    p = colored_gaussian_from_psd(f, broadband_pa2_hz, fs, n,
                                 rng_for(seed, record_key, 'broadband'))
    for order, prms in tones:
        if order <= 0 or int(order) != order or not np.isfinite(prms):
            raise ValueError('invalid synchronous tone')
        if order*np.max(rpm)/60 >= fs/2:
            raise ValueError('tone above Nyquist; apply physical band policy before call')
        p += np.sqrt(2)*np.real(prms*np.exp(1j*order*theta))
    return p, rpm


def welch_bins(p, fs=51200, df=4.):
    p = np.asarray(p, float)
    nseg = int(round(fs/df))
    if p.ndim != 1 or len(p) < nseg or not np.isclose(fs/nseg, df):
        raise ValueError('bad record or frequency resolution')
    f, S = welch(p, fs=fs, window='hann', nperseg=nseg,
                 noverlap=nseg//2, detrend='constant', scaling='density')
    return f, S*df


def aw_db(f):
    x = np.asarray(f,float)**2
    ra = 12194.**2*x**2/((x+20.6**2)*np.sqrt((x+107.7**2)*(x+737.9**2))*(x+12194.**2))
    return 20*np.log10(ra)+2


def row_metrics(f, P_bins, rpm_obs, Z):
    """OASPL and band-limited octave levels reconstructed from same observed bins."""
    f, P = np.asarray(f,float), np.asarray(P_bins,float)
    if f.shape != P.shape or np.any(P < 0) or not np.isfinite(P).all():
        raise ValueError('bad observed spectrum')
    band = (f >= 20)&(f <= 20000)
    f, P = f[band], P[band]
    df = float(f[1]-f[0])
    db = lambda x: 10*np.log10(np.maximum(np.asarray(x)/P0**2, 1e-300))
    fc = 1000*10**(np.arange(-17,14)/10)
    lo, hi = fc*10**(-.05), fc*10**.05
    W = np.maximum(0,np.minimum(f[None,:]+df/2,hi[:,None])-
                   np.maximum(f[None,:]-df/2,lo[:,None]))/df
    return dict(OASPL_dB=float(db(P.sum())),
                OASPL_dBA=float(db(np.dot(P,10**(aw_db(f)/10)))),
                TO_dB=db(W@P), spectrum_dB=db(P), f_Hz=f,
                BPF_Hz_from_rpm=Z*rpm_obs/60)


def per_run_order_errors(f, y, pred, rpm, Z=38, harmonics=6, df=4.):
    """Use individual masks, not union of all samples. y and pred in dB/bin."""
    f, y, pred, rpm = map(np.asarray,(f,y,pred,rpm))
    if y.shape != pred.shape or y.shape != (len(rpm),len(f)):
        raise ValueError('spectrum shape mismatch')
    valid = (f >= 20)&(f <= 10000)
    mask = np.zeros(y.shape,bool)
    for j in range(1,harmonics+1):
        fc = j*Z*rpm[:,None]/60
        mask |= np.abs(f[None,:]-fc) <= np.maximum(2*df,.015*fc)
    err = np.abs(y-pred)
    def masked_mean(m):
        return float(np.mean(err[m])) if m.any() else float('nan')
    return dict(mae_all=masked_mean(np.broadcast_to(valid,y.shape)),
                mae_tone=masked_mean(mask&valid[None,:]),
                mae_off_tone=masked_mean(~mask&valid[None,:]))


def self_test():
    f = np.arange(20.,20000.1,4.)
    raw = {'TE': np.exp(-f/2000), 'core': np.exp(-f/1000)}
    scales = freeze_reference(f,raw,{'TE':1e-5,'core':2e-6})
    _, W = source_psd(f,{'TE':2*raw['TE'],'core':raw['core']},scales)
    assert np.isclose(W['TE'],2e-5) and np.isclose(W['core'],2e-6)
    theta = 2*np.pi*np.arange(38)/38
    a = blade_order_factor([1,37,38,39,76],theta,np.ones(38))
    assert np.allclose(np.abs(a),[0,0,1,0,1],atol=1e-12)
    C = corcos_block([100.,1000.],np.ones((2,3)),[0,.01,.02],[0,0,0],20.,.1,.7)
    assert np.min(np.linalg.eigvalsh(C)) >= -1e-12
    assert np.allclose(pressure_psd([[1,1]],np.ones((1,2,2))),4)
    assert np.allclose(pressure_psd([[1,-1]],np.ones((1,2,2))),0)
    F = modal_response([100.],[100.],[.03],[1.],[[1.]])
    assert np.isclose(abs(F[0,0]),1/(2*.03*(2*np.pi*100)**2))
    assert np.array_equal(rng_for(1,'unit',1).normal(size=10),rng_for(1,'unit',1).normal(size=10))
    assert not np.array_equal(rng_for(1,'unit',1).normal(size=10),rng_for(2,'unit',1).normal(size=10))
    # pure sinusoid: 1 Pa RMS, BPF order 38 at 1500 rpm -> 950 Hz.
    p, rpm = virtual_record(f,np.zeros_like(f),[(38,1+0j)],1500,2026,'test',duration_s=2.)
    ff, P = welch_bins(p)
    m = row_metrics(ff,P,rpm.mean(),38)
    assert abs(m['OASPL_dB']-20*np.log10(1/P0)) < .02
    assert abs(ff[np.argmax(P)]-950) <= 4
    # White PSD over 20--20k; compare finite-realization power with analytic expectation.
    s = np.full_like(f,1e-8)
    x = colored_gaussian_from_psd(f,s,51200,51200*2,rng_for(7,'white'))
    assert abs(np.mean(x*x)/integral(f,s)-1)<.06
    print('V5.1 reference utility tests: PASS (source, orders, CSD, modes, RNG, Welch, PSD)')

if __name__ == '__main__':
    self_test()
