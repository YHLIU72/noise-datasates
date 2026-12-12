"""Automotive bare HVAC, v4.1. Synthetic reduced-order reference implementation.

python hvac_generator_v4.py example             # one virtual unit, 84 requested points
python hvac_generator_v4.py full_run --full     # 60 units, 5040 requested points
python hvac_generator_v4.py --check             # regression and limiting-case diagnostics
Optional JSON parameter overrides: --config path.json. All spectra are one-sided.
"""

import argparse
from collections import Counter
from dataclasses import asdict, dataclass
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
import scipy
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq
from scipy.special import ndtr


VERSION = "4.1"
PREF2 = (20e-6)**2
SPEEDS = (1000, 1530, 2060, 2600, 3130, 3660, 4200)
MODES = ("face", "face_foot", "foot", "defrost")
NAMES = ("D_imp_mm", "B_imp_mm", "Z_blade", "uneven_mod_rad", "tongue_gap_over_D", "H_evap_mm", "fin_pitch_mm")
BOUNDS = np.array([[135,165], [55,80], [0,.09], [.05,.13], [38,65], [1.2,1.9]])
COMPONENTS = ("air_broadband", "hydrodynamic_wall", "blade_order_lines", "scattered_skirts",
              "mechanical_orders", "electromagnetic_orders", "air_rotational_orders",
              "vortex_shedding_band")
OP_NAMES = ("rpm", "Pin_Pa", "Q_m3s", "dp_fan_total_Pa", "dp_core_Pa", "dp_other_incl_exit_Pa",
            "Pshaft_W", "eta_total", "phi", "residual_Pa", "dR_dQ_Pa_s_m3")
OCT_NOMINAL = (25,31.5,40,50,63,80,100,125,160,200,250,315,400,500,630,800,1000,
               1250,1600,2000,2500,3150,4000,5000,6300,8000,10000)


@dataclass(frozen=True)
class Params:
    # Illustrative priors, except physical constants/conventions documented in the report.
    temperature_K: float = 293.15
    pressure_Pa: float = 101325.
    RH_percent: float = 50.
    mic_xyz_m: tuple = (1., 0., 0.)
    area0_m2: float = .0185
    core_face_m2: float = .039
    mode_areas: tuple = (1., 1.12, .68, .54)
    mode_turn_k: tuple = (2.1, 2.45, 3.2, 4.1)
    psi0: float = 1.
    phi_free: float = .32
    phi_min: float = .025
    eta_peak: float = .62
    core_linear: float = 7.    # Pa per (m/s)
    core_quadratic: float = 8. # Pa per (m/s)^2
    aero_eff: float = 3e-6
    mach_power: float = 2.
    tone_odds: float = .08
    scatter_fraction: float = .85
    skirt_width_order: float = 2.0
    shaft_aero_tone_fraction: float = .25
    shaft_aero_second_order_share: float = .15
    shaft_aero_scatter_fraction: float = .50
    shaft_aero_skirt_width_order: float = .20
    vortex_band_fraction: float = .005
    vortex_strouhal: float = .18
    vortex_bandwidth_fraction: float = .18
    second_harmonic_share: float = .18
    downstream_share: float = .12
    eta_cavity: float = .08
    eta_cavity_M: float = 1.5
    cavity_coupling: float = .045
    tl_ref_hz: tuple = (0., 16384.)
    tl_ref_dB: tuple = (0., 0.)  # matched-power reference core at 50 mm, zero-loss baseline
    E_Pa: float = 2.6e9
    wall_h_m: float = .0025
    loss_factor: float = .05
    rib_stiffness_ratio: float = 4.4
    wall_pressure_coeff: float = .012
    shell_projection: float = .06
    unbalance_kg_m: float = 1e-6
    second_mech_force_ratio: float = 0.
    motor_force_per_torque: float = 1.2  # N/(N m)
    motor_orders: tuple = (12, 24, 36)
    motor_force_ratios: tuple = (1., .45, .25)
    coherence: float = .6
    noise_floor_Pa2_per_Hz: float = 0.
    spectral_roughness_db: float = 1.70
    roughness_correlation_bins: float = 1.5
    roughness_broad_correlation_bins: float = 5.0
    tonal_line_width_fraction: float = .006
    tonal_level_jitter_db: float = .45
    effective_averages: float = 0.  # optional additional per-bin averaging scatter
    rpm_jitter: float = 0.
    pressure_jitter_fraction: float = 0.

    def validate(self):
        for name, value in asdict(self).items():
            if not np.isfinite(np.asarray(value, dtype=float)).all():
                raise ValueError(f"nonfinite parameter {name}")
        for name in ("temperature_K","pressure_Pa","area0_m2","core_face_m2","psi0","phi_free",
                     "eta_peak","eta_cavity","E_Pa","wall_h_m","loss_factor","rib_stiffness_ratio",
                     "skirt_width_order","shaft_aero_skirt_width_order"):
            if getattr(self, name) <= 0:
                raise ValueError(f"{name} must be positive")
        if not (0 <= self.phi_min < self.phi_free and 0 < self.eta_peak <= 1 and 0 <= self.RH_percent <= 100):
            raise ValueError("invalid map, efficiency or humidity")
        for name in ("coherence","scatter_fraction","downstream_share","second_harmonic_share","aero_eff",
                     "shaft_aero_tone_fraction","shaft_aero_second_order_share","shaft_aero_scatter_fraction",
                     "vortex_band_fraction"):
            if not 0 <= getattr(self, name) <= 1:
                raise ValueError(f"{name} must lie in [0,1]")
        for name in ("core_linear","core_quadratic","tone_odds","eta_cavity_M","cavity_coupling","wall_pressure_coeff",
                     "shell_projection","unbalance_kg_m","second_mech_force_ratio","motor_force_per_torque",
                     "noise_floor_Pa2_per_Hz","spectral_roughness_db","tonal_line_width_fraction",
                     "tonal_level_jitter_db","shaft_aero_skirt_width_order","vortex_strouhal",
                     "vortex_bandwidth_fraction","effective_averages"):
            if getattr(self, name) < 0:
                raise ValueError(f"{name} must be nonnegative")
        if min(self.roughness_correlation_bins,self.roughness_broad_correlation_bins) <= 0:
            raise ValueError("roughness correlation scales must be positive")
        if not (0 <= self.rpm_jitter < min(SPEEDS) and 0 <= self.pressure_jitter_fraction < 1):
            raise ValueError("invalid operating-point jitter")
        if len(self.mode_areas)!=4 or min(self.mode_areas)<=0 or len(self.mode_turn_k)!=4 or min(self.mode_turn_k)<0:
            raise ValueError("expected four positive areas and four nonnegative internal losses")
        if np.shape(self.mic_xyz_m)!=(3,) or np.linalg.norm(self.mic_xyz_m)<.3:
            raise ValueError("microphone must be an exterior XYZ coordinate in metres")
        if len(self.motor_orders)!=len(self.motor_force_ratios) or any(x<=0 or int(x)!=x for x in self.motor_orders):
            raise ValueError("invalid motor orders or length mismatch")
        if len(set(self.motor_orders))!=len(self.motor_orders) or any(x<0 for x in self.motor_force_ratios):
            raise ValueError("repeated motor order or negative force ratio")
        if (len(self.tl_ref_hz)<2 or len(self.tl_ref_hz)!=len(self.tl_ref_dB) or min(self.tl_ref_dB)<0
                or np.any(np.diff(self.tl_ref_hz)<=0) or self.tl_ref_hz[0]>0 or self.tl_ref_hz[-1]<16384):
            raise ValueError("matched-power core TL table must cover [0,16384] Hz in increasing order")

    @property
    def rho(self):
        return self.pressure_Pa / (287.05 * self.temperature_K)

    @property
    def c(self):
        return np.sqrt(1.4 * 287.05 * self.temperature_K)


def a_gain(f):
    s = np.asarray(f)**2
    ra = 12194.**2*s**2 / ((s+20.6**2)*np.sqrt((s+107.7**2)*(s+737.9**2))*(s+12194.**2))
    return 10**.2 * ra**2


def air_db_m(f, p):
    t, pr = p.temperature_K/293.15, p.pressure_Pa/101325.
    h = p.RH_percent * 10**(-6.8346*(273.16/p.temperature_K)**1.261 + 4.6151) / pr
    fo = pr*(24 + 4.04e4*h*(.02+h)/(.391+h))
    fn = pr*t**-.5*(9 + 280*h*np.exp(-4.17*(t**(-1/3)-1)))
    vib = .01275*np.exp(-2239.1/p.temperature_K)/(fo+f*f/fo) + .1068*np.exp(-3352/p.temperature_K)/(fn+f*f/fn)
    return 8.686*f*f*(1.84e-11*np.sqrt(t)/pr + t**-2.5*vib)


class Grid:
    def __init__(self, df=4):
        if df not in (2, 4):  # 2 Hz provided for a convergence check
            raise ValueError("supported df is 2 or 4 Hz")
        self.df = df
        self.band_center = 1000*10.**(np.arange(-16,11)/10)
        self.band_edge = 1000*10.**((np.arange(-16,12)-.5)/10)
        self.nb = np.arange(20,10001,df)
        base = np.arange(df/2,16384,df)
        self.edges = np.unique(np.r_[0.,base,20.,10000.,self.band_edge,16384.])
        self.f = (self.edges[1:]+self.edges[:-1])/2
        self.width = np.diff(self.edges)
        self.aw = a_gain(self.f)
        self.native = np.floor(self.f/df+.5).astype(int)
        self.window = (self.f>=20)&(self.f<10000)
        self.nb_index = self.native[self.window] - 20//df
        self.band_index = np.searchsorted(self.band_edge, self.f, side="right")-1
        self.in_band = (self.band_index>=0)&(self.band_index<27)
        self.common = self.window & self.in_band

    def narrow(self, x):
        return np.bincount(self.nb_index, x[self.window], minlength=len(self.nb))

    def project(self, power):
        # Z then A. All integrals refer to the very same elementary positive-frequency cells.
        result = {}
        for suffix, x in (("Z",power), ("A", power*self.aw)):
            result["nb_"+suffix] = self.narrow(x)
            for name, mask in (("bands_full_",self.in_band), ("bands_window_",self.common)):
                result[name+suffix] = np.bincount(self.band_index[mask],x[mask],minlength=27)
            result["below25_"+suffix] = x[self.window & ~self.in_band].sum()
            result["total_"+suffix] = x[self.window].sum()
        return result


def design(seed):
    rng = np.random.default_rng(seed)
    units = []
    for z in (37,39,41,43,45):
        x = np.empty((12,6))
        for d,(lo,hi) in enumerate(BOUNDS):
            x[:,d] = lo+(hi-lo)*(rng.permutation(12)+rng.random(12))/12
        for i, row in enumerate(x):
            units.append((np.insert(row,2,z), ("train" if i<8 else "validation" if i<10 else "test")))
    return units


class NoOperatingPoint(ValueError):
    pass


def operating_point(g, mode, rpm, pin, p):
    if mode not in range(4) or not np.isfinite([rpm,pin]).all() or rpm<=0 or pin>0:
        raise ValueError("require a known mode, positive rpm and nonpositive inlet gauge pressure")
    D, B, z, uneven, gap, core_h, pitch = g
    U = np.pi*D*.001*rpm/60
    scale_Q = np.pi*D*B*1e-6*U
    dyn = p.rho*U**2/2
    pitch_dev = (np.pi*D/z)/11.5-1
    psi = p.psi0*(.08/gap)**.13*np.exp(-1.45*pitch_dev**2-1.8*uneven**2)
    area = p.area0_m2*p.mode_areas[mode]
    loss_scale = core_h/48*(1.5/pitch)**1.6
    a = loss_scale*p.core_linear/p.core_face_m2
    b = loss_scale*p.core_quadratic/p.core_face_m2**2
    other = .5*p.rho*(p.mode_turn_k[mode]+1)/area**2
    def fan(q):
        return dyn*psi*(1-(q/(scale_Q*p.phi_free))**2)
    def balance(q):
        return fan(q) - a*q - (b+other)*q*q + pin
    lo, hi = p.phi_min*scale_Q, p.phi_free*scale_Q
    if balance(lo)<0 or balance(hi)>0:
        raise NoOperatingPoint("no_bracket_in_admitted_map")
    q = brentq(balance,lo,hi,xtol=1e-14,rtol=1e-12)
    slope = -2*dyn*psi*q/(scale_Q*p.phi_free)**2-a-2*(b+other)*q
    dp = fan(q)
    if q<=0 or dp<=0 or slope>=0 or abs(balance(q))>1e-6*max(1,dp):
        raise NoOperatingPoint("invalid_flow_pressure_stability_or_residual")
    phi = q/scale_Q
    eta = p.eta_peak*np.exp(-5*(phi-.155)**2)
    return np.array([rpm,pin,q,dp,a*q+b*q*q,other*q*q,q*dp/eta,eta,phi,balance(q),slope])


def order_weights(z, amplitude, harmonic_share):
    base = 2*np.pi*np.arange(z)/z
    theta = base + amplitude*(np.sin(2*base)+.45*np.cos(3*base))
    if np.min(np.diff(np.r_[theta, theta[0]+2*np.pi]))<=0:
        raise ValueError("overlapping blade angular positions")
    order = np.arange(1, int(2.5*z)+1)
    phase = abs(np.exp(-1j*np.outer(order,theta)).mean(axis=1))**2
    w = np.zeros(len(order))
    for harmonic, share in ((1,1-harmonic_share),(2,harmonic_share)):
        in_family = (order >= (harmonic-.5)*z) & (order < (harmonic+.5)*z)
        a = phase[in_family]*np.exp(-.5*((order[in_family]-harmonic*z)/(.34*z))**2)
        a[a<1e-14*a.max()] = 0
        w[in_family] = share*a/a.sum()
    return order[w>0], w[w>0]


def radiation_path(position, grid, p):
    r = np.linalg.norm(np.asarray(p.mic_xyz_m)-position)
    return (np.sqrt(p.rho*p.c/(2*np.pi))/r * 10**(-air_db_m(grid.f,p)*r/20)
            * np.exp(-2j*np.pi*grid.f*r/p.c))


def panel(a, b, grid, p):
    # Simply supported effective plate, single (1,1) mode; complex mobility v/F.
    mass_area = 1060*p.wall_h_m*1.18
    stiffness = p.rib_stiffness_ratio*p.E_Pa*p.wall_h_m**3/(12*(1-.38**2))
    wn = np.pi**2*np.sqrt(stiffness/mass_area)*(a**-2 + b**-2)
    area = a*b
    w = 2*np.pi*grid.f
    modal_mass = mass_area*area/4
    mobility = 1j*w/(modal_mass*(wn**2-w*w+1j*p.loss_factor*wn**2))
    ka2 = (w/p.c)**2*area/np.pi
    sigma = ka2/(1+ka2)
    # RMS modal peak velocity -> spatial mean-square velocity of this mode (1/4).
    return mobility*np.sqrt(p.rho*p.c*area*sigma/4), area, wn/(2*np.pi)


class Unit:
    def __init__(self, g, grid, p):
        self.g = np.asarray(g, dtype=float)
        if self.g.shape!=(7,) or not np.isfinite(g).all():
            raise ValueError("expected seven finite geometry values")
        d_mm, b_mm, z, amp, gap, h_mm, pitch = self.g
        continuous = self.g[[0,1,3,4,5,6]]
        if z not in (37,39,41,43,45) or np.any(continuous<BOUNDS[:,0]) or np.any(continuous>BOUNDS[:,1]):
            raise ValueError("geometry outside the v4 design domain")
        self.orders, self.weights = order_weights(int(z), amp, p.second_harmonic_share)
        self.D = d_mm*.001
        lx = .195+.25*(h_mm*.001-.05)
        ly = np.sqrt(.0068/lx*1.25)
        lz = .0068/(lx*ly)
        indices = np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1)])
        self.cavity_freq = .5*p.c*np.sqrt(((indices/np.array([lx,ly,lz]))**2).sum(axis=1))
        self.cav_r = grid.f[None,:]/self.cavity_freq[:,None]
        self.cav_w = 1/indices.sum(axis=1)**1.3
        self.core = (10**(-np.interp(grid.f,p.tl_ref_hz,p.tl_ref_dB)*(h_mm/50)/20)
                     * np.exp(-2j*np.pi*grid.f*(h_mm*.001)/p.c))
        radius = .68*self.D*(1+1.15*gap)
        sc, sa, fsc = panel(2.05*radius,1.90*radius,grid,p)
        box, ba, fbox = panel(lx*.85+h_mm*.001,ly*1.05,grid,p)
        self.sc_path = radiation_path(np.array([-.06,.03,0]),grid,p)
        self.box_path = radiation_path(np.array([.04,0,.05]),grid,p)
        self.wall_force_to_pressure = self.sc_path*sc
        self.wall_area = sa
        # Pressure-induced force on a panel; incident mean-square pressure per watt.
        self.shell = np.array([self.sc_path*sc*sa,self.box_path*box*ba])*p.shell_projection*np.sqrt(p.rho*p.c/p.area0_m2)
        m = .26+.17*(d_mm/150)**2*(b_mm/65)*(z/41)
        k = 4.6e5*(.11/radius)**1.7
        om = 2*np.pi*grid.f
        ka2 = (om/p.c)**2*sa/np.pi
        Ym = 1j*om/(k-m*om**2+1j*.07*k)
        self.mount = self.sc_path*np.sqrt(p.rho*p.c*sa*.25*ka2/(1+ka2))*Ym
        self.modal = np.r_[np.sqrt(k/m)/(2*np.pi),fsc,fbox]
        self.port_paths = []
        for split, sep in zip((.94,.56,.58,.76),(.16,.38,.21,.26)):
            paths = [radiation_path(np.array([sep/2,0,0]), grid, p)*np.sqrt(split),
                     radiation_path(np.array([-sep/2,0,0]),grid,p)*np.sqrt(1-split)]
            self.port_paths.append(np.array(paths))

    def transfers(self, mode, q, grid, p):
        speed = q/(p.area0_m2*p.mode_areas[mode])
        eta = p.eta_cavity + p.eta_cavity_M*speed/p.c
        r = self.cav_r
        cavity = 1 + p.cavity_coupling*np.sum(self.cav_w[:,None]*1j*r/(1-r*r+1j*eta*r),axis=0)
        paths = self.port_paths[mode]
        coh = p.coherence*np.exp(-(grid.f/1800)**2)
        def gain(h):
            # Correlation matrix (1-coh)*I + coh*11^H is positive semidefinite.
            return (1-coh)*np.sum(abs(h)**2,axis=0)+coh*abs(h.sum(axis=0))**2
        a = gain(np.concatenate((paths*cavity*self.core,self.shell)))
        b = gain(paths)  # outlet self-noise is downstream of the core
        return a,b


def broad_fraction(edges, scale_hz):
    x = edges/scale_hz
    survival = (1+x)*np.exp(-x)
    return np.maximum(0., -np.diff(survival))


def lines(edges, frequencies, energy, width_fraction=0.):
    total = np.zeros(len(edges)-1)
    frequencies = np.asarray(frequencies, dtype=float)
    energy = np.asarray(energy, dtype=float)
    if width_fraction <= 0:
        hit = np.searchsorted(edges,frequencies,side="right")-1
        good = (hit>=0)&(hit<len(edges)-1)
        return np.bincount(hit[good],weights=energy[good],minlength=len(edges)-1)
    min_width = .75*np.median(np.diff(edges))
    for f0, value in zip(frequencies, energy):
        sigma = max(min_width, abs(f0)*width_fraction)
        kernel = np.diff(ndtr((edges-f0)/sigma))
        kernel = np.maximum(kernel, 0.)
        norm = kernel.sum()
        if norm > 0:
            total += value*kernel/norm
    return total


def gaussian_band(edges, center_hz, sigma_hz, energy):
    """Allocate a finite-energy Gaussian vortex band over positive-frequency cells."""
    kernel = np.diff(ndtr((edges-center_hz)/sigma_hz))
    kernel = np.maximum(kernel, 0.)
    norm = kernel.sum()
    return energy*kernel/norm if norm > 0 else np.zeros(len(edges)-1)


def roughen_weights(weights, rng, spread_db):
    weights = np.asarray(weights, dtype=float)
    total = weights.sum()
    if total <= 0 or spread_db <= 0:
        return weights.copy()
    gain = 10**(rng.normal(0., spread_db, size=weights.shape)/10)
    varied = weights*gain
    return varied*(total/varied.sum())


def correlated_roughness(power, grid, rng, p):
    """Add a repeatable, correlated spectrum texture without changing integrated power."""
    if p.spectral_roughness_db <= 0 or not np.any(power):
        return power.copy()
    count = int(grid.native.max())+1
    short = gaussian_filter1d(rng.normal(size=count), p.roughness_correlation_bins, mode="reflect")
    broad = gaussian_filter1d(rng.normal(size=count), p.roughness_broad_correlation_bins, mode="reflect")
    short_sd, broad_sd = short.std(), broad.std()
    if short_sd <= 0 or broad_sd <= 0:
        return power.copy()
    field = .75*(short/short_sd)+.25*(broad/broad_sd)
    field /= field.std()
    f = np.maximum(np.arange(count)*grid.df, 20.)
    position = np.clip(np.log10(f/20.)/np.log10(10000./20.), 0., 1.)
    amplitude = p.spectral_roughness_db*(1.15-.05*position)
    gain = 10**(field*amplitude/10.)
    cell_gain = gain[grid.native]
    weighted_gain = np.sum(power*cell_gain)
    if weighted_gain <= 0:
        return power.copy()
    return power*cell_gain*(power.sum()/weighted_gain)


def skirts(edges, frequencies, weights, width):
    # One-sided Lorentzian plus its negative-frequency image integrates to unity on [0,infinity).
    total = np.zeros(len(edges)-1)
    if not np.any(weights):
        return total
    for f0, weight in zip(frequencies,weights):
        cumulative = (np.arctan((edges-f0)/width) + np.arctan((edges+f0)/width))/np.pi
        total += weight*np.diff(cumulative)
    return total


def levels(p2):
    with np.errstate(divide="ignore"):
        return 10*np.log10(np.asarray(p2)/PREF2)


def spectrum(unit, mode, op, grid, p, rng):
    rpm, pin, q, dp, _, _, power, eta, phi, _, _ = op
    D, B, z, uneven, gap, _, pitch = unit.g
    fr = rpm/60
    tip = np.pi*unit.D*fr
    air_power = p.aero_eff*power*((tip/p.c)/.1)**p.mach_power
    if air_power>power:
        raise ValueError("aero source power exceeds shaft power")
    odds = p.tone_odds*(.08/gap)**1.35
    wb = air_power/(1+odds)
    wt = air_power-wb
    freqs = unit.orders*fr
    # Keep budgets on the full positive axis; truncation never reallocates power to in-band cells.
    vortex_power = wb*p.vortex_band_fraction
    wb_remaining = wb-vortex_power
    bup = wb_remaining*(1-p.downstream_share)*broad_fraction(grid.edges,2.1*tip/unit.D)
    bdown = wb_remaining*p.downstream_share*broad_fraction(grid.edges, .22*q/(p.core_face_m2*pitch*.001))
    vortex_center = p.vortex_strouhal*tip/(B*.001)
    vortex_sigma = max(.75*np.median(np.diff(grid.edges)),vortex_center*p.vortex_bandwidth_fraction)
    vortex_band = gaussian_band(grid.edges,vortex_center,vortex_sigma,vortex_power)
    widths = fr*p.skirt_width_order*(1+max(0.,(.155-phi)/.155))
    order_weights = roughen_weights(unit.weights,rng,p.tonal_level_jitter_db)
    shaft_power = wt*p.shaft_aero_tone_fraction
    blade_power = wt-shaft_power
    tone = lines(grid.edges,freqs,blade_power*(1-p.scatter_fraction)*order_weights,p.tonal_line_width_fraction)
    skirt = skirts(grid.edges,freqs,blade_power*p.scatter_fraction*order_weights,widths)
    shaft_orders = np.array([1.,2.])
    shaft_order_weights = roughen_weights(
        np.array([1-p.shaft_aero_second_order_share,p.shaft_aero_second_order_share]),
        rng,p.tonal_level_jitter_db)
    shaft_freqs = shaft_orders*fr
    shaft_tone = lines(grid.edges,shaft_freqs,shaft_power*(1-p.shaft_aero_scatter_fraction)*shaft_order_weights,
                       p.tonal_line_width_fraction)
    shaft_skirt = skirts(grid.edges,shaft_freqs,shaft_power*p.shaft_aero_scatter_fraction*shaft_order_weights,
                         fr*p.shaft_aero_skirt_width_order)
    outside_w = air_power - sum(x.sum() for x in (bup,bdown,vortex_band,tone,skirt,shaft_tone,shaft_skirt))
    if outside_w < -1e-12*max(air_power,1e-30):
        raise ArithmeticError("source energy closure failure")
    gu, gd = unit.transfers(mode,q,grid,p)
    # The pressure coefficient is RMS. For a sinusoidal rotating imbalance the RMS force is /sqrt(2).
    wall_force = p.wall_pressure_coeff*(p.rho*tip*tip/2)*unit.wall_area*p.shell_projection
    wall = abs(unit.wall_force_to_pressure)**2*wall_force**2*broad_fraction(grid.edges,.95*tip/unit.D)
    force1 = p.unbalance_kg_m*(2*np.pi*fr)**2/np.sqrt(2)
    mech_energy = force1**2*np.array([1,p.second_mech_force_ratio**2])
    mech_energy = roughen_weights(mech_energy,rng,p.tonal_level_jitter_db*.5)
    mech = lines(grid.edges,np.array([1,2])*fr,mech_energy,p.tonal_line_width_fraction)
    torque = power/(2*np.pi*fr)
    em_energy = (p.motor_force_per_torque*torque*np.asarray(p.motor_force_ratios))**2
    em_energy = roughen_weights(em_energy,rng,p.tonal_level_jitter_db*.5)
    em = lines(grid.edges,np.asarray(p.motor_orders)*fr,em_energy,p.tonal_line_width_fraction)
    components = np.array([bup*gu+bdown*gd,wall,tone*gu,skirt*gu,mech*abs(unit.mount)**2,
                           em*abs(unit.mount)**2,(shaft_tone+shaft_skirt)*gu,vortex_band*gd])
    if not np.isfinite(components).all() or np.any(components<0):
        raise ArithmeticError("invalid physical components")
    clean = components.sum(axis=0)
    diffuse = components[[0,1,3,7]].sum(axis=0) + grid.width*p.noise_floor_Pa2_per_Hz
    diffuse = correlated_roughness(diffuse,grid,rng,p)
    narrow_lines = components[[2,4,5,6]].sum(axis=0)
    if p.effective_averages>0:
        # Boundary subcells of one native FFT bin share the same surrogate observation factor.
        ripple = rng.gamma(p.effective_averages,1/p.effective_averages,grid.native.max()+1)[grid.native]
    else:
        ripple = 1.
    obs = diffuse*ripple+narrow_lines
    pr = grid.project(obs)
    comp_nb = np.array([grid.narrow(x) for x in components])
    clean_nb = grid.narrow(clean)
    clean_a = grid.narrow(clean*grid.aw)
    if not np.allclose(comp_nb.sum(axis=0),clean_nb,rtol=1e-12,atol=1e-28):
        raise ArithmeticError("component closure failure")
    for s in ("A","Z"):
        if not np.isclose(pr["bands_window_"+s].sum()+pr["below25_"+s],pr["total_"+s],rtol=1e-12,atol=1e-28):
            raise ArithmeticError("band closure failure")
    tonal_nb = comp_nb[[2,4,5,6]].sum(axis=0)
    other_nb = comp_nb[[0,1,3,7]].sum(axis=0)
    prom = (grid.nb>=100)&(grid.nb<=8000)&(other_nb>0)
    prominence = (10*np.log10(1+tonal_nb[prom]/other_nb[prom])).max() if prom.any() else np.nan
    return dict(component_p2_nb=comp_nb.astype("f4"), clean_p2_nb_A=clean_a.astype("f4"),
                spec_nb_db=levels(pr["nb_Z"]).astype("f4"), spec_nb_dba=levels(pr["nb_A"]).astype("f4"),
                spec_oct_full_db=levels(pr["bands_full_Z"]),spec_oct_full_dba=levels(pr["bands_full_A"]),
                spec_oct_window_db=levels(pr["bands_window_Z"]),spec_oct_window_dba=levels(pr["bands_window_A"]),
                below_first_band_Pa2=np.array([pr["below25_Z"],pr["below25_A"]]),
                oaspl_20_10000=np.array([levels(pr["total_Z"]),levels(pr["total_A"])]),
                oaspl_clean_20_10000=np.array([levels(clean_nb.sum()),levels(clean_a.sum())]),
                source_air_W=air_power,source_air_outside_0_16384_W=max(0.,outside_w),
                order_contrast_db=prominence)


def run(destination, full, seed, p):
    p.validate()
    if destination.exists():
        raise FileExistsError(f"Choose a new output directory: {destination}")
    destination.parent.mkdir(parents=True,exist_ok=True)
    grid = Grid()
    units = design(seed)
    if not full:
        units = units[:1]
    counts = Counter()
    max_residual = max_rel_closure = 0.
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix="hvac_build_") as tmp:
        folder = Path(tmp)/"data"
        folder.mkdir()
        manifest = dict(version=VERSION,provenance="synthetic_reduced_order",calibration_status="unverified",
                        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seed=seed,
                        numpy=np.__version__,scipy=scipy.__version__,parameters=asdict(p),models=[],
                        geometry_fields=NAMES,operating_fields=OP_NAMES,source_components=COMPONENTS,
                        mode_names=MODES,speed_levels_rpm=SPEEDS,pressure_fractions=(0,.5,1),
                        levels_ref_Pa=20e-6,pressure_columns="Z,A",scope_Hz=[20,10000])
        np.savez(folder/"axes.npz", nb_Hz=grid.nb,nb_edges_Hz=np.r_[20,grid.nb[:-1]+grid.df/2,10000],
                 nominal_oct_Hz=OCT_NOMINAL, exact_oct_Hz=grid.band_center,oct_edges_Hz=grid.band_edge)
        for uid,(g, split) in enumerate(units):
            unit = Unit(g,grid,p)
            spectral_rows, operating, keys, rejected = [],[],[],[]
            for mode in range(4):
                for si, nominal in enumerate(SPEEDS):
                    rg = np.random.default_rng(np.random.SeedSequence([seed,1,uid,mode,si]))
                    rpm = nominal+rg.uniform(-p.rpm_jitter,p.rpm_jitter)
                    cap = min(120.,.26*p.rho*(np.pi*g[0]*.001*rpm/60)**2/2)
                    for pi,fraction in enumerate((0.,.5,1.)):
                        pin = -min(cap,cap*fraction*(1+rg.uniform(-p.pressure_jitter_fraction,p.pressure_jitter_fraction)))
                        key = [uid,mode,si,pi]
                        try:
                            op = operating_point(g, mode,rpm,pin,p)
                        except NoOperatingPoint as exc:
                            rejected.append(dict(key=key,rpm=rpm,Pin_Pa=pin,reason=str(exc)))
                            counts["rejected"] += 1
                            continue
                        noise_rng = np.random.default_rng(np.random.SeedSequence([seed,2,*key]))
                        result = spectrum(unit,mode,op,grid,p,noise_rng)
                        linear = PREF2*10**(result["spec_oct_window_dba"]/10)
                        total = PREF2*10**(result["oaspl_20_10000"][1]/10)
                        if total>0:
                            max_rel_closure = max(max_rel_closure,abs(linear.sum()+result["below_first_band_Pa2"][1]-total)/total)
                        max_residual = max(max_residual, abs(op[9]))
                        spectral_rows.append(result)
                        operating.append(op)
                        keys.append(key)
                        counts[split] += 1
            filename = None
            if keys:
                filename = f"unit_{uid:03d}.npz"
                np.savez_compressed(folder/filename,sample_keys=np.array(keys,dtype="i4"),operating=np.array(operating),
                                    **{k:np.stack([row[k] for row in spectral_rows]) for k in spectral_rows[0]})
            manifest["models"].append(dict(unit=uid,split=split,geometry=g.tolist(),file=filename,
                          accepted=len(keys),rejected=rejected,mount_scroll_box_Hz=unit.modal.tolist(),
                          retained_cavity_Hz=unit.cavity_freq.tolist()))
        manifest["summary"] = dict(requested=len(units)*84,accepted=sum(counts[k] for k in ("train","validation","test")),
                 rejected=counts["rejected"],by_split={k:counts[k] for k in ("train","validation","test")},
                 max_abs_flow_residual_Pa=float(max_residual),max_rel_A_common_band_closure=float(max_rel_closure))
        (folder/"manifest.json").write_text(json.dumps(manifest,indent=2,allow_nan=False),encoding="utf-8")
        folder.rename(destination)
    return manifest["summary"]


def regressions():
    p = Params()
    p.validate()
    grid = Grid()
    rng = np.random.default_rng(101)
    white = grid.project(grid.width.copy())
    assert np.allclose(white["bands_full_Z"],np.diff(grid.band_edge))
    assert np.isclose(white["below25_Z"],grid.band_edge[0]-20)
    assert np.isclose(white["total_Z"],9980.)
    assert np.isclose(white["bands_window_Z"].sum()+white["below25_Z"],9980.)
    for hz,in_window in ((16.7,False),(20,True),(9999,True),(11000,False)):
        bin_power = lines(grid.edges,np.array([hz]),np.array([1.]))
        assert grid.narrow(bin_power).sum()==float(in_window)
    order,weight = order_weights(41,0,p.second_harmonic_share)
    assert order.tolist()==[41,82] and np.isclose(weight.sum(),1)
    units = design(2026)
    assert Counter(split for _,split in units)=={"train":40,"validation":10,"test":10}
    g = units[0][0]
    row = operating_point(g,0,2600,-60,p)
    assert row[10]<0 and abs(row[9])<1e-6 and np.isclose(row[6]*row[7],row[2]*row[3])
    try:
        operating_point(g,0,1000,-2000,p)
    except NoOperatingPoint:
        pass
    else:
        raise AssertionError("No-root test did not reject")
    unit = Unit(g,grid,p)
    sample = spectrum(unit,0,row,grid,p,rng)
    from_parts = levels(sample["component_p2_nb"].astype(float).sum())
    assert abs(from_parts-sample["oaspl_clean_20_10000"][0])<1e-5
    assert abs(sample["oaspl_20_10000"][0]-sample["oaspl_clean_20_10000"][0]) < .01
    finer = Grid(2)
    res2 = spectrum(Unit(g,finer,p),0,row,finer,p,rng)
    noise = Params(noise_floor_Pa2_per_Hz=1e-11,effective_averages=40)
    obs1 = spectrum(unit,0,row,grid,noise,np.random.default_rng(3))
    obs2 = spectrum(unit,0,row,grid,noise,np.random.default_rng(3))
    assert np.array_equal(obs1["spec_nb_db"],obs2["spec_nb_db"])
    assert np.array_equal(obs1["component_p2_nb"],obs2["component_p2_nb"])
    assert not np.array_equal(sample["spec_nb_db"],obs1["spec_nb_db"])
    return dict(equal_pitch_orders=order.tolist(),families_sum=float(weight.sum()),rejected_no_root=True,
                white_covered_20_10000_Hz=float(white["total_Z"]),white_full_10k_band_Hz=float(white["bands_full_Z"][-1]),
                uncovered_20_to_first_band_Hz=float(white["below25_Z"]),A_at_1k_dB=float(10*np.log10(a_gain(1000.))),
                check_unit=0,check_mode="face",check_rpm=2600,check_Pin_Pa=-60,flow_residual_Pa=float(row[9]),
                stored_components_minus_total_Z_dB=float(from_parts-sample["oaspl_clean_20_10000"][0]),
                df2_minus_df4_Z_A_dB=(res2["oaspl_20_10000"]-sample["oaspl_20_10000"]).tolist(),
                seeded_observation_reproduced=True,physical_labels_invariant_to_observation=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",nargs="?",type=Path)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--config",type=Path,help="JSON object with overrides for Params")
    parser.add_argument("--seed",type=int,default=2026)
    args = parser.parse_args()
    if args.check:
        print(json.dumps(regressions(),indent=2))
    else:
        if args.destination is None:
            parser.error("a new destination folder is required")
        cfg = json.loads(args.config.read_text(encoding="utf-8-sig")) if args.config else {}
        print(json.dumps(run(args.destination,args.full,args.seed,Params(**cfg)),indent=2))
