"""
Simulasi Aliran Dua Fase (Air-Udara) dalam Pipa Horizontal
Berdasarkan model Lockhart-Martinelli/Chisholm, Taitel-Dukler,
korelasi frekuensi slug Gregory-Scott, dan pengolahan sinyal Welch.
Mengekspor seluruh dataset ke folder data/ untuk diplot dengan Gnuplot.
"""

import os
import numpy as np
from scipy.optimize import brentq
from scipy.signal import butter, filtfilt, welch

# ==============================================================================
# 1. PARAMETER TABEL I & II
# ==============================================================================
D = 0.025        # Diameter dalam pipa (m)
L = 1.0          # Jarak tap tekanan (m)
rho_L = 997.0    # Massa jenis air (kg/m^3)
rho_G = 1.184    # Massa jenis udara (kg/m^3)
mu_L = 8.9e-4    # Viskositas dinamik air (Pa.s)
mu_G = 1.85e-5   # Viskositas dinamik udara (Pa.s)
nu_L = mu_L / rho_L
g = 9.81         # Percepatan gravitasi (m/s^2)

jL_list = [0.05, 0.15, 0.4, 1.0]
jG_list = [0.2, 0.5, 1.0, 3.0, 8.0, 20.0]

f_cup = 200.0    # Frekuensi cuplik (Hz)
T_rec = 120.0    # Durasi rekaman standar (s)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(DATA_DIR, exist_ok=True)


# ==============================================================================
# 2. MODEL FISIKA: LOCKHART-MARTINELLI / CHISHOLM & TAITEL-DUKLER
# ==============================================================================
def fanning_friction(Re):
    return 16.0 / Re if Re < 2000.0 else 0.046 * (Re ** -0.2)


def pressure_drop_chisholm(jL, jG, C_scale=1.0, muL=mu_L, D_val=D, rhoG=rho_G):
    ReL = rho_L * jL * D_val / muL
    ReG = rhoG * jG * D_val / mu_G
    fL = fanning_friction(ReL)
    fG = fanning_friction(ReG)

    dpL = 2.0 * fL * rho_L * (jL ** 2) / D_val
    dpG = 2.0 * fG * rhoG * (jG ** 2) / D_val
    X = np.sqrt(dpL / dpG)

    tL = ReL >= 2000.0
    tG = ReG >= 2000.0
    if tL and tG:
        C = 20.0
    elif (not tL) and tG:
        C = 12.0
    elif tL and (not tG):
        C = 10.0
    else:
        C = 5.0
    C *= C_scale

    phiL2 = 1.0 + C / X + 1.0 / (X ** 2)
    return phiL2 * dpL * L


def td_geometry(h):
    """Geometri tak berdimensi pipa lingkaran untuk tinggi cairan h_tilde = h_L / D."""
    x = np.clip(2.0 * h - 1.0, -1.0 + 1e-12, 1.0 - 1e-12)
    ang = np.arccos(x)
    sq = np.sqrt(1.0 - x ** 2)
    AL = 0.25 * (np.pi - ang + x * sq)
    AG = 0.25 * (ang - x * sq)
    SL = np.pi - ang
    SG = ang
    Si = sq
    return AL, AG, SL, SG, Si


def solve_equilibrium_hL(jL, jG, muL=mu_L, D_val=D, rhoG=rho_G):
    A_tilde = np.pi / 4.0

    def residual(h):
        AL, AG, SL, SG, Si = td_geometry(h)
        uL = jL * A_tilde / AL
        uG = jG * A_tilde / AG
        DL = 4.0 * AL / SL * D_val
        DG = 4.0 * AG / (SG + Si) * D_val
        ReL = rho_L * uL * DL / muL
        ReG = rhoG * uG * DG / mu_G
        fL = fanning_friction(ReL)
        fG = fanning_friction(ReG)
        tauL = 0.5 * fL * rho_L * (uL ** 2)
        tauG = 0.5 * fG * rhoG * (uG ** 2)
        taui = tauG
        return (
            tauL * SL / (AL * D_val)
            - tauG * SG / (AG * D_val)
            - taui * Si / D_val * (1.0 / AL + 1.0 / AG)
        )

    return brentq(residual, 1e-5, 1.0 - 1e-5, xtol=1e-11)


def classify_taitel_dukler(jL, jG):
    """Mengembalikan (kode_numerik, label, hL_tilde):
       0 = SS (Berlapis halus)
       1 = SW (Berlapis bergelombang)
       2 = I  (Intermiten)
       3 = A  (Annular)
    """
    h = solve_equilibrium_hL(jL, jG)
    AL, AG, SL, SG, Si = td_geometry(h)
    A_tilde = np.pi / 4.0
    uL_tilde = A_tilde / AL
    uG_tilde = A_tilde / AG
    uL = jL * uL_tilde
    uG = jG * uG_tilde

    F = np.sqrt(rho_G / (rho_L - rho_G)) * jG / np.sqrt(D * g)
    kh_lhs = (F ** 2) * (1.0 / ((1.0 - h) ** 2)) * ((uG_tilde ** 2) * Si / AG)
    if kh_lhs >= 1.0:
        if h >= 0.35:
            return 2, "I", h
        else:
            return 3, "A", h

    s_jeff = 0.01
    uG_crit = np.sqrt(4.0 * nu_L * (rho_L - rho_G) * g / (s_jeff * rho_G * uL))
    if uG >= uG_crit:
        return 1, "SW", h
    return 0, "SS", h


def gregory_scott_fs(jL, jG):
    U = jL + jG
    return 0.0226 * ((jL / (g * D)) * (19.75 / U + U)) ** 1.2


# ==============================================================================
# 3. PEMBANGKIT SINYAL SINTETIS & RANTAI PENGOLAHAN
# ==============================================================================
def bandpass_noise(n, f_lo, f_hi, rms_rel, rng):
    pad = int(5.0 * f_cup)
    w = rng.standard_normal(n + 2 * pad)
    b, a = butter(4, [f_lo / (f_cup / 2.0), f_hi / (f_cup / 2.0)], btype="band")
    y = filtfilt(b, a, w)[pad : pad + n]
    return y / (np.std(y) + 1e-15) * rms_rel


def generate_synthetic_signal(pattern, dP, T, rng, f_slug=None, apply_jitter=False):
    n = int(round(T * f_cup))
    if pattern == "SS":
        eps = bandpass_noise(n, 0.05, 20.0, 0.005, rng)
    elif pattern == "SW":
        eps = bandpass_noise(n, 0.2, 4.0, 0.05, rng)
    elif pattern == "A":
        eps = bandpass_noise(n, 4.0, 40.0, 0.08, rng)
    elif pattern == "I":
        s = np.zeros(n)
        mean_period = 1.0 / f_slug
        cur = rng.uniform(0.0, mean_period)
        sigma_ln = 0.35
        mu_ln = np.log(mean_period) - 0.5 * (sigma_ln ** 2)
        width = 0.3 * mean_period
        while cur < T:
            dt_p = rng.lognormal(mu_ln, sigma_ln)
            i0 = int(cur * f_cup)
            i1 = min(n, int((cur + width) * f_cup))
            if i1 > i0:
                s[i0:i1] = 1.0
            cur += dt_p
        eps_b = bandpass_noise(n, 0.2, 20.0, 0.03, rng)
        eps = 0.6 * (s - np.mean(s)) + eps_b
    else:
        raise ValueError(f"Unknown pattern: {pattern}")

    if apply_jitter:
        eps = eps * rng.lognormal(0.0, 0.5)

    ranges = [500.0, 2000.0, 10000.0, 20000.0]
    FS = next(r for r in ranges if r > 1.8 * dP)
    ns = rng.normal(0.0, 0.0002 * FS, n)

    x = dP * (1.0 + eps) + ns
    q = FS / 65536.0
    x = np.round(x / q) * q

    b_lp, a_lp = butter(4, 50.0 / (f_cup / 2.0), btype="low")
    xf = filtfilt(b_lp, a_lp, x)
    return xf


def compute_welch_psd(xf):
    nperseg = min(4096, len(xf))
    f, P = welch(
        xf - np.mean(xf),
        fs=f_cup,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
    )
    P_norm = P / (np.mean(xf) ** 2)
    return f, P_norm


# ==============================================================================
# 4. EKSPOR DATASET UNTUK KEENAM GRAFIK
# ==============================================================================
def export_fig2_dp():
    path = os.path.join(DATA_DIR, "dp_curves.dat")
    with open(path, "w", encoding="utf-8") as fp:
        fp.write("# jG(m/s) dP_0.05(Pa) dP_0.15(Pa) dP_0.40(Pa) dP_1.00(Pa)\n")
        for jG in jG_list:
            vals = [pressure_drop_chisholm(jL, jG) for jL in jL_list]
            fp.write(f"{jG:.4f} " + " ".join(f"{v:.6f}" for v in vals) + "\n")
    print(f"Wrote {path}")


def export_fig3_flow_map():
    # Grid padat pada skala log untuk pm3d map
    jG_grid = np.logspace(np.log10(0.1), np.log10(30.0), 300)
    jL_grid = np.logspace(np.log10(0.03), np.log10(1.5), 300)

    grid_path = os.path.join(DATA_DIR, "flow_map_grid.dat")
    with open(grid_path, "w", encoding="utf-8") as fp:
        fp.write("# jG(m/s) jL(m/s) regime_id(0=SS,1=SW,2=I,3=A)\n")
        for jG in jG_grid:
            for jL in jL_grid:
                code, _, _ = classify_taitel_dukler(jL, jG)
                fp.write(f"{jG:.6f} {jL:.6f} {code}\n")
            fp.write("\n")

    pts_path = os.path.join(DATA_DIR, "flow_map_points.dat")
    with open(pts_path, "w", encoding="utf-8") as fp:
        fp.write("# jG(m/s) jL(m/s) regime dP(Pa)\n")
        for jL in jL_list:
            for jG in jG_list:
                _, pat, _ = classify_taitel_dukler(jL, jG)
                dp = pressure_drop_chisholm(jL, jG)
                fp.write(f"{jG:.4f} {jL:.4f} {pat} {dp:.2f}\n")
    print(f"Wrote {grid_path} and {pts_path}")


def export_fig4_and_fig5_signals_psd():
    rng = np.random.default_rng(101)
    cases = [
        ("SS", 0.05, 0.5),
        ("SW", 0.05, 8.0),
        ("I",  0.40, 3.0),
        ("A",  0.15, 8.0),
    ]
    signals = {}
    psds = {}
    freqs = None

    for pat, jL, jG in cases:
        dP = pressure_drop_chisholm(jL, jG)
        fs_val = gregory_scott_fs(jL, jG) if pat == "I" else None
        xf = generate_synthetic_signal(pat, dP, T_rec, rng, f_slug=fs_val, apply_jitter=False)
        f, Pn = compute_welch_psd(xf)
        signals[pat] = xf
        psds[pat] = Pn
        freqs = f

    n20 = int(20.0 * f_cup)
    t20 = np.arange(n20) / f_cup
    sig_path = os.path.join(DATA_DIR, "signals_20s.dat")
    with open(sig_path, "w", encoding="utf-8") as fp:
        fp.write("# t(s) SS(Pa) SW(Pa) I(Pa) A(Pa)\n")
        for i in range(n20):
            fp.write(
                f"{t20[i]:.4f} {signals['SS'][i]:.4f} {signals['SW'][i]:.4f} "
                f"{signals['I'][i]:.4f} {signals['A'][i]:.4f}\n"
            )

    psd_path = os.path.join(DATA_DIR, "psd_welch.dat")
    with open(psd_path, "w", encoding="utf-8") as fp:
        fp.write("# f(Hz) SS(1/Hz) SW(1/Hz) I(1/Hz) A(1/Hz)\n")
        for i in range(1, len(freqs)):  # skip f=0 for log plot
            fp.write(
                f"{freqs[i]:.6f} {psds['SS'][i]:.6e} {psds['SW'][i]:.6e} "
                f"{psds['I'][i]:.6e} {psds['A'][i]:.6e}\n"
            )
    print(f"Wrote {sig_path} and {psd_path}")


def export_fig6_convergence():
    rng = np.random.default_rng(2026)
    jL_ref, jG_ref = 0.4, 3.0
    dP_ref = pressure_drop_chisholm(jL_ref, jG_ref)
    fs_ref = gregory_scott_fs(jL_ref, jG_ref)
    durations = [5, 10, 20, 40, 80, 160]
    n_real = 60

    path = os.path.join(DATA_DIR, "convergence.dat")
    with open(path, "w", encoding="utf-8") as fp:
        fp.write("# T(s) std_dP(%) std_fpk(Hz)\n")
        for T in durations:
            means = []
            fpks = []
            for _ in range(n_real):
                xf = generate_synthetic_signal("I", dP_ref, T, rng, f_slug=fs_ref, apply_jitter=True)
                means.append(np.mean(xf))
                nperseg = min(4096, len(xf))
                f, P = welch(
                    xf - np.mean(xf),
                    fs=f_cup,
                    window="hann",
                    nperseg=nperseg,
                    noverlap=nperseg // 2,
                )
                mask = (f >= 0.1) & (f <= 20.0)
                fpks.append(f[mask][np.argmax(P[mask])])
            std_dp_pct = np.std(means) / dP_ref * 100.0
            std_fpk_hz = np.std(fpks)
            fp.write(f"{T} {std_dp_pct:.6f} {std_fpk_hz:.6f}\n")
    print(f"Wrote {path}")


def export_fig7_sensitivity():
    jL_ref, jG_ref = 0.4, 3.0
    base = pressure_drop_chisholm(jL_ref, jG_ref)
    # Urutan dari bawah ke atas seperti pada Gambar 7 paper
    params = [
        ("Massa jenis udara {/Symbol r}_G", {"rhoG": 0.8 * rho_G}, {"rhoG": 1.2 * rho_G}),
        ("Diameter pipa D", {"D_val": 0.8 * D}, {"D_val": 1.2 * D}),
        ("Viskositas air {/Symbol m}_L", {"muL": 0.8 * mu_L}, {"muL": 1.2 * mu_L}),
        ("Parameter Chisholm C", {"C_scale": 0.8}, {"C_scale": 1.2}),
    ]
    path = os.path.join(DATA_DIR, "sensitivity.dat")
    with open(path, "w", encoding="utf-8") as fp:
        fp.write("# idx label pct_minus20 pct_plus20\n")
        for idx, (label, kw_m, kw_p) in enumerate(params):
            dp_m = pressure_drop_chisholm(jL_ref, jG_ref, **kw_m)
            dp_p = pressure_drop_chisholm(jL_ref, jG_ref, **kw_p)
            pct_m = (dp_m / base - 1.0) * 100.0
            pct_p = (dp_p / base - 1.0) * 100.0
            fp.write(f'{idx} "{label}" {pct_m:.3f} {pct_p:.3f}\n')
    print(f"Wrote {path}")


if __name__ == "__main__":
    export_fig2_dp()
    export_fig3_flow_map()
    export_fig4_and_fig5_signals_psd()
    export_fig6_convergence()
    export_fig7_sensitivity()
    print("All simulation data exported successfully.")
