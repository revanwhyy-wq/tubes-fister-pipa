"""
Karakterisasi Profil Penurunan Tekanan dan Pola Aliran Dua Fase (Air-Udara)
dalam Pipa Transparan Horizontal Berbasis Sensor Tekanan dan Pengolahan Sinyal Python.

Implementasi lengkap seluruh model fisika, pembangkitan sinyal sintetis,
rantai pengolahan sinyal, verifikasi numerik, klasifikasi pohon keputusan,
konvergensi durasi rekaman, analisis sensitivitas, dan visualisasi grafik.

Dependensi utama: numpy, scipy
Dependensi opsional (untuk pohon keputusan scikit-learn & plotting):
    pip install numpy scipy scikit-learn matplotlib
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.signal import butter, filtfilt, welch
from scipy.stats import kurtosis, skew

try:
    from sklearn.model_selection import GroupKFold, StratifiedKFold
    from sklearn.tree import DecisionTreeClassifier

    HAS_SKLEARN = True
except ImportError:
    HAS_SKLEARN = False

try:
    import matplotlib.pyplot as plt

    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False


# ==============================================================================
# 1. PARAMETER TABEL I & II
# ==============================================================================
D = 0.025          # Diameter dalam pipa (m)
L = 1.0            # Jarak tap tekanan (m)
RHO_L = 997.0      # Massa jenis air (kg/m^3)
RHO_G = 1.184      # Massa jenis udara (kg/m^3)
MU_L = 8.9e-4      # Viskositas dinamik air (Pa.s)
MU_G = 1.85e-5     # Viskositas dinamik udara (Pa.s)
NU_L = MU_L / RHO_L
G = 9.81           # Percepatan gravitasi (m/s^2)
RE_CRIT = 2000.0   # Batas laminar-turbulen

JL_VALUES = [0.05, 0.15, 0.4, 1.0]
JG_VALUES = [0.2, 0.5, 1.0, 3.0, 8.0, 20.0]

F_CUP = 200.0      # Frekuensi cuplik (Hz)
T_REC = 120.0      # Durasi rekaman (s)
NOISE_RMS_FS = 0.0002  # 0.02% skala penuh (FS)
ADC_BITS = 16
N_REALIZATIONS = 20
SENSOR_RANGES_PA = [500.0, 2000.0, 10000.0, 20000.0]

# Parameter pembangkit sinyal sintetis (Tabel II)
SIGNAL_PARAMS = {
    "SS": {"rms_rel": 0.005, "band": (0.05, 20.0)},
    "SW": {"rms_rel": 0.05, "band": (0.2, 4.0)},
    "A":  {"rms_rel": 0.08, "band": (4.0, 40.0)},
    "I":  {"rms_rel": 0.03, "band": (0.2, 20.0), "kappa": 0.6, "duty": 0.3, "interval_sigma": 0.35},
}

PATTERN_ORDER = ["SS", "SW", "I", "A"]


# ==============================================================================
# 2. MODEL FISIKA: LOCKHART-MARTINELLI / CHISHOLM & TAITEL-DUKLER
# ==============================================================================
def reynolds_superfisial(rho: float, j: float, d: float, mu: float) -> float:
    return rho * j * d / mu


def fanning_friction(re_val: float) -> float:
    if re_val < RE_CRIT:
        return 16.0 / re_val
    return 0.046 * (re_val ** -0.2)


def lockhart_martinelli_chisholm(
    jL: float,
    jG: float,
    d: float = D,
    length: float = L,
    rhoL: float = RHO_L,
    rhoG: float = RHO_G,
    muL: float = MU_L,
    muG: float = MU_G,
    c_scale: float = 1.0,
) -> dict:
    """Menghitung penurunan tekanan dua fase menggunakan korelasi Lockhart-Martinelli/Chisholm."""
    reL = reynolds_superfisial(rhoL, jL, d, muL)
    reG = reynolds_superfisial(rhoG, jG, d, muG)
    fL = fanning_friction(reL)
    fG = fanning_friction(reG)

    dpdz_L = 2.0 * fL * rhoL * (jL ** 2) / d
    dpdz_G = 2.0 * fG * rhoG * (jG ** 2) / d

    X2 = dpdz_L / dpdz_G
    X = np.sqrt(X2)

    turb_L = reL >= RE_CRIT
    turb_G = reG >= RE_CRIT
    if turb_L and turb_G:
        C = 20.0
    elif (not turb_L) and turb_G:
        C = 12.0
    elif turb_L and (not turb_G):
        C = 10.0
    else:
        C = 5.0
    C *= c_scale

    phiL2 = 1.0 + C / X + 1.0 / X2
    phiG2 = X2 * phiL2
    dpdz_TP = phiL2 * dpdz_L
    delta_P = dpdz_TP * length

    return {
        "Re_L": reL,
        "Re_G": reG,
        "dpdz_L": dpdz_L,
        "dpdz_G": dpdz_G,
        "X": X,
        "X2": X2,
        "C": C,
        "phiL2": phiL2,
        "phiG2": phiG2,
        "delta_P": delta_P,
    }


def taitel_dukler_geometry(h_tilde: float) -> tuple[float, float, float, float, float]:
    """Luas dan keliling basah tak berdimensi sebagai fungsi h_tilde = h_L / D."""
    x = float(np.clip(2.0 * h_tilde - 1.0, -1.0 + 1e-12, 1.0 - 1e-12))
    ang = np.arccos(x)
    sq = np.sqrt(1.0 - x ** 2)

    A_L = 0.25 * (np.pi - ang + x * sq)
    A_G = 0.25 * (ang - x * sq)
    S_L = np.pi - ang
    S_G = ang
    S_i = sq
    return A_L, A_G, S_L, S_G, S_i


def momentum_residual(
    h_tilde: float,
    jL: float,
    jG: float,
    d: float = D,
    rhoL: float = RHO_L,
    rhoG: float = RHO_G,
    muL: float = MU_L,
    muG: float = MU_G,
) -> float:
    """Residu persamaan keseimbangan momentum aliran berlapis seimbang (Persamaan 5)."""
    A_L, A_G, S_L, S_G, S_i = taitel_dukler_geometry(h_tilde)
    A_tilde = np.pi / 4.0

    uL = jL * A_tilde / A_L
    uG = jG * A_tilde / A_G

    D_L = (4.0 * A_L / S_L) * d
    D_G = (4.0 * A_G / (S_G + S_i)) * d

    reL = rhoL * uL * D_L / muL
    reG = rhoG * uG * D_G / muG
    fL = fanning_friction(reL)
    fG = fanning_friction(reG)

    tau_L = 0.5 * fL * rhoL * (uL ** 2)
    tau_G = 0.5 * fG * rhoG * (uG ** 2)
    tau_i = tau_G  # Asumsi model Taitel-Dukler

    return (
        tau_L * S_L / (A_L * d)
        - tau_G * S_G / (A_G * d)
        - tau_i * S_i / d * (1.0 / A_L + 1.0 / A_G)
    )


def classify_taitel_dukler(
    jL: float,
    jG: float,
    d: float = D,
    rhoL: float = RHO_L,
    rhoG: float = RHO_G,
    muL: float = MU_L,
    muG: float = MU_G,
) -> tuple[str, float, float]:
    """Menentukan pola aliran Taitel-Dukler (SS, SW, I, A, DB), h_tilde, dan residu."""
    h_tilde = brentq(
        lambda h: momentum_residual(h, jL, jG, d, rhoL, rhoG, muL, muG),
        1e-5,
        1.0 - 1e-5,
        xtol=1e-12,
    )
    res_val = abs(momentum_residual(h_tilde, jL, jG, d, rhoL, rhoG, muL, muG))

    A_L, A_G, S_L, _, S_i = taitel_dukler_geometry(h_tilde)
    A_tilde = np.pi / 4.0
    uL_tilde = A_tilde / A_L
    uG_tilde = A_tilde / A_G
    uL = jL * uL_tilde
    uG = jG * uG_tilde
    nuL = muL / rhoL

    # 1) Pemeriksaan kriteria gelembung terdispersi (Persamaan 6)
    reL_sup = reynolds_superfisial(rhoL, jL, d, muL)
    fL_sup = fanning_friction(reL_sup)
    dpdz_L = 2.0 * fL_sup * rhoL * (jL ** 2) / d
    T2 = dpdz_L / ((rhoL - rhoG) * G)
    D_L_tilde = 4.0 * A_L / S_L
    re_L_film = rhoL * uL * (D_L_tilde * d) / muL
    n_exp = 0.2 if re_L_film >= RE_CRIT else 1.0
    db_rhs = (8.0 * A_G / (S_i * (uL_tilde ** 2))) * ((uL_tilde * D_L_tilde) ** (-n_exp))

    # 2) Kriteria Kelvin-Helmholtz (Persamaan 7)
    F = np.sqrt(rhoG / (rhoL - rhoG)) * jG / np.sqrt(d * G)
    kh_lhs = (F ** 2) * (1.0 / ((1.0 - h_tilde) ** 2)) * ((uG_tilde ** 2) * S_i / A_G)

    if kh_lhs >= 1.0:
        if h_tilde >= 0.35:
            if T2 >= db_rhs and re_L_film >= RE_CRIT:
                return "DB", h_tilde, res_val
            return "I", h_tilde, res_val
        return "A", h_tilde, res_val

    # 3) Kriteria gelombang Jeffreys (Persamaan 8)
    s_jeffreys = 0.01
    uG_crit = np.sqrt(4.0 * nuL * (rhoL - rhoG) * G / (s_jeffreys * rhoG * uL))
    if uG >= uG_crit:
        return "SW", h_tilde, res_val
    return "SS", h_tilde, res_val


def gregory_scott_fs(jL: float, jG: float, d: float = D) -> float:
    """Frekuensi slug Gregory-Scott (Persamaan 9)."""
    U = jL + jG
    return 0.0226 * ((jL / (G * d)) * (19.75 / U + U)) ** 1.2


# ==============================================================================
# 3. PEMBANGKIT SINYAL SINTETIS & RANTAI PENGOLAHAN SINYAL
# ==============================================================================
def select_sensor_range(delta_P: float) -> float:
    for r in SENSOR_RANGES_PA:
        if r > 1.8 * delta_P:
            return r
    return SENSOR_RANGES_PA[-1]


def bandpass_noise(n: int, f_lo: float, f_hi: float, rms_rel: float, rng: np.random.Generator) -> np.ndarray:
    pad = int(5.0 * F_CUP)
    w = rng.standard_normal(n + 2 * pad)
    b, a = butter(4, [f_lo / (F_CUP / 2.0), f_hi / (F_CUP / 2.0)], btype="band")
    y = filtfilt(b, a, w)[pad : pad + n]
    return y / (np.std(y) + 1e-15) * rms_rel


def generate_synthetic_signal(
    pattern: str,
    delta_P: float,
    T: float,
    rng: np.random.Generator,
    f_slug: float | None = None,
    apply_realization_jitter: bool = True,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Membangkitkan sinyal tekanan diferensial sintetis x(t) (Persamaan 10)."""
    n = int(round(T * F_CUP))
    cfg = SIGNAL_PARAMS[pattern]

    if pattern in ("SS", "SW", "A"):
        eps = bandpass_noise(n, cfg["band"][0], cfg["band"][1], cfg["rms_rel"], rng)
    elif pattern == "I":
        assert f_slug is not None
        s = np.zeros(n)
        mean_period = 1.0 / f_slug
        cur = rng.uniform(0.0, mean_period)
        sigma_ln = cfg["interval_sigma"]
        mu_ln = np.log(mean_period) - 0.5 * (sigma_ln ** 2)
        pulse_width = cfg["duty"] * mean_period
        while cur < T:
            dt_pulse = rng.lognormal(mu_ln, sigma_ln)
            i0 = int(cur * F_CUP)
            i1 = min(n, int((cur + pulse_width) * F_CUP))
            if i1 > i0:
                s[i0:i1] = 1.0
            cur += dt_pulse
        eps_b = bandpass_noise(n, cfg["band"][0], cfg["band"][1], cfg["rms_rel"], rng)
        eps = cfg["kappa"] * (s - np.mean(s)) + eps_b
    else:
        raise ValueError(f"Pola tidak dikenal: {pattern}")

    if apply_realization_jitter:
        eps = eps * rng.lognormal(0.0, 0.5)

    fs_range = select_sensor_range(delta_P)
    sigma_ns = NOISE_RMS_FS * fs_range
    ns = rng.normal(0.0, sigma_ns, n)

    x_clean_fluct = delta_P * eps
    x_raw = delta_P + x_clean_fluct + ns

    # Kuantisasi ADC 16-bit
    q_step = fs_range / (2 ** ADC_BITS)
    x_quant = np.round(x_raw / q_step) * q_step
    return x_quant, x_clean_fluct, sigma_ns


def process_signal(x_raw: np.ndarray) -> dict:
    """Rantai pengolahan sinyal: Butterworth 50 Hz, statistik, spektrum Welch, dan 6 fitur."""
    b_lp, a_lp = butter(4, 50.0 / (F_CUP / 2.0), btype="low")
    xf = filtfilt(b_lp, a_lp, x_raw)

    mean_x = float(np.mean(xf))
    std_x = float(np.std(xf, ddof=0))
    cv = std_x / mean_x if abs(mean_x) > 1e-15 else 0.0
    sk = float(skew(xf))
    ku = float(kurtosis(xf))

    nperseg = min(4096, len(xf))
    f, P = welch(
        xf - mean_x,
        fs=F_CUP,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
    )

    band_mask = (f >= 0.1) & (f <= 20.0)
    f_band = f[band_mask]
    P_band = P[band_mask]

    idx_pk = int(np.argmax(P_band))
    f_pk = float(f_band[idx_pk])
    peakiness = float(P_band[idx_pk] / (np.mean(P_band) + 1e-30))
    f_cen = float(np.sum(f_band * P_band) / (np.sum(P_band) + 1e-30))

    return {
        "xf": xf,
        "mean": mean_x,
        "std": std_x,
        "CV": cv,
        "skewness": sk,
        "kurtosis": ku,
        "f_cen": f_cen,
        "peakiness": peakiness,
        "f_pk": f_pk,
        "freqs": f,
        "PSD": P,
        "PSD_norm": P / (mean_x ** 2 + 1e-30),
    }


# ==============================================================================
# 4. POHON KEPUTUSAN (SKLEARN ATAU FALLBACK NUMPY MURNI)
# ==============================================================================
class BalancedDecisionTreeFallback:
    """Implementasi CART Gini berbobot seimbang (fallback bila scikit-learn belum terpasang)."""

    def __init__(self, max_depth: int = 4):
        self.max_depth = max_depth
        self.tree_ = None

    def fit(self, X: np.ndarray, y: np.ndarray):
        classes, counts = np.unique(y, return_counts=True)
        n_total = len(y)
        n_classes = len(classes)
        class_w = {c: n_total / (n_classes * cnt) for c, cnt in zip(classes, counts)}
        sample_w = np.array([class_w[yi] for yi in y], dtype=float)
        self.classes_ = classes
        self.tree_ = self._build(X, y, sample_w, depth=0)
        return self

    def _gini(self, y: np.ndarray, w: np.ndarray) -> float:
        tot = np.sum(w)
        if tot <= 0:
            return 0.0
        probs = [np.sum(w[y == c]) / tot for c in self.classes_]
        return 1.0 - sum(p * p for p in probs)

    def _majority(self, y: np.ndarray, w: np.ndarray):
        scores = [np.sum(w[y == c]) for c in self.classes_]
        return self.classes_[int(np.argmax(scores))]

    def _build(self, X: np.ndarray, y: np.ndarray, w: np.ndarray, depth: int):
        if depth >= self.max_depth or len(np.unique(y)) == 1 or len(y) < 2:
            return {"leaf": True, "pred": self._majority(y, w)}

        best_gain = 0.0
        best_feat = None
        best_thr = None
        parent_gini = self._gini(y, w)
        tot_w = np.sum(w)

        for feat in range(X.shape[1]):
            vals = np.unique(X[:, feat])
            if len(vals) <= 1:
                continue
            thrs = 0.5 * (vals[:-1] + vals[1:])
            for thr in thrs:
                left = X[:, feat] <= thr
                right = ~left
                if not np.any(left) or not np.any(right):
                    continue
                wl, wr = np.sum(w[left]), np.sum(w[right])
                g_split = (wl / tot_w) * self._gini(y[left], w[left]) + (wr / tot_w) * self._gini(y[right], w[right])
                gain = parent_gini - g_split
                if gain > best_gain:
                    best_gain = gain
                    best_feat = feat
                    best_thr = float(thr)

        if best_feat is None:
            return {"leaf": True, "pred": self._majority(y, w)}

        left = X[:, best_feat] <= best_thr
        return {
            "leaf": False,
            "feat": best_feat,
            "thr": best_thr,
            "left": self._build(X[left], y[left], w[left], depth + 1),
            "right": self._build(X[~left], y[~left], w[~left], depth + 1),
        }

    def _predict_one(self, row: np.ndarray, node: dict):
        if node["leaf"]:
            return node["pred"]
        if row[node["feat"]] <= node["thr"]:
            return self._predict_one(row, node["left"])
        return self._predict_one(row, node["right"])

    def predict(self, X: np.ndarray) -> np.ndarray:
        return np.array([self._predict_one(row, self.tree_) for row in X])


def make_decision_tree():
    if HAS_SKLEARN:
        return DecisionTreeClassifier(max_depth=4, class_weight="balanced", random_state=42)
    return BalancedDecisionTreeFallback(max_depth=4)


def cross_validate_grouped(X: np.ndarray, y: np.ndarray, groups: np.ndarray, n_splits: int = 6):
    y_pred = np.empty_like(y)
    if HAS_SKLEARN:
        try:
            from sklearn.model_selection import StratifiedGroupKFold
            splitter = list(StratifiedGroupKFold(n_splits=n_splits).split(X, y, groups))
        except Exception:
            splitter = list(GroupKFold(n_splits=n_splits).split(X, y, groups))
    else:
        unique_g = np.unique(groups)
        g_labels = np.array([y[groups == g][0] for g in unique_g])
        order = np.argsort(g_labels, kind="stable")
        ordered_g = unique_g[order]
        folds = [ordered_g[i::n_splits] for i in range(n_splits)]
        splitter = [
            (np.where(~np.isin(groups, f))[0], np.where(np.isin(groups, f))[0])
            for f in folds
        ]
    for train_idx, test_idx in splitter:
        clf = make_decision_tree()
        clf.fit(X[train_idx], y[train_idx])
        y_pred[test_idx] = clf.predict(X[test_idx])
    return y_pred


def cross_validate_random(X: np.ndarray, y: np.ndarray, n_splits: int = 5, seed: int = 42):
    y_pred = np.empty_like(y)
    if HAS_SKLEARN:
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed).split(X, y)
    else:
        rng = np.random.default_rng(seed)
        idx = np.arange(len(y))
        rng.shuffle(idx)
        folds = np.array_split(idx, n_splits)
        splitter = [
            (np.setdiff1d(idx, f), f)
            for f in folds
        ]
    for train_idx, test_idx in splitter:
        clf = make_decision_tree()
        clf.fit(X[train_idx], y[train_idx])
        y_pred[test_idx] = clf.predict(X[test_idx])
    return y_pred


# ==============================================================================
# 5. VERIFIKASI NUMERIK (TABEL III)
# ==============================================================================
def run_verification(cases: list[dict], intermittent_fpk_errors: list[float]) -> dict:
    # 1) Limit satu fase
    res_jG0 = lockhart_martinelli_chisholm(jL=0.4, jG=1e-8)
    res_jL0 = lockhart_martinelli_chisholm(jL=1e-8, jG=3.0)
    err_phiL2 = abs(res_jG0["phiL2"] - 1.0)
    err_phiG2 = abs(res_jL0["phiG2"] - 1.0)

    # 2) Identitas phi_G^2 = X^2 * phi_L^2 dan kemonotonan
    max_id_err = max(abs(c["phiG2"] - c["X2"] * c["phiL2"]) for c in cases)
    max_res = max(c["momentum_residual"] for c in cases)

    dp_mat = np.array([[c["delta_P"] for c in cases if c["jL"] == jL] for jL in JL_VALUES])
    monoton = bool(np.all(np.diff(dp_mat, axis=0) > 0) and np.all(np.diff(dp_mat, axis=1) > 0))

    # 3) Uji sinyal sinus 2 Hz (mean=1000 Pa, amp=100 Pa)
    t = np.arange(int(T_REC * F_CUP)) / F_CUP
    sine_sig = 1000.0 + 100.0 * np.sin(2.0 * np.pi * 2.0 * t)
    sine_res = process_signal(sine_sig)
    sine_mean_err = abs(sine_res["mean"] - 1000.0)
    sine_std_true = 100.0 / np.sqrt(2.0)
    sine_std_err_pct = abs(sine_res["std"] - sine_std_true) / sine_std_true * 100.0

    # 4) Kesetaraan Parseval (variansi vs integral spektrum Welch)
    xf_ac = sine_res["xf"] - sine_res["mean"]
    var_time = float(np.var(xf_ac))
    var_spec = float(np.trapezoid(sine_res["PSD"], sine_res["freqs"]))
    parseval_diff_pct = abs(var_time - var_spec) / var_time * 100.0

    # 5) Galat f_pk vs Gregory-Scott pada kasus intermiten
    fpk_err_mean_pct = float(np.mean(intermittent_fpk_errors) * 100.0)
    fpk_err_med_pct = float(np.median(intermittent_fpk_errors) * 100.0)

    return {
        "err_phiL2": err_phiL2,
        "err_phiG2": err_phiG2,
        "max_id_err": max_id_err,
        "max_res": max_res,
        "monoton": monoton,
        "sine_mean_err": sine_mean_err,
        "sine_fpk": sine_res["f_pk"],
        "sine_std_err_pct": sine_std_err_pct,
        "parseval_diff_pct": parseval_diff_pct,
        "fpk_err_mean_pct": fpk_err_mean_pct,
        "fpk_err_med_pct": fpk_err_med_pct,
    }


# ==============================================================================
# 6. KONVERGENSI & ANALISIS SENSITIVITAS (TABEL VI)
# ==============================================================================
def run_convergence(rng: np.random.Generator) -> list[tuple[int, float, float]]:
    jL_ref, jG_ref = 0.4, 3.0
    dp_ref = lockhart_martinelli_chisholm(jL_ref, jG_ref)["delta_P"]
    fs_ref = gregory_scott_fs(jL_ref, jG_ref)
    durations = [5, 10, 20, 40, 80, 160]
    results = []

    for dur in durations:
        means = []
        fpks = []
        for _ in range(60):
            x_q, _, _ = generate_synthetic_signal("I", dp_ref, dur, rng, f_slug=fs_ref, apply_realization_jitter=True)
            proc = process_signal(x_q)
            means.append(proc["mean"])
            fpks.append(proc["f_pk"])
        std_dp_pct = float(np.std(means) / dp_ref * 100.0)
        std_fpk_hz = float(np.std(fpks))
        results.append((dur, std_dp_pct, std_fpk_hz))
    return results


def run_sensitivity(cases: list[dict]) -> list[dict]:
    jL_ref, jG_ref = 0.4, 3.0
    dp_base = lockhart_martinelli_chisholm(jL_ref, jG_ref)["delta_P"]
    specs = [
        ("C (Chisholm)", "c_scale", False),
        ("mu_L", "muL", True),
        ("D", "d", True),
        ("rho_G", "rhoG", True),
    ]
    base_vals = {"c_scale": 1.0, "muL": MU_L, "d": D, "rhoG": RHO_G}
    rows = []

    for label, key, affects_pattern in specs:
        dp_vals = {}
        pattern_changes = 0
        for tag, factor in [("-20%", 0.8), ("+20%", 1.2)]:
            kw = {key: base_vals[key] * factor}
            dp_vals[tag] = lockhart_martinelli_chisholm(jL_ref, jG_ref, **kw)["delta_P"]
            if affects_pattern:
                for c in cases:
                    pat_new, _, _ = classify_taitel_dukler(c["jL"], c["jG"], **kw)
                    if pat_new != c["pattern"]:
                        pattern_changes += 1
        rows.append(
            {
                "label": label,
                "dp_minus": dp_vals["-20%"],
                "pct_minus": (dp_vals["-20%"] / dp_base - 1.0) * 100.0,
                "dp_plus": dp_vals["+20%"],
                "pct_plus": (dp_vals["+20%"] / dp_base - 1.0) * 100.0,
                "pattern_changes": pattern_changes,
            }
        )
    return rows


# ==============================================================================
# 7. VISUALISASI GRAFIK (GAMBAR 2 - 7)
# ==============================================================================
def plot_all_figures(
    cases: list[dict],
    sample_signals: dict[str, dict],
    conv_results: list[tuple[int, float, float]],
    sens_results: list[dict],
):
    if not HAS_MATPLOTLIB:
        print("\n[Info] Matplotlib belum terpasang. Jalankan `pip install matplotlib` untuk menampilkan grafik.")
        return

    # Gambar 2: Penurunan Tekanan vs jG
    fig2, ax2 = plt.subplots(figsize=(6.4, 4.8))
    markers = ["s", "o", "^", "d"]
    for jL, mk in zip(JL_VALUES, markers):
        sub = [c for c in cases if c["jL"] == jL]
        ax2.loglog([c["jG"] for c in sub], [c["delta_P"] for c in sub], f"-{mk}", label=f"j_L = {jL} m/s")
    ax2.set_xlabel(r"$j_G$ (m/s)")
    ax2.set_ylabel(r"$\Delta P$ ($L = 1$ m) (Pa)")
    ax2.set_title("Gambar 2. Profil Penurunan Tekanan Dua Fase")
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend()
    fig2.tight_layout()

    # Gambar 3: Peta Pola Aliran Taitel-Dukler
    jG_g = np.logspace(np.log10(0.1), np.log10(30.0), 140)
    jL_g = np.logspace(np.log10(0.03), np.log10(1.5), 140)
    pat_map = {"SS": 0, "SW": 1, "I": 2, "A": 3}
    Z = np.zeros((len(jL_g), len(jG_g)))
    for iy, jL_val in enumerate(jL_g):
        for ix, jG_val in enumerate(jG_g):
            p_val, _, _ = classify_taitel_dukler(jL_val, jG_val)
            Z[iy, ix] = pat_map.get(p_val, 2)

    fig3, ax3 = plt.subplots(figsize=(6.4, 4.8))
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    cmap = ListedColormap(["#5B9BD5", "#4DD0E1", "#F5A623", "#5CB85C"])
    ax3.pcolormesh(jG_g, jL_g, Z, cmap=cmap, vmin=-0.5, vmax=3.5, shading="auto")
    ax3.scatter([c["jG"] for c in cases], [c["jL"] for c in cases], c="black", s=22, zorder=5)
    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlabel(r"$j_G$ (m/s)")
    ax3.set_ylabel(r"$j_L$ (m/s)")
    ax3.set_title("Gambar 3. Peta Pola Aliran Taitel-Dukler (D = 25 mm)")
    ax3.legend(
        handles=[
            Patch(facecolor="#5B9BD5", label="SS: Berlapis halus"),
            Patch(facecolor="#4DD0E1", label="SW: Berlapis bergelombang"),
            Patch(facecolor="#F5A623", label="I: Intermiten"),
            Patch(facecolor="#5CB85C", label="A: Annular"),
        ],
        loc="upper right",
    )
    fig3.tight_layout()

    # Gambar 4: Contoh Sinyal Sintetis 20 s
    fig4, axes4 = plt.subplots(4, 1, figsize=(7.0, 7.5), sharex=True)
    n20 = int(20.0 * F_CUP)
    t20 = np.arange(n20) / F_CUP
    titles4 = {
        "SS": "SS (jL = 0,05, jG = 0,5 m/s)",
        "SW": "SW (jL = 0,05, jG = 8,0 m/s)",
        "I":  "I (jL = 0,4, jG = 3,0 m/s)",
        "A":  "A (jL = 0,15, jG = 8,0 m/s)",
    }
    for ax, pat in zip(axes4, PATTERN_ORDER):
        ax.plot(t20, sample_signals[pat]["xf"][:n20], lw=0.9)
        ax.set_ylabel(r"$\Delta P$ (Pa)")
        ax.set_title(titles4[pat], fontsize=10)
        ax.grid(True, alpha=0.25)
    axes4[-1].set_xlabel("t (s)")
    fig4.suptitle("Gambar 4. Contoh Sinyal Tekanan Diferensial Sintetis (20 s)", y=0.99)
    fig4.tight_layout()

    # Gambar 5: PSD Welch Ternormalisasi
    fig5, ax5 = plt.subplots(figsize=(6.4, 4.8))
    for pat in PATTERN_ORDER:
        f = sample_signals[pat]["freqs"][1:]
        P_norm = sample_signals[pat]["PSD_norm"][1:]
        ax5.loglog(f, P_norm, label=pat, lw=1.2)
    ax5.set_xlim(0.04, 100)
    ax5.set_ylim(1e-10, 1)
    ax5.set_xlabel("f (Hz)")
    ax5.set_ylabel("PSD ternormalisasi (1/Hz)")
    ax5.set_title("Gambar 5. Rapat Spektrum Daya Welch Ternormalisasi")
    ax5.grid(True, which="both", alpha=0.25)
    ax5.legend(loc="lower center", ncol=4)
    fig5.tight_layout()

    # Gambar 6: Konvergensi
    fig6, ax6 = plt.subplots(figsize=(6.4, 4.6))
    durs = [r[0] for r in conv_results]
    std_dp = [r[1] for r in conv_results]
    std_fpk = [r[2] for r in conv_results]
    l1 = ax6.loglog(durs, std_dp, "-o", color="#1f77b4", label=r"$\Delta P$")
    ax6.set_xlabel("Durasi rekaman (s)")
    ax6.set_ylabel(r"Simpangan baku $\Delta P$ (%)", color="#1f77b4")
    ax6_r = ax6.twinx()
    l2 = ax6_r.loglog(durs, std_fpk, "--s", color="#d62728", label=r"$f_{pk}$")
    ax6_r.set_ylabel(r"Simpangan baku $f_{pk}$ (Hz)", color="#d62728")
    ax6.set_title("Gambar 6. Konvergensi Terhadap Durasi Rekaman")
    lines = l1 + l2
    ax6.legend(lines, [l.get_label() for l in lines], loc="upper right")
    fig6.tight_layout()

    # Gambar 7: Sensitivitas +-20%
    fig7, ax7 = plt.subplots(figsize=(6.4, 4.2))
    order_idx = [3, 2, 1, 0]  # rho_G, D, mu_L, C dari bawah ke atas
    y_pos = np.arange(len(order_idx))
    h_bar = 0.35
    ax7.barh(y_pos - h_bar / 2, [sens_results[i]["pct_minus"] for i in order_idx], height=h_bar, label="-20%")
    ax7.barh(y_pos + h_bar / 2, [sens_results[i]["pct_plus"] for i in order_idx], height=h_bar, label="+20%")
    ax7.axvline(0, color="black", lw=1.0)
    ax7.set_yticks(y_pos)
    ax7.set_yticklabels([sens_results[i]["label"] for i in order_idx])
    ax7.set_xlabel(r"Perubahan $\Delta P$ (%)")
    ax7.set_title(r"Gambar 7. Sensitivitas $\Delta P$ Kasus Acuan ($\pm 20\%$)")
    ax7.legend(loc="lower right")
    fig7.tight_layout()

    plt.show()


# ==============================================================================
# 8. PROGRAM UTAMA
# ==============================================================================
def main():
    rng = np.random.default_rng(42)

    # --- A. Simulasi 24 Kasus (Tabel IV) ---
    cases = []
    for case_id, jL in enumerate(JL_VALUES):
        for jG in JG_VALUES:
            lm = lockhart_martinelli_chisholm(jL, jG)
            pat, h_tilde, res_val = classify_taitel_dukler(jL, jG)
            fs_val = gregory_scott_fs(jL, jG) if pat == "I" else None
            cases.append(
                {
                    "case_id": len(cases),
                    "jL": jL,
                    "jG": jG,
                    **lm,
                    "pattern": pat,
                    "h_tilde": h_tilde,
                    "momentum_residual": res_val,
                    "f_s": fs_val,
                    "sensor_range": select_sensor_range(lm["delta_P"]),
                }
            )

    print("=== TABEL IV: PENURUNAN TEKANAN (Pa) & POLA ALIRAN (24 KASUS) ===")
    header = "jL \\ jG | " + " | ".join(f"{jG:>10.1f}" for jG in JG_VALUES)
    print(header)
    print("-" * len(header))
    for jL in JL_VALUES:
        row_cells = []
        for c in cases:
            if c["jL"] == jL:
                row_cells.append(f"{c['delta_P']:6.1f}/{c['pattern']:<2}")
        print(f"{jL:6.2f}  | " + " | ".join(f"{cell:>10}" for cell in row_cells))

    # --- B. Pembangkitan 480 Sinyal Sintetis & Ekstraksi Fitur ---
    features = []
    labels = []
    groups = []
    intermittent_fpk_errors = []
    snr_ratios = {p: [] for p in PATTERN_ORDER}

    target_samples = {
        "SS": (0.05, 0.5),
        "SW": (0.05, 8.0),
        "I":  (0.40, 3.0),
        "A":  (0.15, 8.0),
    }
    sample_signals = {}

    for c in cases:
        for real_idx in range(N_REALIZATIONS):
            x_q, x_fluct, sigma_ns = generate_synthetic_signal(
                c["pattern"], c["delta_P"], T_REC, rng, f_slug=c["f_s"], apply_realization_jitter=True
            )
            proc = process_signal(x_q)
            snr_ratios[c["pattern"]].append(float(np.std(x_fluct) / sigma_ns))

            features.append([
                proc["CV"],
                proc["skewness"],
                proc["kurtosis"],
                proc["f_cen"],
                proc["peakiness"],
                proc["f_pk"],
            ])
            labels.append(c["pattern"])
            groups.append(c["case_id"])

            if c["pattern"] == "I" and c["f_s"] is not None:
                intermittent_fpk_errors.append(abs(proc["f_pk"] - c["f_s"]) / c["f_s"])

            if (c["jL"], c["jG"]) == target_samples[c["pattern"]] and real_idx == 0:
                sample_signals[c["pattern"]] = proc

    # Pastikan sinyal contoh Gambar 4/5 tanpa distorsi jitter berlebih bila ingin deterministik
    for pat, (jL_s, jG_s) in target_samples.items():
        c_match = next(c for c in cases if c["jL"] == jL_s and c["jG"] == jG_s)
        x_q, _, _ = generate_synthetic_signal(
            pat, c_match["delta_P"], T_REC, rng, f_slug=c_match["f_s"], apply_realization_jitter=False
        )
        sample_signals[pat] = process_signal(x_q)

    X = np.array(features, dtype=float)
    y = np.array(labels)
    g_arr = np.array(groups)

    # --- C. Verifikasi Numerik (Tabel III) ---
    ver = run_verification(cases, intermittent_fpk_errors)
    print("\n=== TABEL III: RINGKASAN VERIFIKASI NUMERIK ===")
    print(f"phi_L^2 -> 1 (jG -> 0) galat relatif   : {ver['err_phiL2']:.2e}")
    print(f"phi_G^2 -> 1 (jL -> 0) galat relatif   : {ver['err_phiG2']:.2e}")
    print(f"Identitas phi_G^2 = X^2 * phi_L^2      : {ver['max_id_err']:.2e}")
    print(f"Residu keseimbangan momentum (maks.)   : {ver['max_res']:.2e}")
    print(f"Delta P monoton terhadap jG, jL        : {'Ya' if ver['monoton'] else 'Tidak'}")
    print(f"Uji sinus 2 Hz - galat rata-rata       : {ver['sine_mean_err']:.2e} Pa")
    print(f"Uji sinus 2 Hz - f_pk                  : {ver['sine_fpk']:.3f} Hz")
    print(f"Uji sinus 2 Hz - galat simpangan baku  : {ver['sine_std_err_pct']:.4f}%")
    print(f"Selisih Parseval (variansi vs spektrum): {ver['parseval_diff_pct']:.2f}%")
    print(f"Galat f_pk vs Gregory-Scott (rata/med) : {ver['fpk_err_mean_pct']:.1f}% / {ver['fpk_err_med_pct']:.1f}%")

    # --- D. Rasio Fluktuasi terhadap Derau Sensor & Klasifikasi (Tabel V) ---
    print("\n=== RASIO SIMPANGAN BAKU FLUKTUASI / DERAU SENSOR ===")
    for pat in PATTERN_ORDER:
        print(f"  {pat:<2}: {np.mean(snr_ratios[pat]):.2f}")

    y_pred_grp = cross_validate_grouped(X, y, g_arr, n_splits=6)
    y_pred_rnd = cross_validate_random(X, y, n_splits=5)
    acc_grp = np.mean(y_pred_grp == y) * 100.0
    acc_rnd = np.mean(y_pred_rnd == y) * 100.0

    print("\n=== TABEL V: MATRIKS KONFUSI VALIDASI SILANG PER KASUS (480 REKAMAN) ===")
    print(f"Akurasi validasi per kasus (6-fold GroupKFold) : {acc_grp:.1f}% ({np.sum(y_pred_grp == y)}/{len(y)})")
    print(f"Akurasi validasi acak (5-fold pembanding)      : {acc_rnd:.1f}%")
    print("Label \\ Pred | " + " | ".join(f"{p:>4}" for p in PATTERN_ORDER) + " | Recall (%)")
    for p_true in PATTERN_ORDER:
        row_cnt = [int(np.sum((y == p_true) & (y_pred_grp == p_pred))) for p_pred in PATTERN_ORDER]
        rec = row_cnt[PATTERN_ORDER.index(p_true)] / max(1, int(np.sum(y == p_true))) * 100.0
        print(f"    {p_true:<8} | " + " | ".join(f"{n:>4}" for n in row_cnt) + f" | {rec:6.1f}")

    # --- E. Konvergensi & Sensitivitas (Tabel VI) ---
    conv_results = run_convergence(rng)
    print("\n=== KONVERGENSI TERHADAP DURASI REKAMAN (jL=0.4, jG=3.0 m/s) ===")
    for dur, s_dp, s_fpk in conv_results:
        print(f"  T = {dur:3d} s -> std(dP) = {s_dp:.4f}%, std(f_pk) = {s_fpk:.4f} Hz")

    sens_results = run_sensitivity(cases)
    print("\n=== TABEL VI: SENSITIVITAS KASUS ACUAN (+-20%) ===")
    for r in sens_results:
        print(
            f"  {r['label']:<14} | -20%: {r['dp_minus']:6.1f} Pa ({r['pct_minus']:+6.1f}%) "
            f"| +20%: {r['dp_plus']:6.1f} Pa ({r['pct_plus']:+6.1f}%) | Pola berubah: {r['pattern_changes']}/48"
        )

    # --- F. Visualisasi ---
    plot_all_figures(cases, sample_signals, conv_results, sens_results)


if __name__ == "__main__":
    main()
