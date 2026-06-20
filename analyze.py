#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
HP 3458A zajspektrum elemző
============================
Determinisztikus (TRIG TIMER) és régi (timestamp) CSV formátumhoz egyaránt.

Elemzések:
  - LPSD / Welch ASD  (V/√Hz)
  - Overlapping Allan Deviation (OADEV, numpy-only, IEEE 1139)
  - Integrált RMS zaj sávban
  - Spur analízis (csúcsdetekció, SFDR)
  - Lineáris drift becslés
  - Zaj típus osztályozás (OADEV meredekségből)

Függőségek:
  pip install numpy pandas matplotlib scipy
  pip install lpsd        # opcionális, jobb frekvencia-felbontás
"""

import os
import re
import tkinter as tk
from tkinter import filedialog

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import EngFormatter, NullFormatter
from scipy import signal as sp_signal
from scipy.ndimage import median_filter
from scipy.stats import chi2, linregress, kurtosis

# ─── Konstansok ──────────────────────────────────────────────────────────────

_RANGE_FACTOR   = 1.1    # tartomány ×-szoros megengedett túllépés
_MAD_THRESHOLD  = 100.0  # median ± N×MAD outlier határ
_SPUR_SNR_DB    = 10.0   # minimális spúr SNR [dB]
_LINE_FREQ_HZ   = 50.0   # hálózati frekvencia [Hz]

# ─── lpsd opcionális ─────────────────────────────────────────────────────────

try:
    from lpsd import lpsd, flattop
    USE_LPSD = True
    print("lpsd könyvtár betöltve.")
except ImportError:
    USE_LPSD = False
    print("lpsd nem elérhető → scipy.signal.welch  (pip install lpsd a jobb felbontásért)")


# ─── Fájl tallózó ────────────────────────────────────────────────────────────

def browse_csv() -> list[tuple[str, str]] | None:
    root = tk.Tk()
    root.withdraw()
    root.lift()
    root.attributes('-topmost', True)
    paths = filedialog.askopenfilenames(
        title="CSV fájl(ok) kiválasztása",
        filetypes=[("CSV fájlok", "*.csv"), ("Minden fájl", "*.*")],
    )
    root.destroy()
    if not paths:
        return None
    return [(p, os.path.splitext(os.path.basename(p))[0]) for p in paths]


# ─── Fejléc elemzés ──────────────────────────────────────────────────────────

def parse_header(path: str) -> dict:
    """
    Mindkét formátumot felismeri:
      Új:  # Fs: 45.454545 SPS
      Régi: # INSTRUMENT=3458A RANGE=10V
    """
    meta = {}
    try:
        with open(path, encoding='utf-8') as f:
            for line in f:
                if not line.startswith('#'):
                    break
                content = line.lstrip('# ').strip()
                # Új formátum: "Kulcs: érték"
                if ': ' in content:
                    k, v = content.split(': ', 1)
                    meta[k.strip()] = v.strip()
                else:
                    # Régi formátum: "KULCS=érték" tokenek
                    for token in content.split():
                        if '=' in token:
                            k, v = token.split('=', 1)
                            meta[k.strip()] = v.strip()
    except FileNotFoundError:
        pass
    return meta


def _parse_range(meta: dict) -> float:
    """RANGE vagy Range metaadatból numerikus feszültségtartomány."""
    raw = meta.get('Range', meta.get('RANGE', '1100'))
    m = re.search(r'[\d.]+', raw)
    return float(m.group()) if m else 1100.0


# ─── Adat betöltés ───────────────────────────────────────────────────────────

def load_dataset(path: str) -> tuple[np.ndarray, float, dict]:
    """
    Automatikus formátumfelismerés.
      Új:   sample_index,voltage_V  +  # Fs: XX SPS fejléc
      Régi: timestamp\\tvoltage     (Fs timestamps-ből számolva)

    Visszatér: (voltages_V, fs_Hz, meta_dict)
    """
    meta = parse_header(path)

    fs_raw = meta.get('Fs') or meta.get('Approx_Fs')
    if fs_raw is not None:
        # ── Új formátum ──────────────────────────────────────────────
        try:
            fs = float(fs_raw.split()[0])
        except (ValueError, IndexError):
            raise ValueError(f"Hibás Fs/Approx_Fs fejléc: {fs_raw!r}")

        df = pd.read_csv(path, comment='#')
        if 'voltage_V' not in df.columns:
            raise ValueError(f"Hiányzó 'voltage_V' oszlop: {path}")
        v = pd.to_numeric(df['voltage_V'], errors='coerce').dropna().values

    else:
        # ── Régi formátum (visszafelé kompatibilis) ───────────────────
        df = pd.read_csv(path, sep='\t', header=None, comment='#',
                         names=['time', 'voltage'], encoding='utf-8')
        df['voltage'] = pd.to_numeric(df['voltage'], errors='coerce')
        df['time']    = pd.to_datetime(df['time'], utc=True, errors='coerce')
        df = df.dropna()
        if len(df) < 2:
            raise ValueError("Nincs elegendő érvényes sor a régi formátumban.")
        duration = (df['time'].iloc[-1] - df['time'].iloc[0]).total_seconds()
        if duration <= 0:
            raise ValueError("Nulla vagy negatív időtartam (régi formátum).")
        fs = len(df) / duration
        v  = df['voltage'].values

    return v, fs, meta


# ─── Outlier szűrés ──────────────────────────────────────────────────────────

def remove_outliers(v: np.ndarray, meta: dict) -> tuple[np.ndarray, int]:
    """
    1. Tartomány: |V| ≤ RANGE × 1.1  (fejlécből)
    2. Median ± 100×MAD               (GPIB hibák, indulási szemét)
    """
    before = len(v)
    rng = _parse_range(meta)
    v = v[np.abs(v) <= rng * _RANGE_FACTOR]

    if len(v) >= 4:
        med = np.median(v)
        mad = np.median(np.abs(v - med))
        if mad > 0:
            v = v[np.abs(v - med) <= _MAD_THRESHOLD * mad]

    return v, before - len(v)


# ─── PSD / ASD ───────────────────────────────────────────────────────────────

def compute_asd(v: np.ndarray, fs: float) -> tuple[np.ndarray, np.ndarray, int]:
    """
    LPSD (ha elérhető) vagy Welch ASD.
    Visszatér: (f_Hz, asd_V_per_sqrtHz, n_averages_közelítés)
    """
    if USE_LPSD:
        freq_td = pd.Timedelta(seconds=1.0 / fs)
        idx     = pd.date_range(start='2000-01-01', periods=len(v), freq=freq_td)
        series  = pd.Series(v, index=idx)

        spec = lpsd(
            series,
            sample_rate=fs,
            n_frequencies=1000,
            n_averages=300000,
            window_function=flattop.HFT90D,
            overlap=flattop.olap_dict["HFT90D"],
            detrending_order=1,
        )
        f   = spec.index.values
        asd = spec["asd"].values
        n_avg = 200   # lpsd nem adja vissza direkt, konzervatív becslés

    else:
        nperseg = min(len(v) // 4, 65536)
        f, psd  = sp_signal.welch(
            v, fs,
            nperseg=nperseg,
            window='flattop',
            detrend='linear',
            scaling='density',
        )
        mask  = f > 0
        f     = f[mask]
        asd   = np.sqrt(psd[mask])
        n_avg = max(1, 2 * len(v) // nperseg)   # Welch 50% overlap

    return f, asd, n_avg


# ─── Overlapping Allan Deviation (numpy-only, IEEE 1139) ─────────────────────

def oadev(data: np.ndarray, rate: float, n_taus: int = 150
          ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Overlapping Allan Deviation.
      OADEV²(τ) = 1/(2τ²(N−2m+1)) × Σ(x[i+2m] − 2x[i+m] + x[i])²
    ahol x a fázis-adat (kumulatív összeg × τ₀), τ = m × τ₀.

    Meredekség-értelmezés:
      τ^-0.5 → fehér zaj
      τ^0.0  → flicker zaj
      τ^+0.5 → véletlen séta (drift)
    """
    N    = len(data)
    tau0 = 1.0 / rate

    # Fázis adat: x[0]=0, x[k] = τ₀ × Σ(data[0..k-1])
    phase = np.empty(N + 1)
    phase[0] = 0.0
    np.cumsum(data * tau0, out=phase[1:])

    max_m = N // 3
    if max_m < 1:
        return np.array([]), np.array([]), np.array([])

    m_arr = np.unique(np.round(np.geomspace(1, max_m, n_taus)).astype(int))
    m_arr = m_arr[(m_arr >= 1) & (m_arr <= max_m)]

    tau_out, adev_out, err_out = [], [], []

    for m in m_arr:
        n_terms = N - 2 * m + 1
        if n_terms < 2:
            break
        idx  = np.arange(n_terms)
        vals = phase[idx + 2 * m] - 2.0 * phase[idx + m] + phase[idx]
        oadev2 = np.dot(vals, vals) / (2.0 * (m * tau0) ** 2 * n_terms)
        adev   = np.sqrt(max(oadev2, 0.0))
        tau_out.append(m * tau0)
        adev_out.append(adev)
        err_out.append(adev / np.sqrt(2.0 * max(n_terms - 1, 1)))

    return np.array(tau_out), np.array(adev_out), np.array(err_out)


def classify_noise(tau: np.ndarray, adev: np.ndarray) -> str:
    """OADEV meredekségből zaj típus becslés (rövid τ tartomány)."""
    if len(tau) < 6:
        return "ismeretlen"
    n = max(6, len(tau) // 3)
    slope = linregress(np.log10(tau[:n]), np.log10(adev[:n])).slope
    if slope < -0.75:
        return f"fehér zaj  (τ^{slope:.2f})"
    if slope < -0.25:
        return f"fehér FM   (τ^{slope:.2f})"
    if slope < 0.25:
        return f"flicker    (τ^{slope:.2f})"
    if slope < 0.75:
        return f"véletlen séta (τ^{slope:.2f})"
    return f"drift (τ^{slope:.2f})"


# ─── Integrált RMS ───────────────────────────────────────────────────────────

def integrated_rms(f: np.ndarray, asd: np.ndarray
                   ) -> tuple[np.ndarray, np.ndarray]:
    """
    Integrált RMS zaj f_low-tól Nyquistig.
      int_rms[i] = sqrt( ∫_{f[i]}^{f_nyquist} PSD df )

    Olvasás: "f_low-nál X µV RMS van f_low felett" → sávzaj.
    """
    psd  = asd ** 2
    df   = np.diff(f)
    trap = 0.5 * (psd[:-1] + psd[1:]) * df          # trapézos, hossza N−1

    # Kumulatív összeg jobbról balra: cum[i] = Σ trap[i:]
    from_right = np.cumsum(trap[::-1])[::-1]
    cum = np.concatenate((from_right, [0.0]))         # f[−1]-nél nulla
    return f, np.sqrt(np.maximum(cum, 0.0))


# ─── Spur analízis ───────────────────────────────────────────────────────────

def find_spurs(f: np.ndarray, asd: np.ndarray,
               min_snr_db: float = _SPUR_SNR_DB) -> list[dict]:
    """
    Lokális zajszint feletti csúcsok keresése.
    Visszatér: [{'freq', 'asd', 'snr_db', 'harmonic'}, ...] SNR szerint rendezve.
    """
    if len(f) < 20:
        return []

    win         = max(11, len(asd) // 20) | 1        # páratlan ablak
    noise_floor = median_filter(asd, size=win)
    snr_db      = 20.0 * np.log10(asd / (noise_floor + 1e-30))

    min_dist = max(3, len(f) // 200)
    peaks, _ = sp_signal.find_peaks(snr_db, height=min_snr_db, distance=min_dist)

    result = []
    for pk in peaks:
        ratio = f[pk] / _LINE_FREQ_HZ
        harm  = round(ratio)
        is_h  = abs(ratio - harm) < 0.05 and harm >= 1
        result.append({
            'freq':     f[pk],
            'asd':      asd[pk],
            'snr_db':   snr_db[pk],
            'harmonic': f"{harm}×50 Hz" if is_h else "—",
        })

    return sorted(result, key=lambda x: -x['snr_db'])[:15]


# ─── Lineáris drift ──────────────────────────────────────────────────────────

def estimate_drift(v: np.ndarray, fs: float) -> dict:
    """
    Lineáris trend illesztés.
    Visszatér: rate_uv_h, rate_ppm_h, r2, trend (V tömb), detrended (V tömb)
    """
    t                   = np.arange(len(v)) / fs
    slope, intercept, r, *_ = linregress(t, v)
    mean_v              = float(np.mean(v))
    trend               = slope * t + intercept
    return {
        'rate_uv_h':  slope * 3600.0 * 1e6,
        'rate_ppm_h': (slope / mean_v) * 3600.0 * 1e6 if abs(mean_v) > 1e-12 else 0.0,
        'r2':         r ** 2,
        'trend':      trend,
        'detrended':  v - trend,
    }


# ─── Konzol statisztika ───────────────────────────────────────────────────────

def print_stats(v: np.ndarray, fs: float, meta: dict, label: str,
                spurs: list, drift: dict,
                tau: np.ndarray, adev: np.ndarray) -> None:
    N      = len(v)
    dur    = N / fs
    mean_v = float(np.mean(v))
    std_v  = float(np.std(v))
    kurt   = float(kurtosis(v))

    print(f"\n{'═'*62}")
    print(f"  {label}")
    print(f"{'─'*62}")
    print(f"  Minták:          {N:,}")
    print(f"  Időtartam:       {dur:.1f} s  ({dur / 60:.2f} perc)")
    print(f"  Fs:              {fs:.4f} Hz  (Nyquist: {fs / 2:.3f} Hz)")
    if 'Timer' in meta:
        print(f"  Timer periódus:  {meta['Timer']}")
    print(f"  Frekvencia-felb: {1/dur*1e3:.4f} mHz")

    print(f"\n  Feszültség:")
    print(f"    Átlag:         {mean_v * 1e3:+.6f} mV")
    print(f"    Szórás (RMS):  {std_v * 1e6:.4f} µV")
    print(f"    p-p:           {(v.max() - v.min()) * 1e6:.4f} µV")
    print(f"    Kurtosis:      {kurt:.3f}  "
          f"({'≈ Gauss' if abs(kurt) < 0.5 else 'NEM Gauss – nem fehér?'})")

    print(f"\n  Drift:           {drift['rate_uv_h']:+.4f} µV/h"
          f"  ({drift['rate_ppm_h']:+.3f} ppm/h)  R²={drift['r2']:.5f}")

    if len(tau) > 0:
        idx_1s = int(np.argmin(np.abs(tau - 1.0)))
        if idx_1s < len(adev):
            print(f"  OADEV @ 1 s:     {adev[idx_1s] * 1e6:.4f} µV")
        noise_class = classify_noise(tau, adev)
        print(f"  Zaj típus:       {noise_class}")

    if spurs:
        ef = EngFormatter(unit='Hz', places=3)
        ea = EngFormatter(unit='V/√Hz', places=2)
        print(f"\n  Spúrök (SNR ≥ 10 dB):")
        print(f"    {'Frekvencia':>14}  {'ASD':>14}  {'SNR':>8}  Megjegyzés")
        print(f"    {'─' * 55}")
        for s in spurs[:8]:
            print(f"    {ef(s['freq']):>14}  {ea(s['asd']):>14}"
                  f"  {s['snr_db']:>6.1f} dB  {s['harmonic']}")
    else:
        print(f"\n  Spúrök:          nem találhatók (küszöb: 10 dB SNR)")

    print()


# ─── Rajzolás ────────────────────────────────────────────────────────────────

_COLORS = ['#1565c0', '#c62828', '#2e7d32', '#e65100', '#6a1b9a',
           '#00838f', '#558b2f', '#ad1457']


def plot_all(datasets: list) -> plt.Figure:
    fig = plt.figure(figsize=(18, 11))
    fig.patch.set_facecolor('#f5f5f5')

    gs = gridspec.GridSpec(
        2, 3, figure=fig,
        hspace=0.40, wspace=0.32,
        left=0.07, right=0.97, top=0.93, bottom=0.08,
    )
    ax_asd  = fig.add_subplot(gs[0, :2])   # bal felső 2/3: ASD
    ax_adev = fig.add_subplot(gs[0, 2])    # jobb felső:    OADEV
    ax_ts   = fig.add_subplot(gs[1, :2])   # bal alsó 2/3:  Idősor
    ax_irms = fig.add_subplot(gs[1, 2])    # jobb alsó:     Integrált RMS

    title = "HP 3458A – Zajanalízis  ·  " + "  /  ".join(d['label'] for d in datasets)
    fig.suptitle(title, fontsize=11, fontweight='bold')

    f_lows, f_highs = [], []

    for i, d in enumerate(datasets):
        c   = _COLORS[i % len(_COLORS)]
        f   = d['f']
        asd = d['asd']
        lbl = d['label']
        dur = len(d['v']) / d['fs']

        # ── ASD ──────────────────────────────────────────────────
        ax_asd.plot(f, asd, color=c, linewidth=0.8, label=lbl)

        # PSD bizonytalansági sáv (Welch χ²-közelítés)
        if not USE_LPSD:
            dof = 2 * d['n_avg']
            lo = np.sqrt(dof / chi2.ppf(0.975, dof))
            hi = np.sqrt(dof / chi2.ppf(0.025, dof))
            ax_asd.fill_between(f, asd * lo, asd * hi,
                                color=c, alpha=0.12, linewidth=0)

        # Spúrök jelölése
        for s in d['spurs'][:6]:
            ax_asd.axvline(s['freq'], color=c, alpha=0.35,
                           linewidth=0.6, linestyle=':')

        f_lows.append(max(1.5 / dur, 1e-4))
        f_highs.append(d['fs'] / 2.0)

        # ── OADEV ────────────────────────────────────────────────
        tau, adev, aerr = d['tau'], d['adev'], d['adev_err']
        if len(tau) > 2:
            ax_adev.plot(tau, adev, color=c, linewidth=1.1)
            ax_adev.fill_between(tau,
                                 np.maximum(adev - aerr, 1e-30),
                                 adev + aerr,
                                 color=c, alpha=0.15)

        # ── Referencia meredekségek (egyszer, szürke) ────────────
        if i == 0 and len(tau) > 2:
            tau_ref  = tau[len(tau) // 3]
            adev_ref = float(np.interp(tau_ref, tau, adev))
            for exp, ls, lbl_r in [
                (-0.5, '--', r'$\tau^{-1/2}$ (fehér)'),
                ( 0.0, ':',  r'$\tau^{0}$ (flicker)'),
                ( 0.5, '-.', r'$\tau^{+1/2}$ (RW)'),
            ]:
                ax_adev.plot(tau, adev_ref * (tau / tau_ref) ** exp,
                             color='#9e9e9e', linewidth=0.7,
                             linestyle=ls, label=lbl_r)

        # ── Idősor ───────────────────────────────────────────────
        v    = d['v']
        t_ax = np.arange(len(v)) / d['fs']
        step = max(1, len(v) // 12000)
        v_c  = (v - np.mean(v)) * 1e6          # µV, mean-szubtrahálva
        tr_c = (d['drift']['trend'] - np.mean(d['drift']['trend'])) * 1e6

        ax_ts.plot(t_ax[::step], v_c[::step],
                   color=c, linewidth=0.5, alpha=0.65)
        ax_ts.plot(t_ax, tr_c, color=c, linewidth=1.6,
                   linestyle='--', alpha=0.85,
                   label=f"{d['label']}  drift: "
                         f"{d['drift']['rate_ppm_h']:+.2f} ppm/h")

        # ── Integrált RMS ─────────────────────────────────────────
        ax_irms.plot(d['int_f'], d['int_rms'],
                     color=c, linewidth=1.1, label=lbl)

    # ── Tengely formátumok ────────────────────────────────────────
    _fmt_log(ax_asd)
    ax_asd.set_xlim([min(f_lows), max(f_highs)] if f_lows else None)
    ax_asd.yaxis.set_major_formatter(EngFormatter())
    ax_asd.yaxis.set_minor_formatter(NullFormatter())
    ax_asd.set_xlabel('Frekvencia [Hz]')
    ax_asd.set_ylabel('Zajsűrűség  [V/√Hz]')
    ax_asd.set_title('Amplitude Spectral Density', fontsize=10)
    ax_asd.legend(fontsize=8, loc='upper right')
    ax_asd.grid(True, which='both', ls='--', alpha=0.4)

    _fmt_log(ax_adev)
    ax_adev.yaxis.set_major_formatter(EngFormatter())
    ax_adev.yaxis.set_minor_formatter(NullFormatter())
    ax_adev.set_xlabel('τ  [s]')
    ax_adev.set_ylabel('OADEV  [V]')
    ax_adev.set_title('Overlapping Allan Deviation', fontsize=10)
    ax_adev.legend(fontsize=7)
    ax_adev.grid(True, which='both', ls='--', alpha=0.4)

    ax_ts.set_xlabel('Idő  [s]')
    ax_ts.set_ylabel('ΔFeszültség  [µV]  (mean eltávolítva)')
    ax_ts.set_title('Idősor + lineáris drift', fontsize=10)
    ax_ts.legend(fontsize=8)
    ax_ts.grid(True, ls='--', alpha=0.35)

    ax_irms.set_xscale('log')
    ax_irms.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:g}'))
    ax_irms.xaxis.set_minor_formatter(NullFormatter())
    ax_irms.yaxis.set_major_formatter(EngFormatter())
    ax_irms.yaxis.set_minor_formatter(NullFormatter())
    ax_irms.set_xlabel('Alsó határfrekvencia  [Hz]')
    ax_irms.set_ylabel('Integrált RMS  [V]')
    ax_irms.set_title('Integrált RMS  (→ Nyquist)', fontsize=10)
    if len(datasets) > 1:
        ax_irms.legend(fontsize=8)
    ax_irms.grid(True, which='both', ls='--', alpha=0.4)

    return fig


def _fmt_log(ax):
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda x, _: f'{x:g}'))
    ax.xaxis.set_minor_formatter(NullFormatter())


# ─── Főprogram ───────────────────────────────────────────────────────────────

def main() -> None:
    selected = browse_csv()
    if not selected:
        print("Nincs kiválasztott fájl.")
        return

    datasets = []

    for path, label in selected:
        print(f"\nBetöltés: {label}")

        try:
            v_raw, fs, meta = load_dataset(path)
        except Exception as e:
            print(f"  HIBA betöltés: {e}")
            continue

        v, n_rm = remove_outliers(v_raw, meta)
        if n_rm:
            print(f"  Outlier eltávolítva: {n_rm}")

        if len(v) < 64:
            print(f"  HIBA: túl kevés minta ({len(v)}) az elemzéshez.")
            continue

        print(f"  {len(v):,} minta  |  Fs = {fs:.4f} Hz  |  {len(v)/fs:.1f} s")

        # Analízisek
        f, asd, n_avg         = compute_asd(v, fs)
        tau, adev, aerr       = oadev(v, fs, n_taus=150)
        int_f, int_rms        = integrated_rms(f, asd)
        spurs                 = find_spurs(f, asd)
        drift                 = estimate_drift(v, fs)

        # Label kiegészítés fejlécből
        parts = []
        for k_new, k_old in [('NPLC', 'NPLC'), ('Range', 'RANGE'), ('AZERO', 'AZERO')]:
            val = meta.get(k_new, meta.get(k_old))
            if val:
                parts.append(f"{k_old}={val}")
        if parts:
            label += f"  [{', '.join(parts)}]"

        d = dict(label=label, v=v, fs=fs, meta=meta,
                 f=f, asd=asd, n_avg=n_avg,
                 tau=tau, adev=adev, adev_err=aerr,
                 int_f=int_f, int_rms=int_rms,
                 drift=drift, spurs=spurs)
        datasets.append(d)

        print_stats(v, fs, meta, label, spurs, drift, tau, adev)

    if not datasets:
        print("Nincs feldolgozható adat.")
        return

    fig = plot_all(datasets)

    out_dir = os.path.dirname(selected[0][0])
    out_png = os.path.join(out_dir, "noise_analysis.png")
    fig.savefig(out_png, dpi=150, facecolor=fig.get_facecolor())
    print(f"Grafikon mentve: {out_png}")

    plt.show()


if __name__ == "__main__":
    main()
