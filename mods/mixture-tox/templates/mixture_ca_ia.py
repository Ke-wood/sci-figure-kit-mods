#!/usr/bin/env python
"""混合物毒性：浓度加和（CA）与独立作用（IA）预测，外加 TU 判定。

用法（figkit 环境）：
  {root}/envs/figkit/Scripts/python.exe mixture_ca_ia.py \
      --singles singles.csv --mixtures mixtures.csv --out results [--observed obs.csv]

输入：
  singles.csv    compound, conc, response     ← 同一浓度单位，response 为随浓度下降的剩余响应（0–1）
  mixtures.csv   mixture, compound, fraction  ← 每个混合物的组分比例（每组和为 1）
  obs.csv（可选）mixture, ec50_observed       ← 实测混合物 EC50，用来算 TU 与偏差比

输出：
  results/ec50.csv       各混合物的 CA / IA 预测 EC50（可选：实测值与偏差比）
  results/curves.csv     两个模型的完整预测曲线（effect, concentration）
  results/params.csv     各单组分的 4PL 参数
  results/stats.json     输入哈希、样本量、判读
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd


def four_pl(c, bottom, top, ec50, hill):
    return bottom + (top - bottom) / (1.0 + (c / ec50) ** hill)


def fit_single(conc: np.ndarray, resp: np.ndarray):
    from scipy.optimize import curve_fit

    if (not np.isfinite(conc).all() or not np.isfinite(resp).all()
            or (conc < 0).any() or (resp < 0).any() or (resp > 1).any()
            or len(np.unique(conc)) < 4 or np.ptp(resp) == 0):
        raise ValueError("需要至少四个不同的非负浓度和有限的 0–1 响应")
    p0 = [max(0.0, resp.min()), min(1.0, resp.max()), float(np.median(conc[conc > 0])), 1.0]
    bounds = ([0.0, 0.0, conc[conc > 0].min() / 100, 0.1], [1.0, 1.0, conc.max() * 100, 10.0])
    popt, _ = curve_fit(four_pl, conc, resp, p0=p0, bounds=bounds, maxfev=50000)
    if popt[1] <= popt[0]:
        raise ValueError("response 必须随浓度下降")
    return popt


def ecx(p, effect: float) -> float:
    """单组分达到给定效应所需的浓度（反解 4PL）。"""
    bottom, top, ec50, hill = p
    # Inhibition relative to the fitted unexposed response.
    target = top * (1.0 - effect)
    if not bottom < target < top:
        return float("nan")
    ratio = (top - bottom) / (target - bottom) - 1.0
    if ratio <= 0:
        return float("nan")
    return float(ec50 * ratio ** (1.0 / hill))


def ca_curve(params: dict, fractions: dict, effects: np.ndarray) -> np.ndarray:
    """CA：Σ fi / ECxi(E) = 1/C  →  C(E)。"""
    out = []
    for e in effects:
        inv = 0.0
        for name, fi in fractions.items():
            if fi == 0:
                continue
            c = ecx(params[name], e)
            if not np.isfinite(c) or c <= 0:
                inv = np.nan
                break
            inv += fi / c
        out.append(1.0 / inv if inv and np.isfinite(inv) else np.nan)
    return np.array(out)


def ia_effect(params: dict, fractions: dict, conc: float) -> float:
    """IA：E = 1 - Π(Ri(fi*C) / Ri(0))。"""
    survive = 1.0
    for name, fraction in fractions.items():
        if fraction:
            p = params[name]
            survive *= four_pl(conc * fraction, *p) / p[1]
    return 1.0 - survive


def ia_ec(effect: float, params: dict, fractions: dict) -> float:
    from scipy.optimize import brentq

    lo = 0.0
    hi = max(params[k][2] / f for k, f in fractions.items() if f)
    floor = np.prod([params[k][0] / params[k][1] for k, f in fractions.items() if f])
    if not 0 < effect < 1 - floor:
        return float("nan")
    f = lambda c: ia_effect(params, fractions, c) - effect
    for _ in range(128):
        if f(hi) >= 0:
            return float(brentq(f, lo, hi, xtol=1e-300, maxiter=500))
        hi *= 2
    return float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--singles", required=True)
    ap.add_argument("--mixtures", required=True)
    ap.add_argument("--observed", default=None)
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    singles = pd.read_csv(args.singles)
    mixtures = pd.read_csv(args.mixtures)
    need = {"compound", "conc", "response"}
    if not need.issubset(singles.columns):
        print(f"! singles.csv 需要 {sorted(need)}", file=sys.stderr)
        return 2

    if (singles.empty or singles.compound.isna().any() or mixtures.empty
            or not {"mixture", "compound", "fraction"} <= set(mixtures.columns)
            or mixtures[["mixture","compound","fraction"]].isna().any().any()
            or mixtures.duplicated(["mixture","compound"]).any()):
        raise ValueError("混合物或组分缺失、重复")
    params = {}
    rows = []
    for name, sub in singles.groupby("compound"):
        p = fit_single(sub["conc"].to_numpy(float), sub["response"].to_numpy(float))
        params[name] = p
        rows.append({"compound": name, "bottom": p[0], "top": p[1], "ec50": p[2], "hill": p[3]})
    pd.DataFrame(rows).to_csv(os.path.join(args.out, "params.csv"), index=False)

    effects = np.round(np.arange(0.05, 0.96, 0.05), 2)
    curves, summary = [], []
    observed = {}
    if args.observed:
        obs = pd.read_csv(args.observed)
        if (obs.mixture.duplicated().any() or not np.isfinite(obs.ec50_observed).all()
                or (obs.ec50_observed <= 0).any()):
            raise ValueError("实测 EC50 无效或重复")
        observed = dict(zip(obs["mixture"], obs["ec50_observed"]))

    for mid, sub in mixtures.groupby("mixture"):
        fractions = {r.compound: float(r.fraction) for r in sub.itertuples()}
        if any(not np.isfinite(f) or f < 0 for f in fractions.values()):
            raise ValueError("比例必须非负且有限")
        fractions = {k: f for k, f in fractions.items() if f}
        missing = [c for c in fractions if c not in params]
        if missing:
            print(f"! {mid} 引用了没有单组分数据的化合物：{missing}", file=sys.stderr)
            return 2
        total = sum(fractions.values())
        if abs(total - 1.0) > 1e-8:
            print(f"! {mid} 的比例和是 {total:.3f}，应为 1", file=sys.stderr)
            return 2

        ca = ca_curve(params, fractions, effects)
        ia = np.array([ia_ec(e, params, fractions) for e in effects])
        for e, c_ca, c_ia in zip(effects, ca, ia):
            curves.append({"mixture": mid, "effect": e, "ca_conc": c_ca, "ia_conc": c_ia})

        ca50 = ca_curve(params, fractions, np.array([0.5]))[0]
        ia50 = ia_ec(0.5, params, fractions)
        row = {"mixture": mid, "ca_ec50": ca50, "ia_ec50": ia50}
        if mid in observed:
            obs50 = float(observed[mid])
            row["ec50_observed"] = obs50
            row["mdr_ca"] = obs50 / ca50 if ca50 else None
            row["mdr_ia"] = obs50 / ia50 if ia50 else None
            row["tu_ca"] = sum(f * obs50 / ecx(params[c], 0.5) for c, f in fractions.items())
        summary.append(row)

    pd.DataFrame(summary).to_csv(os.path.join(args.out, "ec50.csv"), index=False)
    pd.DataFrame(curves).to_csv(os.path.join(args.out, "curves.csv"), index=False)

    stats = {
        "singles": os.path.abspath(args.singles),
        "mixtures": os.path.abspath(args.mixtures),
        "effect": "1 - R(c)/R(0), c_i = fraction_i * total_concentration",
        "unreachable": "NA",
        "n_compounds": len(params),
        "n_mixtures": len(summary),
        "input_sha256": hashlib.sha256(
            open(args.singles, "rb").read() + open(args.mixtures, "rb").read()).hexdigest(),
        "reading": {
            "ca_ec50": "浓度加和预测（作用位点相同）",
            "ia_ec50": "独立作用预测（作用模式独立）",
            "mdr_<model>": "实测/预测，偏离 1 需结合不确定性解释",
            "tu_ca": "Σ(fi·C_obs/EC50i)：与 1 的偏差仅供描述",
        },
    }
    with open(os.path.join(args.out, "stats.json"), "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=2)

    print(pd.DataFrame(summary).to_json(orient="records", force_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
