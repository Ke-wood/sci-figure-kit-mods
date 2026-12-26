#!/usr/bin/env python3
"""用 SHAP 解释一个黑盒模型：全局重要性 + 单样本归因 + 依赖图。

真实 API（shap 0.54.1 实测）：
    explainer = shap.TreeExplainer(model)      # 树模型；其他模型用 shap.Explainer(model, X)
    expl = explainer(X)                        # 返回 Explanation 对象（.values 形状 n×features）
    shap.plots.beeswarm(expl)                  # 蜂群（全局重要性 + 方向）
    shap.plots.bar(expl)                       # 平均 |SHAP|
    shap.plots.waterfall(expl[i])              # 第 i 个样本的归因瀑布
    shap.plots.scatter(expl[:, "feat"])        # 单特征依赖

分类按标签匹配输出维度。多分类必须指定 --class-label。

用法：
    python shap_explain.py --data data.csv --target y --out shap_out
    python shap_explain.py --demo --out shap_out      # 用 sklearn diabetes 演示
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


def load_data(args):
    if args.demo or not args.data:
        from sklearn.datasets import load_diabetes

        d = load_diabetes(as_frame=True)
        X = d.data
        y = d.target
        return X, y, "diabetes(demo, 回归)"
    df = pd.read_csv(args.data)
    if args.target not in df.columns:
        raise SystemExit(f"CSV 里没有目标列 {args.target!r}")
    y = df[args.target]
    X = df.drop(columns=[args.target])
    X = X.select_dtypes(include=[np.number])  # SHAP 只吃数值特征
    return X, y, os.path.basename(args.data)


def build_model(y, requested="auto", seed=0):
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

    # 目标是否近似整数且取值很少 → 当分类
    uniq = np.unique(np.asarray(y))
    if requested == "classification" or (requested == "auto" and (
            not pd.api.types.is_numeric_dtype(y) or
            (len(uniq) <= 10 and np.allclose(uniq, np.round(uniq))))):
        return RandomForestClassifier(n_estimators=200, random_state=seed), "classification"
    return RandomForestRegressor(n_estimators=200, random_state=seed), "regression"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="SHAP 模型解释")
    ap.add_argument("--data", help="CSV 路径；省略或 --demo 则用内置演示数据")
    ap.add_argument("--target", default="y", help="目标列名（默认 y）")
    ap.add_argument("--out", default="shap_out")
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--task", choices=["auto","classification","regression"], default="auto")
    ap.add_argument("--class-label", help="分类标签原值，多分类必填")
    ap.add_argument("--holdout", type=float, default=0., help="留出比例，默认 0 解释训练集")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args(argv)
    if args.data and args.demo:
        ap.error("不能同时使用 --data 与 --demo")
    if not 0 <= args.holdout < 1:
        ap.error("留出比例应在 [0,1) 内")

    import shap

    X, y, tag = load_data(args)
    import sklearn
    from sklearn.model_selection import train_test_split
    if X.empty or y.isna().any() or not np.isfinite(X.to_numpy()).all():
        ap.error("必须提供有限数值特征与完整目标列")
    np.random.seed(args.seed)
    model, task = build_model(y, args.task, args.seed)
    classification = task == "classification"
    if not classification and args.class_label is not None:
        ap.error("回归任务没有类别")
    if classification and (y.nunique() < 2 or (y.nunique() > 2 and args.class_label is None)):
        ap.error("分类至少需要两类，多分类须指定 --class-label")
    train = explain = np.arange(len(X))
    if args.holdout:
        train, explain = train_test_split(train, test_size=args.holdout, random_state=args.seed,
                                         stratify=y if classification else None)
    model.fit(X.iloc[train], y.iloc[train])
    labels = [str(x) for x in model.classes_] if classification else []
    selected = None
    if classification:
        if len(labels) != y.nunique():
            ap.error("训练集未覆盖全部类别")
        selected = args.class_label if args.class_label is not None else labels[1]
        if selected not in labels:
            ap.error(f"类别必须为 {labels} 之一")
    digest = hashlib.sha256(pd.util.hash_pandas_object(
        pd.concat([X,y],axis=1),index=True).values.tobytes()).hexdigest()
    X = X.iloc[explain]
    expl = shap.TreeExplainer(model)(X)
    if classification:
        if expl.values.ndim != 3 or expl.values.shape[2] != len(labels):
            raise ValueError("模型输出类别维度不匹配")
        idx = labels.index(selected)
        expl = expl[:, :, idx]
        prediction = model.predict_proba(X)[:,idx]
    else:
        prediction = model.predict(X)
    reconstructed = np.asarray(expl.base_values).reshape(-1) + expl.values.sum(axis=1)
    np.testing.assert_allclose(reconstructed, prediction, atol=1e-6, rtol=1e-5)
    os.makedirs(args.out, exist_ok=True)
    meta = dict(task=task, requested_task=args.task, classes=labels, class_label=selected,
                scope="holdout" if args.holdout else "training", seed=args.seed,
                requested_holdout=args.holdout, model=type(model).__name__,
                target=args.target if args.data else "diabetes target", features=list(X.columns),
                train_rows=train.tolist(), explained_rows=explain.tolist(), data_sha256=digest,
                shap=shap.__version__, sklearn=sklearn.__version__,
                max_additivity_error=float(np.max(np.abs(prediction-reconstructed))))
    with open(os.path.join(args.out,"stats.json"),"w",encoding="utf8") as f:
        json.dump(meta,f,indent=2,ensure_ascii=False)
    pd.DataFrame(dict(row=explain, prediction=prediction, reconstructed=reconstructed)).to_csv(
        os.path.join(args.out,"shap_predictions.csv"),index=False)

    # 全局重要性表
    imp = pd.DataFrame({
        "feature": list(X.columns),
        "mean_abs_shap": np.abs(expl.values).mean(axis=0),
    }).sort_values("mean_abs_shap", ascending=False)
    imp.to_csv(os.path.join(args.out, "shap_importance.csv"), index=False)

    def save(fn):
        plt.tight_layout()
        with matplotlib.rc_context({"pdf.fonttype":42,"svg.fonttype":"none"}):
            for ext in ("png","pdf","svg"):
                dest = os.path.join(args.out, os.path.splitext(fn)[0]+"."+ext)
                plt.savefig(dest, dpi=300, bbox_inches="tight")
        plt.close("all")

    shap.plots.beeswarm(expl, max_display=15, show=False)
    save("shap_beeswarm.png")

    shap.plots.bar(expl, max_display=15, show=False)
    save("shap_bar.png")

    shap.plots.waterfall(expl[0], max_display=12, show=False)
    save("shap_waterfall.png")

    top_feat = imp.iloc[0]["feature"]
    shap.plots.scatter(expl[:, top_feat], show=False)
    safe_feature = re.sub(r'[^\w.-]', '_', str(top_feat))[:90]
    save(f"shap_dependence_{safe_feature}.png")

    print(f"[{tag}] 任务={task} 样本={len(X)} 特征={X.shape[1]}")
    print("Top-5 特征（平均 |SHAP|）:")
    print(imp.head(5).to_string(index=False))
    print("产物目录:", args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
