"""Standalone tie-aware ROC analysis with DeLong inference."""

from math import isfinite

import numpy as np
from scipy import stats


Z975 = float(stats.norm.ppf(0.975))


def _clip01(value):
    return min(1.0, max(0.0, float(value)))


def _clean_float(value):
    number = float(value)
    if not isfinite(number):
        raise ValueError("计算结果不是有限数值")
    return 0.0 if number == 0.0 else number


def _zero_spread(values):
    low = float(np.min(values))
    high = float(np.max(values))
    scale = max(1.0, abs(low), abs(high))
    return high - low <= 64.0 * np.finfo(float).eps * scale


def _parse_truth(value, row_number):
    if isinstance(value, bool):
        raise ValueError(f"行 {row_number} 的 Truth 必须为 0 或 1")
    try:
        number = float(value.strip() if isinstance(value, str) else value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"行 {row_number} 的 Truth 必须为 0 或 1") from None
    if not isfinite(number) or number not in (0.0, 1.0):
        raise ValueError(f"行 {row_number} 的 Truth 必须为 0 或 1")
    return int(number)


def _parse_score(value, row_number, column):
    if isinstance(value, bool) or value is None:
        raise ValueError(f"行 {row_number} 的 {column} 不是有效数值")
    if isinstance(value, str):
        text = value.strip()
        if not text or "_" in text:
            raise ValueError(f"行 {row_number} 的 {column} 不是有效数值")
        value = text
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"行 {row_number} 的 {column} 不是有效数值") from None
    if not isfinite(number):
        raise ValueError(f"行 {row_number} 的 {column} 不是有限数值")
    return float(number)


def _holm(pvalues):
    count = len(pvalues)
    adjusted = [0.0] * count
    running = 0.0
    for rank, index in enumerate(sorted(range(count), key=pvalues.__getitem__)):
        running = max(running, min(1.0, pvalues[index] * (count - rank)))
        adjusted[index] = _clean_float(running)
    return adjusted


def _roc_curve(score_name, scores, truth, positive, negative):
    positive_scores = scores[positive]
    negative_scores = scores[negative]
    n_pos = len(positive_scores)
    n_neg = len(negative_scores)
    sorted_positive = np.sort(positive_scores)
    sorted_negative = np.sort(negative_scores)

    left = np.searchsorted(sorted_negative, positive_scores, side="left")
    right = np.searchsorted(sorted_negative, positive_scores, side="right")
    v10 = (left + 0.5 * (right - left)) / n_neg

    left = np.searchsorted(sorted_positive, negative_scores, side="left")
    right = np.searchsorted(sorted_positive, negative_scores, side="right")
    v01 = (n_pos - right + 0.5 * (right - left)) / n_pos

    auc = _clip01(np.mean(v10))
    variance = None
    lower = None
    upper = None
    if n_pos >= 2 and n_neg >= 2:
        if _zero_spread(v10) and _zero_spread(v01):
            variance = 0.0
        else:
            variance = float(
                np.var(v10, ddof=1) / n_pos
                + np.var(v01, ddof=1) / n_neg
            )
        if variance > 0.0:
            radius = Z975 * np.sqrt(variance)
            lower = _clip01(auc - radius)
            upper = _clip01(auc + radius)

    order = np.argsort(-scores, kind="stable")
    points = [[score_name, 0.0, 0.0, None]]
    true_positive = 0
    false_positive = 0
    best = None
    start = 0
    while start < len(order):
        threshold = float(scores[order[start]])
        end = start + 1
        while end < len(order) and scores[order[end]] == threshold:
            end += 1
        block = truth[order[start:end]]
        block_positive = int(block.sum())
        true_positive += block_positive
        false_positive += len(block) - block_positive
        tpr = true_positive / n_pos
        fpr = false_positive / n_neg
        threshold_out = 0.0 if threshold == 0.0 else threshold
        points.append([score_name, _clean_float(fpr), _clean_float(tpr), threshold_out])

        youden_numerator = true_positive * n_neg - false_positive * n_pos
        specificity_numerator = n_neg - false_positive
        candidate = (
            youden_numerator,
            specificity_numerator,
            threshold_out,
            true_positive,
            false_positive,
        )
        if best is None or candidate[:3] > best[:3]:
            best = candidate
        start = end

    youden_numerator, _, threshold, true_positive, false_positive = best
    tpr = true_positive / n_pos
    fpr = false_positive / n_neg
    return {
        "name": score_name,
        "scores": scores,
        "auc": auc,
        "lower95": lower,
        "upper95": upper,
        "variance": variance,
        "v10": v10,
        "v01": v01,
        "points": points,
        "threshold": threshold,
        "youden": youden_numerator / (n_pos * n_neg),
        "sensitivity": tpr,
        "specificity": 1.0 - fpr,
        "fpr": fpr,
        "tpr": tpr,
        "constant": bool(np.all(scores == scores[0])),
    }


def _paired_delong(curves, n_pos, n_neg):
    header = ["Score1", "Score2", "AUC1", "AUC2", "Difference", "Z", "p", "p_holm"]
    rows = []
    raw_p = []
    computable = n_pos >= 2 and n_neg >= 2
    zero_variance = False

    for first in range(len(curves)):
        for second in range(first + 1, len(curves)):
            left = curves[first]
            right = curves[second]
            difference = _clean_float(left["auc"] - right["auc"])
            statistic = None
            pvalue = None
            if computable:
                delta10 = left["v10"] - right["v10"]
                delta01 = left["v01"] - right["v01"]
                if _zero_spread(delta10) and _zero_spread(delta01):
                    variance = 0.0
                else:
                    variance = float(
                        np.var(delta10, ddof=1) / n_pos
                        + np.var(delta01, ddof=1) / n_neg
                    )
                if variance == 0.0:
                    zero_variance = True
                else:
                    ratio = difference / np.sqrt(variance)
                    if isfinite(ratio):
                        statistic = _clean_float(ratio)
                        pvalue = _clip01(2.0 * stats.norm.sf(abs(ratio)))
            rows.append(
                [
                    left["name"],
                    right["name"],
                    left["auc"],
                    right["auc"],
                    difference,
                    statistic,
                    pvalue,
                    None,
                ]
            )
            raw_p.append(pvalue)

    placeholders = [1.0 if value is None else value for value in raw_p]
    adjusted = _holm(placeholders) if raw_p else []
    for row, value, adjusted_value in zip(rows, raw_p, adjusted):
        row[7] = adjusted_value if value is not None else None
    return [header, *rows], {
        "computable": computable,
        "zero_variance": zero_variance,
    }


def analyze(method, cols, rows):
    if method != "roc":
        raise ValueError("未知方法，仅支持 roc")
    if not isinstance(cols, (list, tuple)) or not 3 <= len(cols) <= 10:
        raise ValueError("roc 需要 ID、Truth 及 1–8 个分数列")
    if any(not isinstance(value, str) for value in cols):
        raise ValueError("列名必须为文本")
    names = [value.strip() for value in cols]
    if any(not name or not name.isprintable() or len(name) > 100 for name in names):
        raise ValueError("列名须为非空可打印文本且不超过 100 字符")
    if len({name.casefold() for name in names}) != len(names):
        raise ValueError("列名不得重复")

    if rows is None or isinstance(rows, (str, bytes)):
        raise ValueError("rows 必须为逐行数据")
    try:
        rows = list(rows)
    except TypeError:
        raise ValueError("rows 必须为逐行数据") from None
    if not rows:
        raise ValueError("rows 不得为空")

    seen = set()
    truth = []
    score_columns = [[] for _ in names[2:]]
    for row_number, row in enumerate(rows, 1):
        if isinstance(row, (str, bytes)) or not hasattr(row, "__len__") or len(row) != len(names):
            raise ValueError(f"行 {row_number} 与列数不符")
        identifier = row[0]
        if not isinstance(identifier, str):
            raise ValueError(f"行 {row_number} 的 ID 必须为文本")
        identifier = identifier.strip()
        if (
            not identifier
            or not identifier.isprintable()
            or len(identifier) > 100
            or identifier in seen
        ):
            raise ValueError(f"行 {row_number} 的 ID 为空、重复或过长")
        seen.add(identifier)
        truth.append(_parse_truth(row[1], row_number))
        for scores, value, column in zip(score_columns, row[2:], names[2:]):
            scores.append(_parse_score(value, row_number, column))

    truth_array = np.asarray(truth, dtype=int)
    positive = truth_array == 1
    negative = truth_array == 0
    n_pos = int(positive.sum())
    n_neg = int(negative.sum())
    if n_pos == 0 or n_neg == 0:
        raise ValueError("Truth 必须同时包含 0 和 1")

    curves = [
        _roc_curve(column, np.asarray(values, dtype=float), truth_array, positive, negative)
        for column, values in zip(names[2:], score_columns)
    ]

    auc_table = [
        [
            "Score",
            "AUC",
            "lower95",
            "upper95",
            "n_pos",
            "n_neg",
            "Threshold",
            "YoudenJ",
        ],
        *[
            [
                curve["name"],
                curve["auc"],
                curve["lower95"],
                curve["upper95"],
                n_pos,
                n_neg,
                curve["threshold"],
                _clean_float(curve["youden"]),
            ]
            for curve in curves
        ],
    ]
    curve_table = [["Score", "FPR", "TPR", "Threshold"]]
    for curve in curves:
        curve_table.extend(curve["points"])
    youden_table = [
        ["Score", "Threshold", "YoudenJ", "Sensitivity", "Specificity", "FPR", "TPR"],
        *[
            [
                curve["name"],
                curve["threshold"],
                _clean_float(curve["youden"]),
                _clean_float(curve["sensitivity"]),
                _clean_float(curve["specificity"]),
                _clean_float(curve["fpr"]),
                _clean_float(curve["tpr"]),
            ]
            for curve in curves
        ],
    ]
    tables = {"AUC": auc_table, "Curves": curve_table, "Youden": youden_table}

    note_parts = [
        "经验 ROC 在同一阈值处合并同分样本，分数 ≥ 阈值判为阳性；"
        "AUC 对阳性与阴性同分按 0.5 计分，等于 Mann–Whitney 概率。",
        "95% CI 采用 DeLong 正态近似并截断至 [0,1]。",
        "Youden 指数 J = TPR − FPR，并列时先取特异度最高者，再取阈值最高者。",
        "Curves 的虚拟起点以空阈值标记，其余阈值按从高到低排列。",
    ]

    if len(curves) >= 2:
        delong_table, details = _paired_delong(curves, n_pos, n_neg)
        tables["DeLong"] = delong_table
        note_parts.append(
            "同一批样本上的配对 DeLong 比较按 Score1 − Score2 计算 AUC 差，"
            "行表为双侧正态检验。p_holm 保留全部预定曲线对；不可检验的配对以 "
            "p = 1 占位参与 Holm 校正，最终对应结果留空。"
        )
        if details["zero_variance"]:
            note_parts.append(
                "存在零方差曲线对，DeLong 差方差为零，Z、p 与 p_holm 均留空；"
                "零方差不代表完全确信。"
            )
    else:
        details = {"computable": n_pos >= 2 and n_neg >= 2}

    if n_pos < 2 or n_neg < 2:
        note_parts.append("任一类不足 2 例时 DeLong 方差不可估计，相应区间或配对检验留空。")
    if any(curve["constant"] for curve in curves):
        note_parts.append("常数分数曲线的 AUC = 0.5，不具判别力，零方差时 DeLong 95% CI 留空。")
    if any(curve["auc"] in (0.0, 1.0) for curve in curves):
        note_parts.append("完全分离曲线的 AUC 为 0 或 1；零方差时 DeLong 95% CI 留空。")
    if any(curve["variance"] == 0.0 for curve in curves):
        note_parts.append("零方差曲线的 DeLong 95% CI 留空，零方差不代表完全确信。")

    return {"method": "roc", "note": "".join(note_parts), "tables": tables}
