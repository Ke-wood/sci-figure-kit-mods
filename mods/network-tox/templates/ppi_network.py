#!/usr/bin/env python
"""网络毒理：STRING PPI → 拓扑指标 → hub 基因 → Cytoscape 可读文件。

用法（figkit 环境）：
  {root}/envs/figkit/Scripts/python.exe ppi_network.py \
      --genes targets.txt --species 9606 --score 400 --out results
  {root}/envs/figkit/Scripts/python.exe ppi_network.py \
      --genes targets.txt --edges local_edges.csv --score 0.4 --sensitivity 1 --out results

输入：每行一个基因符号（人用大写，鼠用首字母大写 + 小写其余）
输出（结果契约）：
  results/edges.csv        边表（node1, node2, score）
  results/nodes.csv        每个节点的 degree / betweenness / clustering / 是否 hub
  results/hub_genes.csv    按 degree 排序的 top-N
  results/network.graphml  Cytoscape 可直接打开
  results/intervals.csv    degree 阈值敏感性范围（启用 --sensitivity 时）
  results/stats.json       查询参数、节点/边数、输入哈希
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

import pandas as pd
import requests

API = "https://string-db.org/api"


def read_genes(path: str) -> list[str]:
    out, seen = [], set()
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            g = line.strip().split("\t")[0].split(",")[0].strip()
            if g and not g.startswith("#") and g not in seen:
                seen.add(g)
                out.append(g)
    return out


def fetch_network(genes: list[str], species: int, score: int, timeout: int = 60) -> pd.DataFrame:
    url = f"{API}/tsv/network"
    params = {"identifiers": "\r".join(genes), "species": species,
              "required_score": score, "caller_identity": "sci-figure-kit"}
    resp = requests.post(url, data=params, timeout=timeout)
    resp.raise_for_status()
    text = resp.text.strip()
    if not text:
        return pd.DataFrame()
    from io import StringIO
    return pd.read_csv(StringIO(text), sep="\t")


def normalize_edges(edges: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """统一无向边：校验 0..1 分数、去自环、反向重复取最高。"""
    cols = ["node1", "node2", "score"]
    missing = set(cols) - set(edges.columns)
    if missing:
        raise ValueError("边表缺列: " + ", ".join(sorted(missing)))
    frame = edges[cols].copy()
    if frame.isna().any().any():
        raise ValueError("边表 node1、node2、score 不能为空")
    frame["node1"] = frame["node1"].astype(str).str.strip()
    frame["node2"] = frame["node2"].astype(str).str.strip()
    if frame[["node1", "node2"]].eq("").any().any():
        raise ValueError("边表 node1、node2 不能为空")
    frame["score"] = pd.to_numeric(frame["score"], errors="coerce")
    if frame["score"].isna().any() or not frame["score"].between(0, 1).all():
        raise ValueError("边表 score 必须是 0..1 数值")
    nodes = list(dict.fromkeys(frame["node1"].tolist() + frame["node2"].tolist()))
    frame = frame[frame["node1"] != frame["node2"]].copy()
    pair_low = frame[["node1", "node2"]].min(axis=1)
    pair_high = frame[["node1", "node2"]].max(axis=1)
    frame["node1"], frame["node2"] = pair_low, pair_high
    frame = frame.groupby(["node1", "node2"], as_index=False, sort=True)["score"].max()
    return frame, nodes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", help="每行一个基因符号；在线模式必填，离线模式用于补充孤立节点")
    ap.add_argument("--edges", help="本地边表 CSV（node1,node2,score；score 为 0..1），不联网")
    ap.add_argument("--species", type=int, default=9606)
    ap.add_argument("--score", type=float,
                    help="阈值：在线为 STRING 0..1000（默认 400），离线为 0..1（默认 0.4）")
    ap.add_argument("--sensitivity", nargs="?", const=1.0, type=float,
                    help="输出 intervals.csv；可附更严格阈值，按 1 封顶")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    import networkx as nx

    if args.edges:
        score = 0.4 if args.score is None else args.score
        if not 0 <= score <= 1:
            ap.error("--score 离线模式必须在 0..1")
    else:
        if not args.genes:
            ap.error("在线模式需要 --genes，或改用 --edges 离线模式")
        score = 400 if args.score is None else args.score
        if not 0 <= score <= 1000 or not float(score).is_integer():
            ap.error("--score 在线模式必须是 0..1000 的整数")
        score = int(score)

    genes = read_genes(args.genes) if args.genes else []
    if not args.edges and len(genes) < 2:
        print("! 至少需要 2 个基因", file=sys.stderr)
        return 2

    if args.edges:
        try:
            local_edges = pd.read_csv(args.edges, dtype={"node1": str, "node2": str},
                                      keep_default_na=False)
            edges, edge_nodes = normalize_edges(local_edges)
        except (OSError, ValueError, pd.errors.ParserError) as exc:
            print(f"! {exc}", file=sys.stderr)
            return 2
        current_threshold = float(score)
        edges = edges[edges["score"] >= current_threshold]
    else:
        edges = fetch_network(genes, args.species, score)
        if edges.empty:
            print("! STRING 没有返回任何互作 —— 降低 --score 或确认基因符号与物种", file=sys.stderr)
            return 1
        keep = ["preferredName_A", "preferredName_B", "score"]
        edges = edges[keep].rename(columns={"preferredName_A": "node1",
                                            "preferredName_B": "node2"})
        edges["score"] = pd.to_numeric(edges["score"], errors="coerce")
        edges = edges.dropna(subset=["score"])
        edges, edge_nodes = normalize_edges(edges)
        current_threshold = score / 1000

    if args.sensitivity is not None and not current_threshold <= args.sensitivity <= 1:
        ap.error("--sensitivity 应介于当前阈值和 1 之间")
    input_nodes = list(dict.fromkeys(genes + edge_nodes))
    if not input_nodes:
        print("! 没有可用节点", file=sys.stderr)
        return 1

    graph = nx.Graph()
    for row in edges.itertuples(index=False):
        graph.add_edge(row.node1, row.node2, weight=float(row.score))

    # 未连上的基因也保留为孤立节点，方便看出"打进去但没网"
    graph.add_nodes_from(input_nodes)

    betweenness = nx.betweenness_centrality(graph, weight=None) if graph.number_of_edges() else {}
    clustering = nx.clustering(graph) if graph.number_of_edges() else {}

    nodes = pd.DataFrame([
        {
            "gene": n,
            "degree": int(graph.degree(n)),
            "betweenness": round(float(betweenness.get(n, 0.0)), 6),
            "clustering": round(float(clustering.get(n, 0.0)), 4),
        }
        for n in graph.nodes()
    ]).sort_values(["degree", "betweenness"], ascending=False)

    nodes["is_hub"] = nodes["degree"] >= max(3, nodes["degree"].quantile(0.75))
    hub = nodes[nodes["is_hub"]].head(args.top)

    os.makedirs(args.out, exist_ok=True)
    edges.to_csv(os.path.join(args.out, "edges.csv"), index=False)
    nodes.to_csv(os.path.join(args.out, "nodes.csv"), index=False)
    hub.to_csv(os.path.join(args.out, "hub_genes.csv"), index=False)
    nx.write_graphml(graph, os.path.join(args.out, "network.graphml"))

    if args.sensitivity is not None:
        strict_threshold = args.sensitivity
        strict_graph = nx.Graph()
        for row in edges[edges["score"] >= strict_threshold].itertuples(index=False):
            strict_graph.add_edge(row.node1, row.node2, weight=float(row.score))
        strict_graph.add_nodes_from(graph.nodes)
        interval_text = (f"Degree threshold range {current_threshold:g}-"
                         f"{strict_threshold:g}")
        intervals = pd.DataFrame([
            {
                "label": node,
                "estimate": int(graph.degree(node)),
                "low": int(strict_graph.degree(node)),
                "high": int(graph.degree(node)),
                "interval": interval_text,
            }
            for node in sorted(graph.nodes, key=str)
        ], columns=["label", "estimate", "low", "high", "interval"])
        intervals.to_csv(os.path.join(args.out, "intervals.csv"), index=False)

    stats = {
        "species": args.species,
        "required_score": score,
        "n_input": len(input_nodes) if args.edges else len(genes),
        "n_nodes": graph.number_of_nodes(),
        "n_edges": graph.number_of_edges(),
        "n_isolated": sum(1 for n in graph.nodes() if graph.degree(n) == 0),
        "density": round(nx.density(graph), 5) if graph.number_of_nodes() > 1 else 0,
        "top_hubs": hub["gene"].tolist()[:10],
        "input_sha256": hashlib.sha256("\n".join(genes).encode()).hexdigest(),
    }
    if args.edges:
        stats["genes_sha256"] = stats["input_sha256"]
        with open(args.edges,"rb") as fh:
            stats["input_sha256"] = hashlib.sha256(fh.read()).hexdigest()
        stats["source"] = "local edges"
    stats["sensitivity_threshold"] = args.sensitivity
    with open(os.path.join(args.out, "stats.json"), "w", encoding="utf-8") as fh:
        json.dump(stats, fh, ensure_ascii=False, indent=2)

    print(json.dumps(stats, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
