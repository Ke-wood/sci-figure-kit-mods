#!/usr/bin/env python
"""mods 仓库检查：清单合法、必填字段齐全、docs 存在、无本机路径。"""
from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODS = os.path.join(ROOT, "mods")

TEXT_EXT = {".md", ".json", ".py", ".R", ".sh"}
FORBIDDEN = [
    re.compile(r"[A-Za-z]:[\\/]+Users[\\/]+[A-Za-z0-9_.-]+"),
    re.compile(r"/home/[A-Za-z0-9_.-]+/"),
]
REQUIRED = ("id", "type", "env", "purpose", "summary", "routes", "source")
TYPES = {"pypkg", "pysrc", "rpkg", "rgh", "mplstyle", "rstyle", "snippets"}
PURPOSES = {"plot", "analysis", "both"}

# 盘符绝对路径，如 D:/app/R/library —— 清单里出现就说明写死了作者的机器。
# 只匹配「单字母 + 冒号 + 斜杠」，不会误伤 https://。
DRIVE_PATH = re.compile(r"(?<![A-Za-z0-9])[A-Za-z]:[\\/]")


def _walk_strings(obj, path="$"):
    """递归遍历 JSON 里的所有字符串值。"""
    if isinstance(obj, str):
        yield path, obj
    elif isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk_strings(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_strings(v, f"{path}[{i}]")


def main() -> int:
    problems: list[str] = []
    ids: list[str] = []

    for name in sorted(os.listdir(MODS)):
        d = os.path.join(MODS, name)
        if not os.path.isdir(d) or name.startswith("_"):
            continue
        mj = os.path.join(d, "mod.json")
        if not os.path.isfile(mj):
            problems.append(f"mods/{name}/ 缺 mod.json")
            continue
        try:
            mod = json.load(open(mj, encoding="utf-8"))
        except Exception as exc:
            problems.append(f"mods/{name}/mod.json 非法 JSON：{exc}")
            continue
        if mod.get("id") != name:
            problems.append(f"{name}: id 与目录名不符")
        ext = os.path.join(d, "extensions.json")
        if os.path.isfile(ext):
            try:
                with open(ext,encoding="utf-8-sig") as fh:
                    spec = json.load(fh)
                if spec["schema"]!="sci-figure/extensions/1" or not spec["version"]:
                    raise ValueError("unsupported extension schema or version")
                keys = set()
                for e in spec["entries"]:
                    if e["kind"] not in ("analysis","graph") or not e["label"] or e["id"] in keys:
                        raise ValueError("invalid or duplicate contribution")
                    keys.add(e["id"])
                if not keys:
                    raise ValueError("empty contributions")
            except (ValueError,KeyError,TypeError,OSError) as exc:
                problems.append(f"{name}: extensions.json {exc}")
        ids.append(mod.get("id", name))
        for key in REQUIRED:
            if key not in mod:
                problems.append(f"{name}: 缺字段 {key}")
        if mod.get("type") not in TYPES:
            problems.append(f"{name}: type={mod.get('type')!r} 不在闭集内")
        if mod.get("purpose") not in PURPOSES:
            problems.append(f"{name}: purpose={mod.get('purpose')!r} 必须是 plot/analysis/both")
        if not os.path.isfile(os.path.join(d, "docs.md")):
            problems.append(f"{name}: 缺 docs.md")
        for route in mod.get("routes") or []:
            if not isinstance(route, dict) or not route.get("intent"):
                problems.append(f"{name}: routes 里有缺 intent 的条目")
        # 清单必须与机器无关：任何盘符路径都会让别人的机器装到错误位置
        for where, val in _walk_strings(mod):
            m = DRIVE_PATH.search(val)
            if m:
                problems.append(f"{name}: {where} 含本机绝对路径 {val[:60]!r}")

    with open(os.path.join(MODS, "_catalog.json"), encoding="utf-8") as fh:
        catalog = json.load(fh)
        entries = catalog["catalog"]
    tasks = catalog["tasks"]
    mapped = [mid for task in tasks for mid in task["tools"]]
    if sorted(mapped) != sorted(ids) or len(set(t["name"] for t in tasks)) != len(tasks):
        problems.append("任务分组必须唯一并覆盖每个 Mod 一次")
    for item in catalog["recommendations"]:
        if not re.fullmatch(r"[\w.-]+/[\w.-]+", item["repo"]) or not item["summary"]:
            problems.append("项目推荐缺少仓库或说明")
    for mid in ids:
        with open(os.path.join(MODS, mid, "mod.json"), encoding="utf8") as fh:
            for name in json.load(fh).get("templates", []):
                if not os.path.isfile(os.path.join(MODS, mid, name)):
                    problems.append(f"{mid} 缺少模板 {name}")
    registered = {e["id"] for e in entries if e["status"] == "authored"}
    for e in entries:
        if e["id"] not in ids:
            continue
        with open(os.path.join(MODS, e["id"], "mod.json"), encoding="utf-8") as fh:
            manifest = json.load(fh)
        for field in ("source", "license", "summary", "discovery"):
            if e.get(field) != manifest.get(field):
                problems.append(f"{e['id']}: {field} 与目录不符")
    if registered != set(ids):
        problems.append(f"目录与清单不一致 {sorted(registered ^ set(ids))}")
    if len({e["id"] for e in entries}) != len(entries) or any(
            e["status"] not in ("authored", "candidate") for e in entries):
        problems.append("重复 ID 或未知目录状态")

    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [x for x in dirnames if x not in {"__pycache__", ".git"}]
        for fn in filenames:
            if os.path.splitext(fn)[1].lower() not in TEXT_EXT:
                continue
            p = os.path.join(dirpath, fn)
            rel = os.path.relpath(p, ROOT)
            text = open(p, encoding="utf-8", errors="replace").read()
            for pat in FORBIDDEN:
                for m in pat.finditer(text):
                    line = text[: m.start()].count("\n") + 1
                    problems.append(f"{rel}:{line} 含本机路径 {m.group(0)!r}")

    if problems:
        print(f"FAIL：{len(problems)} 处问题")
        for p in problems[:40]:
            print("  - " + p)
        return 1
    print(f"OK：{len(ids)} 个 mod 清单合法（{', '.join(ids[:6])}…）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
