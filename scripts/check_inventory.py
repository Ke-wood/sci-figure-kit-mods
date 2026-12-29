#!/usr/bin/env python
"""Validate the P2.5 deduplicated Mod capability index."""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path, PurePosixPath

EXPECTED_MODS = 23
EXPECTED_TASKS = 7
DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
COMMIT_RE = re.compile(r"^[0-9a-f]{7,40}$")
EVIDENCE_LEVELS = {
    "historical-run",
    "historical-partial",
    "historical-static",
    "reproducible-check",
}


def _load_json(path: Path, problems: list[str]):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        problems.append(f"缺少文件：{path.as_posix()}")
    except json.JSONDecodeError as exc:
        problems.append(f"非法 JSON {path.as_posix()}：{exc}")
    except OSError as exc:
        problems.append(f"无法读取 {path.as_posix()}：{exc}")
    return None


def _rel_path(root: Path, raw, where: str, problems: list[str], must_exist: bool = True):
    if not isinstance(raw, str) or not raw.strip():
        problems.append(f"{where}: 路径必须是非空字符串")
        return None
    rel = PurePosixPath(raw)
    if rel.is_absolute() or ".." in rel.parts:
        problems.append(f"{where}: 只能使用仓库内相对路径：{raw!r}")
        return None
    target = root.joinpath(*rel.parts)
    if must_exist and not target.exists():
        problems.append(f"{where}: 路径不存在：{raw}")
        return rel
    return rel


def _nonempty(value) -> bool:
    return isinstance(value, str) and bool(value.strip())


def _require_string_list(obj: dict, key: str, where: str, problems: list[str]) -> list[str]:
    value = obj.get(key)
    if not isinstance(value, list) or not value or not all(_nonempty(x) for x in value):
        problems.append(f"{where}.{key}: 必须是非空字符串列表")
        return []
    if len(value) != len(set(value)):
        problems.append(f"{where}.{key}: 存在重复项")
    return value


def _owner_mod(path: str) -> str | None:
    parts = PurePosixPath(path).parts
    if len(parts) >= 3 and parts[0] == "mods":
        return parts[1]
    return None


def validate(root: Path) -> list[str]:
    problems: list[str] = []
    mods_dir = root / "mods"
    index_path = mods_dir / "_capabilities.json"
    catalog_path = mods_dir / "_catalog.json"

    index = _load_json(index_path, problems)
    catalog = _load_json(catalog_path, problems)
    if not isinstance(index, dict) or not isinstance(catalog, dict):
        return problems

    if index.get("schema") != 1:
        problems.append("_capabilities.json: schema 必须为 1")
    if index.get("id") != "p2.5-mod-capabilities":
        problems.append("_capabilities.json: id 与预期不符")
    if index.get("authoritative_repo") != "sci-figure-kit-mods":
        problems.append("_capabilities.json: authoritative_repo 与预期不符")

    policy = index.get("record_policy")
    if not isinstance(policy, dict):
        problems.append("_capabilities.json: 缺 record_policy")
    else:
        for key in ("historical", "current", "no_network"):
            if not _nonempty(policy.get(key)):
                problems.append(f"record_policy.{key}: 必须说明记录口径")

    repo_changes = index.get("repo_changes")
    if not isinstance(repo_changes, dict) or not repo_changes:
        problems.append("_capabilities.json: repo_changes 必须是非空对象")
        repo_changes = {}
    for commit, info in repo_changes.items():
        if not isinstance(commit, str) or not COMMIT_RE.fullmatch(commit):
            problems.append(f"repo_changes: 非法 commit {commit!r}")
        if not isinstance(info, dict):
            problems.append(f"repo_changes.{commit}: 必须是对象")
            continue
        if not DATE_RE.fullmatch(str(info.get("date", ""))):
            problems.append(f"repo_changes.{commit}.date: 必须是 YYYY-MM-DD")
        if not _nonempty(info.get("subject")):
            problems.append(f"repo_changes.{commit}.subject: 不能为空")

    baseline = index.get("baseline_commit")
    if baseline not in repo_changes:
        problems.append("_capabilities.json: baseline_commit 未登记在 repo_changes")
    if not DATE_RE.fullmatch(str(index.get("baseline_date", ""))):
        problems.append("_capabilities.json: baseline_date 必须是 YYYY-MM-DD")

    actual_mods = {
        path.name
        for path in mods_dir.iterdir()
        if path.is_dir() and not path.name.startswith("_")
    }
    if len(actual_mods) != EXPECTED_MODS:
        problems.append(f"实际 authored Mod 数量为 {len(actual_mods)}，预期 {EXPECTED_MODS}")

    tasks = catalog.get("tasks")
    if not isinstance(tasks, list) or len(tasks) != EXPECTED_TASKS:
        problems.append(f"_catalog.json: tasks 必须恰好有 {EXPECTED_TASKS} 组")
        tasks = []
    task_by_mod: dict[str, str] = {}
    task_names: list[str] = []
    for task in tasks:
        if not isinstance(task, dict) or not _nonempty(task.get("name")):
            problems.append("_catalog.json: 存在无名称的任务组")
            continue
        task_names.append(task["name"])
        tools = task.get("tools")
        if not isinstance(tools, dict) or not tools:
            problems.append(f"_catalog.json: 任务组 {task['name']} 无 tools")
            continue
        for mod_id in tools:
            if mod_id in task_by_mod:
                problems.append(f"_catalog.json: {mod_id} 被分入多个任务组")
            task_by_mod[mod_id] = task["name"]
    if len(task_names) != len(set(task_names)):
        problems.append("_catalog.json: 任务组名称重复")
    if set(task_by_mod) != actual_mods:
        problems.append(
            f"_catalog.json 任务组覆盖与目录不一致：{sorted(set(task_by_mod) ^ actual_mods)}"
        )

    catalog_entries = catalog.get("catalog")
    if not isinstance(catalog_entries, list):
        problems.append("_catalog.json: catalog 必须是列表")
        catalog_entries = []
    authored = {
        entry.get("id")
        for entry in catalog_entries
        if isinstance(entry, dict) and entry.get("status") == "authored"
    }
    if authored != actual_mods:
        problems.append(f"_catalog.json authored 集合与目录不一致：{sorted(authored ^ actual_mods)}")

    capabilities = index.get("capabilities")
    if not isinstance(capabilities, list) or not capabilities:
        problems.append("_capabilities.json: capabilities 必须是非空列表")
        capabilities = []
    cap_by_id: dict[str, dict] = {}
    for pos, cap in enumerate(capabilities):
        where = f"capabilities[{pos}]"
        if not isinstance(cap, dict):
            problems.append(f"{where}: 必须是对象")
            continue
        cap_id = cap.get("id")
        if not _nonempty(cap_id):
            problems.append(f"{where}.id: 不能为空")
            continue
        where = f"capabilities.{cap_id}"
        if cap_id in cap_by_id:
            problems.append(f"{where}: capability id 重复")
        cap_by_id[cap_id] = cap
        for key in ("title", "decision", "dedupe_scope"):
            if not _nonempty(cap.get(key)):
                problems.append(f"{where}.{key}: 不能为空")
        members = _require_string_list(cap, "members", where, problems)
        unknown = sorted(set(members) - actual_mods)
        if unknown:
            problems.append(f"{where}.members: 未知 Mod {unknown}")
        default_entry = cap.get("default_entry")
        if default_entry is not None:
            rel = _rel_path(root, default_entry, f"{where}.default_entry", problems)
            if rel is not None and _owner_mod(rel.as_posix()) not in members:
                problems.append(f"{where}.default_entry: 入口不属于任何成员 Mod")
        replacements = cap.get("replacement_entries")
        if not isinstance(replacements, list):
            problems.append(f"{where}.replacement_entries: 必须是列表")
            replacements = []
        for idx, item in enumerate(replacements):
            iw = f"{where}.replacement_entries[{idx}]"
            if not isinstance(item, dict):
                problems.append(f"{iw}: 必须是对象")
                continue
            for key in ("from", "scope"):
                if not _nonempty(item.get(key)):
                    problems.append(f"{iw}.{key}: 不能为空")
            rel = _rel_path(root, item.get("to"), f"{iw}.to", problems)
            if rel is not None and _owner_mod(rel.as_posix()) not in members:
                problems.append(f"{iw}.to: 目标不在该能力组的成员中")

    mods_index = index.get("mods")
    if not isinstance(mods_index, dict):
        problems.append("_capabilities.json: mods 必须是对象")
        mods_index = {}
    if set(mods_index) != actual_mods:
        problems.append(
            f"_capabilities.json mods 与目录不一致：{sorted(set(mods_index) ^ actual_mods)}"
        )

    caps_for_mod: dict[str, set[str]] = {mod_id: set() for mod_id in actual_mods}
    for cap_id, cap in cap_by_id.items():
        for mod_id in cap.get("members") or []:
            if mod_id in caps_for_mod:
                caps_for_mod[mod_id].add(cap_id)

    for mod_id in sorted(actual_mods):
        where = f"mods.{mod_id}"
        item = mods_index.get(mod_id)
        if not isinstance(item, dict):
            problems.append(f"{where}: 缺少索引对象")
            continue

        manifest_rel = _rel_path(
            root, item.get("manifest"), f"{where}.manifest", problems
        )
        docs_rel = _rel_path(root, item.get("docs"), f"{where}.docs", problems)
        if manifest_rel is not None:
            expected = PurePosixPath("mods", mod_id, "mod.json")
            if manifest_rel != expected:
                problems.append(f"{where}.manifest: 应为 {expected.as_posix()}")
            manifest = _load_json(root.joinpath(*manifest_rel.parts), problems)
            if isinstance(manifest, dict) and manifest.get("id") != mod_id:
                problems.append(f"{where}.manifest: id 与目录名不符")
            elif isinstance(manifest, dict):
                for template in manifest.get("templates") or []:
                    template_path = root / "mods" / mod_id / template
                    if not template_path.is_file():
                        problems.append(f"{where}: manifest 模板不存在 {template}")
        if docs_rel is not None:
            expected = PurePosixPath("mods", mod_id, "docs.md")
            if docs_rel != expected:
                problems.append(f"{where}.docs: 应为 {expected.as_posix()}")

        if item.get("task_group") != task_by_mod.get(mod_id):
            problems.append(
                f"{where}.task_group: 应为 {task_by_mod.get(mod_id)!r}"
            )

        mod_caps = _require_string_list(item, "capabilities", where, problems)
        unknown_caps = sorted(set(mod_caps) - set(cap_by_id))
        if unknown_caps:
            problems.append(f"{where}.capabilities: 未知能力 {unknown_caps}")
        if set(mod_caps) != caps_for_mod.get(mod_id, set()):
            problems.append(
                f"{where}.capabilities: 与 capabilities[].members 不一致 "
                f"{sorted(set(mod_caps) ^ caps_for_mod.get(mod_id, set()))}"
            )

        declared_overlap = item.get("overlap_with")
        if not isinstance(declared_overlap, list) or not all(
            isinstance(x, str) for x in declared_overlap
        ):
            problems.append(f"{where}.overlap_with: 必须是字符串列表")
            declared_overlap = []
        if declared_overlap != sorted(set(declared_overlap)):
            problems.append(f"{where}.overlap_with: 必须去重并按字典序排序")
        expected_overlap: set[str] = set()
        for cap_id in caps_for_mod.get(mod_id, set()):
            expected_overlap.update(cap_by_id[cap_id].get("members") or [])
        expected_overlap.discard(mod_id)
        if set(declared_overlap) != expected_overlap:
            problems.append(
                f"{where}.overlap_with: 与共享能力推导结果不一致 "
                f"{sorted(set(declared_overlap) ^ expected_overlap)}"
            )
        if not set(declared_overlap).issubset(actual_mods):
            problems.append(f"{where}.overlap_with: 含未知 Mod")

        if item.get("retained") is not True:
            problems.append(f"{where}.retained: 23 个现有 Mod 均应明确保留")
        if not _nonempty(item.get("retain_reason")):
            problems.append(f"{where}.retain_reason: 不能为空")

        canonical = _rel_path(
            root, item.get("canonical_entry"), f"{where}.canonical_entry", problems
        )
        if canonical is not None and _owner_mod(canonical.as_posix()) != mod_id:
            problems.append(f"{where}.canonical_entry: 必须位于本 Mod 目录")

        replacements = item.get("replacement_entries")
        if not isinstance(replacements, list):
            problems.append(f"{where}.replacement_entries: 必须是列表")
            replacements = []
        for idx, replacement in enumerate(replacements):
            rw = f"{where}.replacement_entries[{idx}]"
            if not isinstance(replacement, dict):
                problems.append(f"{rw}: 必须是对象")
                continue
            if not _nonempty(replacement.get("scope")):
                problems.append(f"{rw}.scope: 不能为空")
            if replacement.get("preserves_original") is not True:
                problems.append(f"{rw}.preserves_original: 必须为 true")
            rel = _rel_path(root, replacement.get("entry"), f"{rw}.entry", problems)
            if rel is None:
                continue
            owner = _owner_mod(rel.as_posix())
            if owner != mod_id and not (caps_for_mod.get(mod_id, set()) & caps_for_mod.get(owner, set())):
                problems.append(f"{rw}.entry: 替代入口与当前 Mod 不共享能力")

        update = item.get("update")
        if not isinstance(update, dict):
            problems.append(f"{where}.update: 必须是对象")
        else:
            commit = update.get("repo_last_change")
            if commit not in repo_changes:
                problems.append(f"{where}.update.repo_last_change: 未在 repo_changes 登记")
            upstream = update.get("upstream_snapshot")
            if not isinstance(upstream, dict):
                problems.append(f"{where}.update.upstream_snapshot: 必须是对象")
            else:
                if not DATE_RE.fullmatch(str(upstream.get("recorded_on", ""))):
                    problems.append(f"{where}.update.upstream_snapshot.recorded_on: 日期非法")
                if upstream.get("historical") is not True:
                    problems.append(f"{where}.update.upstream_snapshot: 必须标 historical=true")
                for key in ("local", "available", "action"):
                    if not _nonempty(upstream.get(key)):
                        problems.append(f"{where}.update.upstream_snapshot.{key}: 不能为空")

        evidence = item.get("runtime_evidence")
        if not isinstance(evidence, list) or not evidence:
            problems.append(f"{where}.runtime_evidence: 至少需要一条证据")
            evidence = []
        historical_seen = False
        for idx, record in enumerate(evidence):
            ew = f"{where}.runtime_evidence[{idx}]"
            if not isinstance(record, dict):
                problems.append(f"{ew}: 必须是对象")
                continue
            is_historical = record.get("historical")
            if not isinstance(is_historical, bool):
                problems.append(f"{ew}.historical: 必须是布尔值")
            historical_seen = historical_seen or is_historical is True
            if record.get("level") not in EVIDENCE_LEVELS:
                problems.append(f"{ew}.level: 未知证据等级 {record.get('level')!r}")
            if not DATE_RE.fullmatch(str(record.get("record_date", ""))):
                problems.append(f"{ew}.record_date: 必须是 YYYY-MM-DD")
            if not _nonempty(record.get("summary")):
                problems.append(f"{ew}.summary: 不能为空")
            _rel_path(root, record.get("source"), f"{ew}.source", problems)
            checks = record.get("reproducible_checks")
            if not isinstance(checks, list):
                problems.append(f"{ew}.reproducible_checks: 必须是列表")
                checks = []
            for check_idx, check in enumerate(checks):
                _rel_path(
                    root,
                    check,
                    f"{ew}.reproducible_checks[{check_idx}]",
                    problems,
                )
            if is_historical is False:
                if record.get("verified") is not True:
                    problems.append(f"{ew}: 非历史证据必须 verified=true")
                if not _nonempty(record.get("command")):
                    problems.append(f"{ew}: 非历史证据必须记录 command")
        if not historical_seen:
            problems.append(f"{where}: 既有评审/文档证据必须显式标为 historical=true")

    historical_records = index.get("historical_records")
    if not isinstance(historical_records, list) or not historical_records:
        problems.append("_capabilities.json: historical_records 必须是非空列表")
        historical_records = []
    seen_history_ids: set[str] = set()
    for idx, record in enumerate(historical_records):
        hw = f"historical_records[{idx}]"
        if not isinstance(record, dict):
            problems.append(f"{hw}: 必须是对象")
            continue
        record_id = record.get("id")
        if not _nonempty(record_id) or record_id in seen_history_ids:
            problems.append(f"{hw}.id: 缺失或重复")
        else:
            seen_history_ids.add(record_id)
        if not DATE_RE.fullmatch(str(record.get("date", ""))):
            problems.append(f"{hw}.date: 必须是 YYYY-MM-DD")
        if record.get("status") != "historical":
            problems.append(f"{hw}.status: 必须明确标为 historical")
        if not _nonempty(record.get("summary")):
            problems.append(f"{hw}.summary: 不能为空")
        _rel_path(root, record.get("record"), f"{hw}.record", problems)
        commit = record.get("commit")
        if commit is not None and (
            not isinstance(commit, str) or not COMMIT_RE.fullmatch(commit)
        ):
            problems.append(f"{hw}.commit: 必须是完整或短 commit，或 null")

    return problems


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Mods 仓库根目录",
    )
    args = parser.parse_args()
    root = args.root.resolve()
    problems = validate(root)
    if problems:
        print(f"FAIL：{len(problems)} 处问题")
        for problem in problems[:80]:
            print(f"  - {problem}")
        return 1
    index = json.loads((root / "mods" / "_capabilities.json").read_text("utf-8"))
    evidence_count = sum(
        len(item["runtime_evidence"]) for item in index["mods"].values()
    )
    current_count = sum(
        1
        for item in index["mods"].values()
        for record in item["runtime_evidence"]
        if record["historical"] is False
    )
    print(
        "OK：23 个 Mod、"
        f"{len(index['capabilities'])} 个去重能力组、"
        f"{evidence_count} 条运行证据（{current_count} 条本次已执行）"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
