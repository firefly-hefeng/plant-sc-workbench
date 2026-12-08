"""Shared eligibility checks for a Harmony representation."""
UNKNOWN_METADATA = {"", "unspecified", "unknown", "na", "n/a", "nan", "none", "<na>"}


def _known(pair):
    return all(str(value).strip().lower() not in UNKNOWN_METADATA for value in pair)


def harmony_design_issue(batch_conditions):
    pairs = list(batch_conditions)
    if not pairs or not all(map(_known, pairs)):
        return "批次或处理条件未完整登记"
    batches = {batch for batch, _ in pairs}
    conditions = {condition for _, condition in pairs}
    if len(batches) < 2:
        return "需要至少两个批次"
    if len(set(pairs)) != len(batches) * len(conditions):
        return "各批次没有覆盖全部登记处理条件"
    return None


def graph_preflight_issue(spec):
    """Check a graph built in this job. An existing external graph has its own slot validation."""
    if spec["action"] not in ("analysis", "from_qc"):
        return None
    params = spec["params"]
    if params.get("graph_representation") != "X_pca_harmony":
        return None
    if params.get("integration") != "harmony":
        reason = "未启用 Harmony"
    else:
        # A from_qc job reads the design from its checkpoint at run time.
        libraries = spec["libraries"]
        if not libraries:
            return None
        pairs = [(str(lib.get("batch") or "unspecified"), str(lib.get("condition") or "unspecified"))
                 for lib in libraries]
        complete = [pair for pair in pairs if _known(pair)]
        if not complete:
            reason = "批次或处理条件未完整登记"
        else:
            batches_by_condition = {}
            for batch, condition in complete:
                batches_by_condition.setdefault(condition, set()).add(batch)
            # Filtering can remove a problematic library, but cannot add a missing overlap.
            if any(len(batches) >= 2 for batches in batches_by_condition.values()):
                return None
            reason = harmony_design_issue(complete)
    if reason:
        return f"无法请求 Harmony 建图：{reason}。请核对样本设计，或选择自动表示或原始 PCA。"
    return None
