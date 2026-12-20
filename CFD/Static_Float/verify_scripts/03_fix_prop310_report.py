"""Back up and fix the v2 static-float vertical force error in REPORT_PROP310_zh.md."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[3]

import shutil
from pathlib import Path

REPORT = Path(_REPO_ROOT / "Docs" / "REPORT_PROP310_zh.md")
BAK_LOCAL = Path(_REPO_ROOT / "local_external" / "REPORT_PROP310_zh.md.bak")

def main():
    BAK_LOCAL.parent.mkdir(parents=True, exist_ok=True)
    if not BAK_LOCAL.exists():
        shutil.copy2(REPORT, BAK_LOCAL)
        print(f"Backed up original report -> {BAK_LOCAL}")

    txt = REPORT.read_text(encoding="utf-8")
    updated = txt.replace("6.4215 N", "6.4191555 N").replace("0.041%", "0.0043%")
    if updated == txt:
        print("Notice: exact strings '6.4215 N' / '0.041%' not found; checking variants...")
        for line in txt.splitlines():
            if "6.42" in line or "0.04" in line or "竖向" in line or "静浮" in line:
                print("  ", line)
    else:
        erratum = (
            "\n\n> **勘误备注（2026-12-19，PROP310_VERIFY 复核）**："
            "原报告引用了第一版（v1）静浮终态竖向流体作用力 `6.4215 N`（相对误差 `0.041%`）。"
            "经核查第二版对称网格原始日志 `v2_sym_hex/fluent-20261218-212958-27936.trn`，"
            "`t = 3.80 s` 时实际竖向流体作用力为 **`6.4191555 N`**，整机重力 `M·g = 6.4188816 N`，"
            "相对误差仅 **`0.0043%`**。旧版备份保存于 `output/gemini/PROP310_VERIFY/REPORT_PROP310_zh.md.bak`。\n"
        )
        if "PROP310_VERIFY 复核" not in updated:
            updated = updated.rstrip() + erratum
        REPORT.write_text(updated, encoding="utf-8")
        print(f"Updated {REPORT} with verified 6.4191555 N (0.0043%) and erratum note.")


if __name__ == "__main__":
    main()
