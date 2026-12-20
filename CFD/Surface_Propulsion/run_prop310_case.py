"""Guarded segmented Fluent 2022 R1 runner for PROP310 propulsion cases."""
from __future__ import annotations
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]

import json
import re
import subprocess
import time
from datetime import datetime
from pathlib import Path

FLUENT = Path(os.environ.get("FLUENT_EXE", "fluent"))
BASE_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")

FATAL_RE = re.compile(
    r"([1-9]\d*\s+overset orphan cells|negative cell volume|"
    r"floating point exception|Divergence detected|6DOF angular solver has not converged|"
    r"invalid command|Error:)",
    re.I,
)


def kill_tree(pid: int) -> None:
    subprocess.run(["taskkill", "/F", "/T", "/PID", str(pid)], capture_output=True, text=True)


def check_6dof_safe(dof_path: Path) -> str | None:
    if not dof_path.is_file():
        return None
    for ln in dof_path.read_text(encoding="utf-8", errors="replace").splitlines():
        ln = ln.strip()
        if not ln or ln.startswith("#"):
            continue
        toks = ln.split()
        if len(toks) == 7:
            try:
                vals = [float(x) for x in toks]
            except ValueError:
                continue
            if any(not (-1e6 < v < 1e6) for v in vals):
                return f"non-finite or huge 6DOF value: {ln}"
            cg_z, roll, pitch = vals[3], vals[6], vals[4]
            if cg_z > 3.10:
                return f"forward wall safety gate in {dof_path.name}: t={vals[0]}, CG_Z={cg_z:.3f} m > 3.10 m"
            if abs(roll) > 35.0 or abs(pitch) > 35.0:
                return f"excessive attitude in {dof_path.name}: t={vals[0]}, pitch={pitch:.2f} deg, roll={roll:.2f} deg"
    return None


def stitch_motion(work: Path, seg_count: int, t_start_flow: float) -> None:
    rows = []
    for s in range(1, seg_count + 1):
        p = work / f"seg_{s:02d}_robot_static_stage.6dof"
        if not p.is_file():
            continue
        for ln in p.read_text(encoding="utf-8", errors="replace").splitlines():
            ln = ln.strip()
            if not ln or ln.startswith("#"):
                continue
            toks = ln.split()
            if len(toks) == 7:
                vals = [float(x) for x in toks]
                t_thrust = vals[0] - t_start_flow
                rows.append((t_thrust, vals[1], vals[2], vals[3], vals[4], vals[5], vals[6]))
    out = work / "combined_motion.6dof"
    with out.open("w", encoding="utf-8") as f:
        f.write("# t_thrust_s  CG_X_m  CG_Y_m  CG_Z_m  THETA_X_deg  THETA_Y_deg  THETA_Z_deg\n")
        for r in rows:
            f.write(f"{r[0]:10.4f} {r[1]:13.6e} {r[2]:13.6e} {r[3]:13.6e} {r[4]:11.5f} {r[5]:11.5f} {r[6]:11.5f}\n")


def run_segment(work: Path, jpath: Path, prefix: str, out_cas: str, steps: int) -> dict:
    log_path = work / f"{prefix}.log"
    dof_path = work / f"{prefix}_robot_static_stage.6dof"
    before_trns = {p.name for p in work.glob("fluent-*.trn")}

    t0 = time.time()
    with log_path.open("wb") as log_f:
        proc = subprocess.Popen(
            [str(FLUENT), "3ddp", "-g", "-t8", "-wait", "-i", jpath.name],
            cwd=str(work),
            stdout=log_f,
            stderr=subprocess.STDOUT,
        )
        trigger_reason = None
        active_trn: Path | None = None
        while proc.poll() is None:
            time.sleep(15)
            if active_trn is None:
                new_trns = sorted((p for p in work.glob("fluent-*.trn") if p.name not in before_trns),
                                  key=lambda p: p.stat().st_mtime)
                if new_trns:
                    active_trn = new_trns[-1]
            if active_trn and active_trn.is_file():
                txt = active_trn.read_text(errors="replace")
                m = FATAL_RE.search(txt)
                if m:
                    trigger_reason = f"transcript match '{m.group(1)}' in {active_trn.name}"
                    break
            dof_err = check_6dof_safe(dof_path)
            if dof_err:
                trigger_reason = dof_err
                break

        if trigger_reason:
            kill_tree(proc.pid)
            stop_info = {
                "triggered_at": datetime.now().isoformat(),
                "segment": prefix,
                "reason": trigger_reason,
                "transcript": active_trn.name if active_trn else None,
            }
            (work / "stop_gate_triggered.json").write_text(
                json.dumps(stop_info, indent=2) + "\n", encoding="utf-8"
            )
            raise RuntimeError(f"STOP GATE TRIGGERED: {trigger_reason}")

    rc = proc.returncode
    elapsed = time.time() - t0
    new_trns = sorted((p for p in work.glob("fluent-*.trn") if p.name not in before_trns),
                      key=lambda p: p.stat().st_mtime)
    if len(new_trns) != 1:
        raise RuntimeError(f"{prefix}: expected 1 new transcript, found {[p.name for p in new_trns]}")
    trn = new_trns[0]
    txt = trn.read_text(errors="replace")
    m = FATAL_RE.search(txt)
    if rc != 0 or m:
        raise RuntimeError(f"{prefix}: rc={rc}, fatal={m.group(1) if m else None}")

    flow_matches = re.findall(r"Flow time = ([\d.eE+-]+)s, time step = (\d+)", txt)
    if len(flow_matches) != steps:
        raise RuntimeError(f"{prefix}: completed {len(flow_matches)} steps != {steps}")

    cas_p = work / out_cas
    dat_p = work / out_cas.replace(".cas.h5", ".dat.h5")
    if not cas_p.is_file() or cas_p.stat().st_size == 0 or not dat_p.is_file() or dat_p.stat().st_size == 0:
        raise RuntimeError(f"{prefix}: missing or empty checkpoint {out_cas}")

    dof_err = check_6dof_safe(dof_path)
    if dof_err:
        raise RuntimeError(f"{prefix}: post-check 6DOF failed: {dof_err}")

    return {
        "segment": prefix,
        "steps": steps,
        "elapsed_s": round(elapsed, 2),
        "s_per_step": round(elapsed / steps, 2),
        "transcript": trn.name,
        "checkpoint": out_cas,
        "last_flow_time_s": float(flow_matches[-1][0]),
        "last_time_step": int(flow_matches[-1][1]),
        "orphans": 0,
    }
