"""Shared repository-relative path helpers for UnderwaterRobot archive scripts.

All paths resolve relative to the repository root so scripts do not depend on a single
machine's drive letter or username. External tool paths are read from environment variables.
"""
from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent

CAD_DIR = REPO_ROOT / "CAD"
NEW_ROBOT_DIR = CAD_DIR / "new_robot"
CFD_DIR = REPO_ROOT / "CFD"
STATIC_FLOAT_DIR = CFD_DIR / "Static_Float"
SURFACE_PROP_DIR = CFD_DIR / "Surface_Propulsion"
SUBMERGED_PROP_DIR = CFD_DIR / "Submerged_Propulsion"
VBS_DIR = REPO_ROOT / "Buoyancy_System"
DATA_DIR = REPO_ROOT / "Data"
FIGURES_DIR = REPO_ROOT / "Figures"
VIDEOS_DIR = REPO_ROOT / "Videos"
DOCS_DIR = REPO_ROOT / "Docs"

# External proprietary software paths (set via environment variables when running locally)
FLUENT_EXE = Path(os.environ.get("FLUENT_EXE", "fluent"))
SW_INTEROP_DLL = os.environ.get("SW_INTEROP_DLL", "")
LOCAL_WORK_DIR = Path(os.environ.get("LOCAL_WORK_DIR", REPO_ROOT / "local_work"))
