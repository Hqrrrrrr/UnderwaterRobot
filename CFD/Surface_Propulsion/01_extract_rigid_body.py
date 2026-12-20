"""Extract exact emptied-state (L=0) rigid-body mass, CG, inertia tensor, and thruster geometry."""
import os
from pathlib import Path as _Path
_REPO_ROOT = _Path(__file__).resolve().parents[2]
import json
import subprocess
from pathlib import Path
import numpy as np

OUT_DIR = Path(_REPO_ROOT / "CFD" / "Surface_Propulsion")
FLOAT310_DIR = Path(_REPO_ROOT / "Data" / "CAD_Mass_Ballast")

PS_QUERY = r"""
$ErrorActionPreference = 'Stop'
$interop = '${SW_INTEROP_DLL}'
[Reflection.Assembly]::LoadFrom($interop) | Out-Null
Add-Type -ReferencedAssemblies @($interop) -TypeDefinition @'
using System;
using System.Globalization;
using System.Runtime.InteropServices;
using SolidWorks.Interop.sldworks;
public static class SwInertiaExtractor {
    [DllImport("ole32.dll", CharSet=CharSet.Unicode)]
    private static extern int CLSIDFromProgID(string name, out Guid id);
    [DllImport("oleaut32.dll")]
    private static extern int GetActiveObject(ref Guid id, IntPtr reserved, [MarshalAs(UnmanagedType.IUnknown)] out object app);
    public static void Run() {
        Guid id;
        Marshal.ThrowExceptionForHR(CLSIDFromProgID("SldWorks.Application", out id));
        object val;
        Marshal.ThrowExceptionForHR(GetActiveObject(ref id, IntPtr.Zero, out val));
        var app = (ISldWorks)val;
        var doc = (IModelDoc2)app.ActiveDoc;
        if (doc == null) throw new InvalidOperationException("No active SolidWorks document");
        var mp = (IMassProperty2)doc.Extension.CreateMassProperty2();
        mp.UseSystemUnits = true;
        mp.IncludeHiddenBodiesOrComponents = true;
        mp.Recalculate();
        var com = (double[])mp.CenterOfMass;
        var moi = (double[])mp.GetMomentOfInertia(0); // about CG
        Console.WriteLine(string.Format(CultureInfo.InvariantCulture,
            "ASM|{0:R}|{1:R}|{2:R}|{3:R}|{4:R}|{5:R}|{6:R}|{7:R}|{8:R}|{9:R}",
            mp.Mass, com[0], com[1], com[2], moi[0], moi[4], moi[8], moi[1], moi[2], moi[5]));
        var asm = (IAssemblyDoc)doc;
        foreach (object o in (object[])asm.GetComponents(true)) {
            var c = (IComponent2)o;
            string n = c.Name2;
            if (n.Contains("推杆") || n.Contains("T6x2_hex_brass_nut")) {
                var cdoc = (IModelDoc2)c.GetModelDoc2();
                var cmp = (IMassProperty2)cdoc.Extension.CreateMassProperty2();
                cmp.UseSystemUnits = true;
                cmp.Recalculate();
                var lcom = (double[])cmp.CenterOfMass;
                var lmoi = (double[])cmp.GetMomentOfInertia(0);
                var ad = (double[])c.Transform2.ArrayData;
                double wx = ad[0]*lcom[0] + ad[3]*lcom[1] + ad[6]*lcom[2] + ad[9];
                double wy = ad[1]*lcom[0] + ad[4]*lcom[1] + ad[7]*lcom[2] + ad[10];
                double wz = ad[2]*lcom[0] + ad[5]*lcom[1] + ad[8]*lcom[2] + ad[11];
                Console.WriteLine(string.Format(CultureInfo.InvariantCulture,
                    "PART|{0}|{1:R}|{2:R}|{3:R}|{4:R}|{5:R}|{6:R}|{7:R}|{8:R}|{9:R}|{10:R}",
                    n, cmp.Mass, wx, wy, wz, lmoi[0], lmoi[4], lmoi[8], lmoi[1], lmoi[2], lmoi[5]));
            }
        }
    }
}
'@
[SwInertiaExtractor]::Run()
"""


def shift_moi_tensor(I_cg, m, dr):
    """Parallel-axis theorem: I_new = I_cg + m * (||dr||^2 * I3 - dr outer dr) (for shifting CG -> point, or removing/adding)."""
    r2 = float(np.dot(dr, dr))
    return I_cg + m * (r2 * np.eye(3) - np.outer(dr, dr))


def analyze_thruster(bin_path):
    tris = np.fromfile(bin_path, dtype=np.float64).reshape(-1, 3, 3)
    pts = tris.reshape(-1, 3)
    x_min, y_min, z_min = pts.min(axis=0)
    x_max, y_max, z_max = pts.max(axis=0)
    # Estimate shroud centerline from mid-z ring or bounding box
    # Note: shroud is symmetric around its axis; find center of points in the aft shroud region
    z_mid = 0.5 * (z_min + z_max)
    aft_pts = pts[(pts[:, 2] >= z_min + 2.0) & (pts[:, 2] <= z_min + 28.0)]
    cx = 0.5 * (aft_pts[:, 0].min() + aft_pts[:, 0].max())
    cy = 0.5 * (aft_pts[:, 1].min() + aft_pts[:, 1].max())
    # Estimate inner shroud radius and hub radius in the propeller/duct region
    r = np.hypot(aft_pts[:, 0] - cx, aft_pts[:, 1] - cy)
    # Shroud outer wall is around max r; inner wall is around 12-16 mm
    r_outer = float(np.percentile(r, 99))
    # Check points in [z_min+5, z_min+25] with r between 6 and r_outer-1.5
    inner_ring = r[(r > 5.0) & (r < r_outer - 1.5)]
    r_inner = float(np.median(inner_ring)) if len(inner_ring) else float(r_outer - 2.0)
    return {
        "bbox_mm": [float(x_min), float(y_min), float(z_min), float(x_max), float(y_max), float(z_max)],
        "centerline_xy_mm": [float(cx), float(cy)],
        "z_aft_mm": float(z_min),
        "z_fwd_mm": float(z_max),
        "r_outer_mm": round(r_outer, 2),
        "r_inner_est_mm": round(r_inner, 2),
    }


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["powershell", "-NoProfile", "-Command", PS_QUERY],
        capture_output=True, text=True, check=True, encoding="utf-8"
    )
    asm_data = None
    parts = []
    for line in res.stdout.splitlines():
        toks = line.strip().split("|")
        if toks[0] == "ASM":
            vals = [float(x) for x in toks[1:]]
            asm_data = {
                "mass_kg": vals[0],
                "cg_m": np.array(vals[1:4]),
                "I_cg": np.array([
                    [vals[4], vals[7], vals[8]],
                    [vals[7], vals[5], vals[9]],
                    [vals[8], vals[9], vals[6]],
                ]),
            }
        elif toks[0] == "PART":
            vals = [float(x) for x in toks[2:]]
            parts.append({
                "name": toks[1],
                "mass_kg": vals[0],
                "cg_m": np.array(vals[1:4]),
                # Note: plunger & nut are axis-aligned (no rotation) in assembly, or small enough that local I ~ world I
                "I_local": np.array([
                    [vals[4], vals[7], vals[8]],
                    [vals[7], vals[5], vals[9]],
                    [vals[8], vals[9], vals[6]],
                ]),
            })

    assert asm_data is not None and len(parts) == 2, f"Unexpected SW output: {res.stdout}"
    M = asm_data["mass_kg"]
    G_cad = asm_data["cg_m"]
    shift_m = np.array([0.0, 0.0, 0.0388])  # +38.8 mm to emptied state L=0

    # Compute new CG
    G_empty = G_cad + sum(p["mass_kg"] * shift_m for p in parts) / M

    # Verify against FLOAT310/result.json
    float310 = json.loads((FLOAT310_DIR / "result.json").read_text(encoding="utf-8"))
    G_float310_m = np.array(float310["G"]) / 1000.0
    cg_diff_mm = np.linalg.norm(G_empty - G_float310_m) * 1000.0

    # Compute exact inertia tensor about G_empty:
    # 1) Express CAD total inertia about G_empty
    I_total_about_Gempty = shift_moi_tensor(asm_data["I_cg"], M, G_cad - G_empty)
    # 2) For each shifted part, subtract its old contribution about G_empty and add its new contribution about G_empty
    for p in parts:
        r_old = p["cg_m"] - G_empty
        r_new = (p["cg_m"] + shift_m) - G_empty
        I_total_about_Gempty -= shift_moi_tensor(p["I_local"], p["mass_kg"], r_old)
        I_total_about_Gempty += shift_moi_tensor(p["I_local"], p["mass_kg"], r_new)

    # Analyze thrusters from FLOAT310 tessellations (13.bin = Drive_V3-1, 15.bin = MirrorDrive_V3-2)
    thr_L = analyze_thruster(FLOAT310_DIR / "13.bin")
    thr_R = analyze_thruster(FLOAT310_DIR / "15.bin")

    # Note: Drive_V3-1 is at X = -58 mm, MirrorDrive_V3-2 is at X = +58 mm, Y = -7.0 mm
    y_thr_mm = 0.5 * (thr_L["centerline_xy_mm"][1] + thr_R["centerline_xy_mm"][1])
    # Refine centerline using Drive_V3-1 CAD transform (-58.0, -7.0) mm
    # Let's record both bounding-box centerline and CAD-nominal (-58.0, -7.0)
    G_empty_mm = G_empty * 1000.0
    level_mm = float(float310["level"])
    # Initial CG in Fluent (where Y_water = 0, and X, Z are shifted so CG_X = 0, CG_Z = 0)
    fluent_offset_mm = np.array([G_empty_mm[0], level_mm, G_empty_mm[2]])
    cg_fluent_m = (G_empty_mm - fluent_offset_mm) / 1000.0

    # Lever arms from G_empty (in meters, body frame)
    # Note: in SolidWorks coords, Drive_V3-1 is at X = -58.0 mm, Y = -7.0 mm; MirrorDrive_V3-2 is at X = +58.0 mm, Y = -7.0 mm
    x_L_mm = -58.0
    x_R_mm = 58.0
    y_thr_cad_mm = -7.0
    dy_thr_m = (y_thr_cad_mm - G_empty_mm[1]) / 1000.0
    dx_L_m = (x_L_mm - G_empty_mm[0]) / 1000.0
    dx_R_m = (x_R_mm - G_empty_mm[0]) / 1000.0

    payload = {
        "mass_kg": float(M),
        "mass_g": float(M * 1000.0),
        "cg_cad_mm": G_cad.tolist() if False else (G_cad * 1000.0).tolist(),
        "cg_empty_mm": G_empty_mm.tolist(),
        "cg_float310_mm": float310["G"],
        "cg_diff_mm": float(cg_diff_mm),
        "I_cad_cg_kgm2": asm_data["I_cg"].tolist(),
        "I_empty_cg_kgm2": I_total_about_Gempty.tolist(),
        "fluent_sdof_inertia": {
            "IXX": float(I_total_about_Gempty[0, 0]),
            "IYY": float(I_total_about_Gempty[1, 1]),
            "IZZ": float(I_total_about_Gempty[2, 2]),
            "IXY": float(I_total_about_Gempty[0, 1]),
            "IXZ": float(I_total_about_Gempty[0, 2]),
            "IYZ": float(I_total_about_Gempty[1, 2]),
        },
        "float310_ref": {
            "V_cm3": float310["V"],
            "B_mm": float310["B"],
            "level_mm": level_mm,
            "pitch_deg": float310["pitch"],
            "roll_deg": float310["roll"],
            "freeboard_mm": float310["freeboard"],
            "draft_mm": float310["draft"],
        },
        "fluent_translation_offset_mm": fluent_offset_mm.tolist(),
        "cg_fluent_init_m": cg_fluent_m.tolist(),
        "thruster_L": thr_L,
        "thruster_R": thr_R,
        "thruster_lever_arms_m": {
            "dy_above_cg_m": float(dy_thr_m),
            "dx_L_m": float(dx_L_m),
            "dx_R_m": float(dx_R_m),
            "x_L_fluent_m": float((x_L_mm - fluent_offset_mm[0]) / 1000.0),
            "x_R_fluent_m": float((x_R_mm - fluent_offset_mm[0]) / 1000.0),
            "y_thr_fluent_m": float((y_thr_cad_mm - fluent_offset_mm[1]) / 1000.0),
            "z_aft_fluent_m": float((thr_L["z_aft_mm"] - fluent_offset_mm[2]) / 1000.0),
            "z_fwd_fluent_m": float((thr_L["z_fwd_mm"] - fluent_offset_mm[2]) / 1000.0),
        },
    }
    out_path = OUT_DIR / "rigid_body_params.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Saved {out_path}")
    print(f"Mass: {M*1000:.6f} g | CG_empty: {np.round(G_empty_mm, 4)} mm | diff vs FLOAT310: {cg_diff_mm:.6f} mm")
    print(f"I_empty diag (kg*m^2): Ixx={I_total_about_Gempty[0,0]:.6e}, Iyy={I_total_about_Gempty[1,1]:.6e}, Izz={I_total_about_Gempty[2,2]:.6e}")
    print(f"I_empty off-diag: Ixy={I_total_about_Gempty[0,1]:.3e}, Ixz={I_total_about_Gempty[0,2]:.3e}, Iyz={I_total_about_Gempty[1,2]:.6e}")
    print(f"Thruster L: {thr_L}")
    print(f"Thruster R: {thr_R}")
    print(f"Lever dy_above_cg: {dy_thr_m*1000:.4f} mm")


if __name__ == "__main__":
    main()
