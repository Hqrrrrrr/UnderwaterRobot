#include "udf.h"
#include <math.h>
#include <stdio.h>

#define WATER_DENSITY 1000.0
#define GRAVITY 9.81

/* Neutral-buoyancy submerged state (Option B: reduced-pressure single-phase + exact Archimedes buoyancy) */
#define RB_MASS   __RB_MASS__
#define RB_IXX    __RB_IXX__
#define RB_IYY    __RB_IYY__
#define RB_IZZ    __RB_IZZ__
#define RB_IXY    __RB_IXY__
#define RB_IXZ    __RB_IXZ__
#define RB_IYZ    __RB_IYZ__
#define V_SUB_M3  __V_SUB_M3__
#define BG_X_M    __BG_X_M__
#define BG_Y_M    __BG_Y_M__
#define BG_Z_M    __BG_Z_M__

/* Thruster geometry in body frame relative to G_sub (SI meters) */
#define THR_X_L    __THR_X_L__
#define THR_X_R    __THR_X_R__
#define THR_Y      __THR_Y__
#define DISK_Z_MIN __DISK_Z_MIN__
#define DISK_Z_MAX __DISK_Z_MAX__
#define DISK_R     0.0120
#define ROBOT_FLUID_ZONE_ID __ROBOT_ZONE_ID__

/* Case parameters */
#define THRUST_PER_PROP   __THRUST_PER_PROP__
#define T_START_FLOW      __T_START_FLOW__
#define RAMP_TIME         __RAMP_TIME__
#define ENABLE_MOM_SOURCE __ENABLE_MOM_SOURCE__

static real g_cg[3] = {0.0, -0.50, 0.0};
static real g_rot[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
static real g_vol_L = 4.579167e-6;
static real g_vol_R = 4.579167e-6;
static real g_T_L = 0.0;
static real g_T_R = 0.0;
static real g_Sint_L = 0.0;
static real g_Sint_R = 0.0;
static int  g_pose_valid = 0;

static void set_base_mass_inertia(real *properties)
{
    properties[SDOF_MASS] = RB_MASS;
    properties[SDOF_IXX]  = RB_IXX;
    properties[SDOF_IYY]  = RB_IYY;
    properties[SDOF_IZZ]  = RB_IZZ;
    properties[SDOF_IXY]  = RB_IXY;
    properties[SDOF_IXZ]  = RB_IXZ;
    properties[SDOF_IYZ]  = RB_IYZ;
}

static void update_pose_from_dt(Dynamic_Thread *dt)
{
    real th[3];
    real cx, sx, cy, sy, cz, sz;
    int i;
    for (i = 0; i < 3; ++i)
    {
        g_cg[i] = DT_CG(dt)[i];
        th[i]   = DT_THETA(dt)[i];
    }
    cx = cos(th[0]); sx = sin(th[0]);
    cy = cos(th[1]); sy = sin(th[1]);
    cz = cos(th[2]); sz = sin(th[2]);
    g_rot[0][0] = cy * cz;
    g_rot[0][1] = -cy * sz;
    g_rot[0][2] = sy;
    g_rot[1][0] = sx * sy * cz + cx * sz;
    g_rot[1][1] = -sx * sy * sz + cx * cz;
    g_rot[1][2] = -sx * cy;
    g_rot[2][0] = -cx * sy * cz + sx * sz;
    g_rot[2][1] = cx * sy * sz + sx * cz;
    g_rot[2][2] = cx * cy;
    g_pose_valid = 1;
}

DEFINE_INIT(init_hydrostatic, domain)
{
#if !RP_HOST
    Thread *t;
    cell_t c;
    thread_loop_c(t, domain)
    {
        if (!FLUID_THREAD_P(t)) continue;
        begin_c_loop(c, t)
        {
            /* Option B: operating_density = 1000 kg/m^3 -> pure hydrodynamic pressure p_d = 0 at rest */
            C_P(c, t) = 0.0;
            C_U(c, t) = 0.0;
            C_V(c, t) = 0.0;
            C_W(c, t) = 0.0;
        }
        end_c_loop(c, t)
    }
#endif
}

DEFINE_SDOF_PROPERTIES(robot_sub_6dof, properties, dt, time, dtime)
{
    const real phase = MAX(0.0, MIN(1.0, (time - T_START_FLOW) / RAMP_TIME));
    const real frac  = phase * phase * (3.0 - 2.0 * phase);
    const real T_L   = THRUST_PER_PROP * frac;
    const real T_R   = THRUST_PER_PROP * frac;
    const real F_b   = WATER_DENSITY * GRAVITY * V_SUB_M3;
    real fb_x, fb_y, fb_z;

    g_T_L = T_L;
    g_T_R = T_R;

    set_base_mass_inertia(properties);
    update_pose_from_dt(dt);

    /* Exact Archimedes buoyancy force in body frame: f_b = R^T * (0, +F_b, 0) */
    fb_x = F_b * g_rot[1][0];
    fb_y = F_b * g_rot[1][1];
    fb_z = F_b * g_rot[1][2];

    properties[SDOF_LOAD_LOCAL] = TRUE;
    properties[SDOF_LOAD_F_X]   = fb_x;
    properties[SDOF_LOAD_F_Y]   = fb_y;
    properties[SDOF_LOAD_F_Z]   = fb_z + T_L + T_R;

    /* Exact restoring moment BG x f_b + thruster lever-arm moment */
    properties[SDOF_LOAD_M_X]   = (BG_Y_M * fb_z - BG_Z_M * fb_y) + THR_Y * (T_L + T_R);
    properties[SDOF_LOAD_M_Y]   = (BG_Z_M * fb_x - BG_X_M * fb_z) - (THR_X_L * T_L + THR_X_R * T_R);
    properties[SDOF_LOAD_M_Z]   = (BG_X_M * fb_y - BG_Y_M * fb_x);

    properties[SDOF_ZERO_TRANS_X] = FALSE;
    properties[SDOF_ZERO_TRANS_Y] = FALSE;
    properties[SDOF_ZERO_TRANS_Z] = FALSE;
    properties[SDOF_ZERO_ROT_X]   = FALSE;
    properties[SDOF_ZERO_ROT_Y]   = FALSE;
    properties[SDOF_ZERO_ROT_Z]   = FALSE;
}

#if !RP_HOST
static int point_in_disk(const real xc[3], real *side_out)
{
    real dx = xc[0] - g_cg[0];
    real dy = xc[1] - g_cg[1];
    real dz = xc[2] - g_cg[2];
    real xb = g_rot[0][0]*dx + g_rot[1][0]*dy + g_rot[2][0]*dz;
    real yb = g_rot[0][1]*dx + g_rot[1][1]*dy + g_rot[2][1]*dz;
    real zb = g_rot[0][2]*dx + g_rot[1][2]*dy + g_rot[2][2]*dz;
    real rL, rR;

    if (zb < DISK_Z_MIN || zb > DISK_Z_MAX)
        return 0;
    rL = (xb - THR_X_L)*(xb - THR_X_L) + (yb - THR_Y)*(yb - THR_Y);
    if (rL <= DISK_R * DISK_R) { *side_out = -1.0; return 1; }
    rR = (xb - THR_X_R)*(xb - THR_X_R) + (yb - THR_Y)*(yb - THR_Y);
    if (rR <= DISK_R * DISK_R) { *side_out = 1.0; return 1; }
    return 0;
}
#endif

DEFINE_ADJUST(update_thruster_disk, domain)
{
#if !RP_HOST
    Thread *t;
    cell_t cell;
    real vL = 0.0, vR = 0.0;

    if (!g_pose_valid)
        return;

    thread_loop_c(t, domain)
    {
        if (!FLUID_THREAD_P(t) || THREAD_ID(t) != ROBOT_FLUID_ZONE_ID)
            continue;
        begin_c_loop(cell, t)
        {
            real xc[ND_ND], side = 0.0;
            C_CENTROID(xc, cell, t);
            if (point_in_disk(xc, &side))
            {
                real vol = C_VOLUME(cell, t);
                if (side < 0.0) vL += vol;
                else            vR += vol;
            }
        }
        end_c_loop(cell, t)
    }
    vL = PRF_GRSUM1(vL);
    vR = PRF_GRSUM1(vR);
    if (vL > 1.0e-12) g_vol_L = vL;
    if (vR > 1.0e-12) g_vol_R = vR;
#endif
    node_to_host_real_2(g_vol_L, g_vol_R);
}

static real thruster_mom_source(cell_t c, Thread *t, int axis)
{
#if !RP_HOST && ENABLE_MOM_SOURCE
    real xc[ND_ND], side = 0.0;
    real time = CURRENT_TIME;
    real phase, frac, T_eff, vol_eff, f_mag;
    if (!g_pose_valid || time <= T_START_FLOW)
        return 0.0;
    C_CENTROID(xc, c, t);
    if (!point_in_disk(xc, &side))
        return 0.0;
    phase = MAX(0.0, MIN(1.0, (time - T_START_FLOW) / RAMP_TIME));
    frac  = phase * phase * (3.0 - 2.0 * phase);
    T_eff = THRUST_PER_PROP * frac;
    vol_eff = (side < 0.0) ? g_vol_L : g_vol_R;
    if (vol_eff <= 1.0e-12) return 0.0;
    f_mag = T_eff / vol_eff;
    return -f_mag * g_rot[axis][2];
#else
    return 0.0;
#endif
}

DEFINE_SOURCE(thruster_xmom, c, t, dS, eqn) { dS[eqn] = 0.0; return thruster_mom_source(c, t, 0); }
DEFINE_SOURCE(thruster_ymom, c, t, dS, eqn) { dS[eqn] = 0.0; return thruster_mom_source(c, t, 1); }
DEFINE_SOURCE(thruster_zmom, c, t, dS, eqn) { dS[eqn] = 0.0; return thruster_mom_source(c, t, 2); }

DEFINE_EXECUTE_AT_END(log_thruster_sub)
{
    const real phase = MAX(0.0, MIN(1.0, (CURRENT_TIME - T_START_FLOW) / RAMP_TIME));
    const real frac  = phase * phase * (3.0 - 2.0 * phase);
    const real T_L   = THRUST_PER_PROP * frac;
    const real T_R   = THRUST_PER_PROP * frac;
#if !RP_HOST
    Thread *t;
    cell_t cell;
    real sL = 0.0, sR = 0.0;
    if (g_pose_valid && CURRENT_TIME > T_START_FLOW && ENABLE_MOM_SOURCE)
    {
        Domain *domain = Get_Domain(1);
        thread_loop_c(t, domain)
        {
            if (!FLUID_THREAD_P(t) || THREAD_ID(t) != ROBOT_FLUID_ZONE_ID) continue;
            begin_c_loop(cell, t)
            {
                real xc[ND_ND], side = 0.0;
                C_CENTROID(xc, cell, t);
                if (point_in_disk(xc, &side))
                {
                    real vol = C_VOLUME(cell, t);
                    real sx = thruster_mom_source(cell, t, 0);
                    real sy = thruster_mom_source(cell, t, 1);
                    real sz = thruster_mom_source(cell, t, 2);
                    real sz_b = (sx * g_rot[0][2] + sy * g_rot[1][2] + sz * g_rot[2][2]) * vol;
                    if (side < 0.0) sL += sz_b;
                    else            sR += sz_b;
                }
            }
            end_c_loop(cell, t)
        }
        sL = PRF_GRSUM1(sL);
        sR = PRF_GRSUM1(sR);
    }
    g_Sint_L = sL;
    g_Sint_R = sR;
#endif
    node_to_host_real_2(g_Sint_L, g_Sint_R);
#if RP_HOST
    {
        FILE *fp = fopen("thruster_log.csv", "a");
        if (fp)
        {
            fprintf(fp, "%.6f,%.6e,%.6e,%.6f,%.6f,%.6f,%.6f\n",
                    CURRENT_TIME, g_vol_L, g_vol_R, T_L, T_R, g_Sint_L, g_Sint_R);
            fclose(fp);
        }
    }
#endif
}
