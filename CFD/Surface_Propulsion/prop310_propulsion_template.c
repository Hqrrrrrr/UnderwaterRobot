#include "udf.h"
#include <math.h>
#include <stdio.h>

#define WATER_DENSITY 1000.0
#define AIR_DENSITY 1.225
#define GRAVITY 9.81
#define ATMOSPHERE_HEIGHT 0.25

/* Emptied-state (L = 0) rigid-body mass & inertia tensor about CG (kg, kg*m^2) */
#define RB_MASS 0.654320240645
#define RB_IXX  2.033354e-03
#define RB_IYY  2.262471e-03
#define RB_IZZ  5.634562e-04
#define RB_IXY  4.487871e-09
#define RB_IXZ -8.301000e-08
#define RB_IYZ -4.504033e-05

/* Thruster geometry in body frame relative to CG_empty (SI meters) */
#define THR_X_L   -0.0579945
#define THR_X_R    0.0580055
#define THR_Y      0.0010099
#define DISK_Z_MIN -0.0980
#define DISK_Z_MAX -0.0880
#define DISK_R     0.0120
#define ROBOT_FLUID_ZONE_ID 7

/* Case parameters (substituted per case by 05_calibrate_and_run_cases.py) */
#define THRUST_PER_PROP 0.150000
#define T_START_FLOW    1.200000
#define RAMP_TIME       0.200000
#define ENABLE_MOM_SOURCE 1
#define THRUST_CORR_FACTOR 1.000000

static real g_cg[3] = {0.0, -0.0307266, 0.0};
static real g_rot[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
static real g_alpha_L = 1.0;
static real g_alpha_R = 1.0;
static real g_vol_L = 4.52389e-6;
static real g_vol_R = 4.52389e-6;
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

/* Seamless continuation symbol: robot_static_stage becomes full 6DOF undamped propulsion */
DEFINE_SDOF_PROPERTIES(robot_static_stage, properties, dt, time, dtime)
{
    const real phase = MAX(0.0, MIN(1.0, (time - T_START_FLOW) / RAMP_TIME));
    const real frac  = phase * phase * (3.0 - 2.0 * phase);
    const real T_L   = THRUST_PER_PROP * THRUST_CORR_FACTOR * frac * MAX(0.0, MIN(1.0, g_alpha_L));
    const real T_R   = THRUST_PER_PROP * THRUST_CORR_FACTOR * frac * MAX(0.0, MIN(1.0, g_alpha_R));

    g_T_L = T_L;
    g_T_R = T_R;

    set_base_mass_inertia(properties);
    update_pose_from_dt(dt);

    properties[SDOF_LOAD_LOCAL] = TRUE;
    properties[SDOF_LOAD_F_X]   = 0.0;
    properties[SDOF_LOAD_F_Y]   = 0.0;
    properties[SDOF_LOAD_F_Z]   = T_L + T_R;

    properties[SDOF_LOAD_M_X]   = THR_Y * (T_L + T_R);
    properties[SDOF_LOAD_M_Y]   = -(THR_X_L * T_L + THR_X_R * T_R);
    properties[SDOF_LOAD_M_Z]   = 0.0;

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

DEFINE_ADJUST(monitor_thruster_vof, domain)
{
#if !RP_HOST
    Thread *mixture;
    cell_t cell;
    real vL = 0.0, vwL = 0.0, vR = 0.0, vwR = 0.0;

    if (!g_pose_valid)
        return;

    thread_loop_c(mixture, domain)
    {
        Thread *water;
        if (!FLUID_THREAD_P(mixture) || THREAD_ID(mixture) != ROBOT_FLUID_ZONE_ID)
            continue;
        water = THREAD_SUB_THREAD(mixture, 1);
        begin_c_loop(cell, mixture)
        {
            real xc[ND_ND], side = 0.0;
            C_CENTROID(xc, cell, mixture);
            if (point_in_disk(xc, &side))
            {
                real vol = C_VOLUME(cell, mixture);
                real vf  = C_VOF(cell, water);
                if (side < 0.0) { vL += vol; vwL += vol * vf; }
                else            { vR += vol; vwR += vol * vf; }
            }
        }
        end_c_loop(cell, mixture)
    }
    vL  = PRF_GRSUM1(vL);
    vwL = PRF_GRSUM1(vwL);
    vR  = PRF_GRSUM1(vR);
    vwR = PRF_GRSUM1(vwR);
    if (vL > 1.0e-12) { g_vol_L = vL; g_alpha_L = MAX(0.0, MIN(1.0, vwL / vL)); }
    if (vR > 1.0e-12) { g_vol_R = vR; g_alpha_R = MAX(0.0, MIN(1.0, vwR / vR)); }
#endif
    node_to_host_real_4(g_alpha_L, g_alpha_R, g_vol_L, g_vol_R);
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
    if (side < 0.0)
    {
        T_eff = THRUST_PER_PROP * frac * MAX(0.0, MIN(1.0, g_alpha_L));
        vol_eff = g_vol_L;
    }
    else
    {
        T_eff = THRUST_PER_PROP * frac * MAX(0.0, MIN(1.0, g_alpha_R));
        vol_eff = g_vol_R;
    }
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

DEFINE_EXECUTE_AT_END(log_thruster_vof)
{
    const real phase = MAX(0.0, MIN(1.0, (CURRENT_TIME - T_START_FLOW) / RAMP_TIME));
    const real frac  = phase * phase * (3.0 - 2.0 * phase);
    const real T_L   = THRUST_PER_PROP * THRUST_CORR_FACTOR * frac * MAX(0.0, MIN(1.0, g_alpha_L));
    const real T_R   = THRUST_PER_PROP * THRUST_CORR_FACTOR * frac * MAX(0.0, MIN(1.0, g_alpha_R));
#if !RP_HOST
    Thread *mixture;
    cell_t cell;
    real sL = 0.0, sR = 0.0;
    if (g_pose_valid && CURRENT_TIME > T_START_FLOW && ENABLE_MOM_SOURCE)
    {
        Domain *domain = Get_Domain(1);
        thread_loop_c(mixture, domain)
        {
            if (!FLUID_THREAD_P(mixture) || THREAD_ID(mixture) != ROBOT_FLUID_ZONE_ID) continue;
            begin_c_loop(cell, mixture)
            {
                real xc[ND_ND], side = 0.0;
                C_CENTROID(xc, cell, mixture);
                if (point_in_disk(xc, &side))
                {
                    real vol = C_VOLUME(cell, mixture);
                    real sx = thruster_mom_source(cell, mixture, 0);
                    real sy = thruster_mom_source(cell, mixture, 1);
                    real sz = thruster_mom_source(cell, mixture, 2);
                    /* Projection along +z_body */
                    real sz_b = (sx * g_rot[0][2] + sy * g_rot[1][2] + sz * g_rot[2][2]) * vol;
                    if (side < 0.0) sL += sz_b;
                    else            sR += sz_b;
                }
            }
            end_c_loop(cell, mixture)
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
        FILE *fp = fopen("thruster_vof_log.csv", "a");
        if (fp)
        {
            fprintf(fp, "%.6f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6f,%.6f,%.6f\n",
                    CURRENT_TIME, g_alpha_L, g_alpha_R, g_vol_L, g_vol_R, T_L, T_R, g_Sint_L, g_Sint_R);
            fclose(fp);
        }
    }
#endif
}
