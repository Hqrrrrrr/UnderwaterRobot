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
#define THR_Y      0.0010099   /* y_thr(-7.0mm) - CG_y(-8.0099mm) */
#define THR_Z_DISK -0.0900     /* Actuator disk aft of shroud exit (~ -196.4mm - (-110.2mm) = -86.2mm; disk at [-0.098, -0.088]m) */
#define DISK_Z_MIN -0.0980
#define DISK_Z_MAX -0.0880
#define DISK_R     0.0120      /* Inner duct radius ~ 12.3 mm */
#define DISK_VOL   (3.14159265358979 * DISK_R * DISK_R * (DISK_Z_MAX - DISK_Z_MIN))

/* Case parameters (override via compiler -D or edit per-case copy) */
#ifndef THRUST_PER_PROP
#define THRUST_PER_PROP 0.15
#endif
#ifndef T_START_FLOW
#define T_START_FLOW 1.50
#endif
#ifndef RAMP_TIME
#define RAMP_TIME 0.20
#endif
#ifndef ENABLE_MOM_SOURCE
#define ENABLE_MOM_SOURCE 1
#endif
#ifndef THRUST_CORR_FACTOR
#define THRUST_CORR_FACTOR 1.0
#endif

/* Shared state updated in DEFINE_ADJUST for ventilation & wake source */
static real g_cg[3] = {0.0, -0.0307266, 0.0};
static real g_rot[3][3] = {{1,0,0},{0,1,0},{0,0,1}}; /* body-to-world rotation matrix */
static real g_alpha_L = 1.0;
static real g_alpha_R = 1.0;
static int  g_pose_valid = 0;

#if !RP_HOST
static real tet_six_volume(const real a[3], const real b[3],
                           const real c[3], const real d[3])
{
    return fabs(
        (b[0] - a[0]) * ((c[1] - a[1]) * (d[2] - a[2]) - (c[2] - a[2]) * (d[1] - a[1]))
      + (b[1] - a[1]) * ((c[2] - a[2]) * (d[0] - a[0]) - (c[0] - a[0]) * (d[2] - a[2]))
      + (b[2] - a[2]) * ((c[0] - a[0]) * (d[1] - a[1]) - (c[1] - a[1]) * (d[0] - a[0])));
}

static void cut_at_water(const real a[3], const real b[3], real result[3])
{
    int axis;
    const real fraction = -a[1] / (b[1] - a[1]);
    for (axis = 0; axis < 3; ++axis)
        result[axis] = a[axis] + fraction * (b[axis] - a[axis]);
}

static real submerged_tet(const real (*wet)[3], const real (*dry)[3], int wet_count)
{
    real e[3], f[3], g[3], h[3];
    if (wet_count == 1)
    {
        cut_at_water(wet[0], dry[0], e);
        cut_at_water(wet[0], dry[1], f);
        cut_at_water(wet[0], dry[2], g);
        return tet_six_volume(wet[0], e, f, g);
    }
    cut_at_water(wet[0], dry[0], e);
    cut_at_water(wet[0], dry[1], f);
    cut_at_water(wet[1], dry[0], g);
    cut_at_water(wet[1], dry[1], h);
    return tet_six_volume(wet[0], wet[1], e, f) +
           tet_six_volume(wet[1], e, f, h) +
           tet_six_volume(wet[1], e, g, h);
}

static real water_fraction(cell_t cell, Thread *mixture)
{
    int index, count = C_NNODES(cell, mixture);
    int wet_count = 0, dry_count = 0;
    real wet[8][3], dry[8][3], low = 1.0, high = -1.0;

    c_node_loop(cell, mixture, index)
    {
        Node *node = C_NODE(cell, mixture, index);
        real y = NODE_Y(node);
        real *coords = y < 0.0 ? wet[wet_count++] : dry[dry_count++];
        coords[0] = NODE_X(node);
        coords[1] = y;
        coords[2] = NODE_Z(node);
        low = MIN(low, y);
        high = MAX(high, y);
    }
    if (wet_count == 0) return 0.0;
    if (dry_count == 0) return 1.0;
    if (count == 4)
    {
        const real total = 6.0 * C_VOLUME(cell, mixture);
        const real fraction = wet_count == 3 ?
            1.0 - submerged_tet(dry, wet, 1) / total :
            submerged_tet(wet, dry, wet_count) / total;
        return MAX(0.0, MIN(1.0, fraction));
    }
    return -low / (high - low);
}
#endif

DEFINE_INIT(still_water, domain)
{
#if !RP_HOST
    Thread *mixture;
    cell_t cell;
    thread_loop_c(mixture, domain)
    {
        Thread *air, *water;
        if (!FLUID_THREAD_P(mixture))
            continue;
        air = THREAD_SUB_THREAD(mixture, 0);
        water = THREAD_SUB_THREAD(mixture, 1);
        begin_c_loop(cell, mixture)
        {
            real centroid[ND_ND];
            real fraction = water_fraction(cell, mixture);
            C_CENTROID(centroid, cell, mixture);
            C_VOF(cell, water) = fraction;
            C_VOF(cell, air) = 1.0 - fraction;
            C_R(cell, mixture) = AIR_DENSITY + (WATER_DENSITY - AIR_DENSITY) * fraction;
            C_P(cell, mixture) = GRAVITY * (AIR_DENSITY * (ATMOSPHERE_HEIGHT - centroid[1]) +
                (WATER_DENSITY - AIR_DENSITY) * MAX(0.0, -centroid[1]));
            C_U(cell, mixture) = 0.0;
            C_V(cell, mixture) = 0.0;
            C_W(cell, mixture) = 0.0;
        }
        end_c_loop(cell, mixture)
    }
#endif
}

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
    /* Intrinsic XYZ Euler rotation matrix R = Rx(th[0]) * Ry(th[1]) * Rz(th[2]) */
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

/* Stage 0: Damped 3DOF relaxation for time < 0.80s, then pure undamped 6DOF free float for time >= 0.80s */
DEFINE_SDOF_PROPERTIES(robot_static_stage, properties, dt, time, dtime)
{
    set_base_mass_inertia(properties);
    update_pose_from_dt(dt);
    if (time < 0.80)
    {
        properties[SDOF_ZERO_TRANS_X] = TRUE;
        properties[SDOF_ZERO_TRANS_Z] = TRUE;
        properties[SDOF_ZERO_ROT_Y]   = TRUE;
        properties[SDOF_LOAD_LOCAL]   = FALSE;
        properties[SDOF_LOAD_F_Y]     = -15.0 * DT_VEL_CG(dt)[1];
        properties[SDOF_LOAD_M_X]     = -0.025 * DT_OMEGA_CG(dt)[0];
        properties[SDOF_LOAD_M_Z]     = -0.015 * DT_OMEGA_CG(dt)[2];
    }
    else
    {
        properties[SDOF_ZERO_TRANS_X] = FALSE;
        properties[SDOF_ZERO_TRANS_Y] = FALSE;
        properties[SDOF_ZERO_TRANS_Z] = FALSE;
        properties[SDOF_ZERO_ROT_X]   = FALSE;
        properties[SDOF_ZERO_ROT_Y]   = FALSE;
        properties[SDOF_ZERO_ROT_Z]   = FALSE;
        properties[SDOF_LOAD_LOCAL]   = FALSE;
        properties[SDOF_LOAD_F_X]     = 0.0;
        properties[SDOF_LOAD_F_Y]     = 0.0;
        properties[SDOF_LOAD_F_Z]     = 0.0;
        properties[SDOF_LOAD_M_X]     = 0.0;
        properties[SDOF_LOAD_M_Y]     = 0.0;
        properties[SDOF_LOAD_M_Z]     = 0.0;
    }
}

/* Stage 0a (legacy alias): Damped 3DOF relaxation for static float finding (Y heave, RX pitch, RZ roll) */
DEFINE_SDOF_PROPERTIES(robot_relax, properties, dt, time, dtime)
{
    set_base_mass_inertia(properties);
    update_pose_from_dt(dt);
    properties[SDOF_ZERO_TRANS_X] = TRUE;
    properties[SDOF_ZERO_TRANS_Z] = TRUE;
    properties[SDOF_ZERO_ROT_Y]   = TRUE;
    properties[SDOF_LOAD_LOCAL]   = FALSE;
    properties[SDOF_LOAD_F_Y]     = -15.0 * DT_VEL_CG(dt)[1];
    properties[SDOF_LOAD_M_X]     = -0.025 * DT_OMEGA_CG(dt)[0];
    properties[SDOF_LOAD_M_Z]     = -0.015 * DT_OMEGA_CG(dt)[2];
}

/* Stage 0b: Undamped 6DOF free float (all 6 DOFs unlocked, zero artificial damping) */
DEFINE_SDOF_PROPERTIES(robot_free_float, properties, dt, time, dtime)
{
    set_base_mass_inertia(properties);
    update_pose_from_dt(dt);
    properties[SDOF_ZERO_TRANS_X] = FALSE;
    properties[SDOF_ZERO_TRANS_Y] = FALSE;
    properties[SDOF_ZERO_TRANS_Z] = FALSE;
    properties[SDOF_ZERO_ROT_X]   = FALSE;
    properties[SDOF_ZERO_ROT_Y]   = FALSE;
    properties[SDOF_ZERO_ROT_Z]   = FALSE;
}

/* Stage 1+: Dual-thruster 6DOF propulsion (all 6 DOFs free, zero artificial damping) */
DEFINE_SDOF_PROPERTIES(robot_propulsion, properties, dt, time, dtime)
{
    const real phase = MAX(0.0, MIN(1.0, (time - T_START_FLOW) / RAMP_TIME));
    const real frac  = phase * phase * (3.0 - 2.0 * phase);
    const real T_L   = THRUST_PER_PROP * THRUST_CORR_FACTOR * frac * MAX(0.0, MIN(1.0, g_alpha_L));
    const real T_R   = THRUST_PER_PROP * THRUST_CORR_FACTOR * frac * MAX(0.0, MIN(1.0, g_alpha_R));

    set_base_mass_inertia(properties);
    update_pose_from_dt(dt);

    properties[SDOF_LOAD_LOCAL] = TRUE;
    properties[SDOF_LOAD_F_X]   = 0.0;
    properties[SDOF_LOAD_F_Y]   = 0.0;
    properties[SDOF_LOAD_F_Z]   = T_L + T_R;

    /* Moment = r_thr x F_thr in body frame:
     * r = (x_thr, y_thr, z_thr), F = (0, 0, T)
     * Mx = y_thr * T, My = -x_thr * T, Mz = 0 */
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
    /* Body coordinates: x_b = R^T * (x - cg) */
    real xb = g_rot[0][0]*dx + g_rot[1][0]*dy + g_rot[2][0]*dz;
    real yb = g_rot[0][1]*dx + g_rot[1][1]*dy + g_rot[2][1]*dz;
    real zb = g_rot[0][2]*dx + g_rot[1][2]*dy + g_rot[2][2]*dz;
    real rL, rR;

    if (zb < DISK_Z_MIN || zb > DISK_Z_MAX)
        return 0;
    rL = (xb - THR_X_L)*(xb - THR_X_L) + (yb - THR_Y)*(yb - THR_Y);
    if (rL <= DISK_R * DISK_R)
    {
        *side_out = -1.0;
        return 1;
    }
    rR = (xb - THR_X_R)*(xb - THR_X_R) + (yb - THR_Y)*(yb - THR_Y);
    if (rR <= DISK_R * DISK_R)
    {
        *side_out = 1.0;
        return 1;
    }
    return 0;
}
#endif

/* Monitor water volume fraction in both thruster disks every iteration/step */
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
        if (!FLUID_THREAD_P(mixture))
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
    if (vL > 1.0e-12) g_alpha_L = MAX(0.0, MIN(1.0, vwL / vL));
    if (vR > 1.0e-12) g_alpha_R = MAX(0.0, MIN(1.0, vwR / vR));
#endif
    node_to_host_real_2(g_alpha_L, g_alpha_R);
}

/* Fluid momentum source in the two actuator disks (reaction jet in -z_body direction) */
static real thruster_mom_source(cell_t c, Thread *t, int axis)
{
#if !RP_HOST && ENABLE_MOM_SOURCE
    real xc[ND_ND], side = 0.0;
    real time = CURRENT_TIME;
    real phase, frac, T_eff, f_mag;
    if (!g_pose_valid || time <= T_START_FLOW)
        return 0.0;
    C_CENTROID(xc, c, t);
    if (!point_in_disk(xc, &side))
        return 0.0;
    phase = MAX(0.0, MIN(1.0, (time - T_START_FLOW) / RAMP_TIME));
    frac  = phase * phase * (3.0 - 2.0 * phase);
    T_eff = THRUST_PER_PROP * frac * (side < 0.0 ? g_alpha_L : g_alpha_R);
    f_mag = T_eff / DISK_VOL;
    /* Jet pushes fluid in -z_body direction: world vector = -f_mag * R * [0, 0, 1]^T */
    return -f_mag * g_rot[axis][2];
#else
    return 0.0;
#endif
}

DEFINE_SOURCE(thruster_xmom, c, t, dS, eqn) { dS[eqn] = 0.0; return thruster_mom_source(c, t, 0); }
DEFINE_SOURCE(thruster_ymom, c, t, dS, eqn) { dS[eqn] = 0.0; return thruster_mom_source(c, t, 1); }
DEFINE_SOURCE(thruster_zmom, c, t, dS, eqn) { dS[eqn] = 0.0; return thruster_mom_source(c, t, 2); }

/* Log disk water fraction to CSV at the end of each time step */
DEFINE_EXECUTE_AT_END(log_thruster_vof)
{
#if RP_HOST
    FILE *fp = fopen("thruster_vof_log.csv", "a");
    if (fp)
    {
        fprintf(fp, "%.6f,%.6f,%.6f\n", CURRENT_TIME, g_alpha_L, g_alpha_R);
        fclose(fp);
    }
#endif
}
