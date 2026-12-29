/* Copyright (C) 2026 Eric C. Brown */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef OPENLOWDIN_ENABLE_AIM_DIRECT
#  include "aim.h"
#  ifdef _OPENMP
#    include <omp.h>
#  endif
#endif

typedef struct ol_direct_species {
    char     symbol[32];
    double   mass_me;
    double   charge;
    double   spin;
    int32_t  stats_code;
    double   n_particles;
    int32_t  n_prims;
    double  *coord_bohr;
    int32_t *keith_types;
    double  *exponents;
    int32_t  n_orb;
    double  *occ;
    double  *orb_coeffs;
    int32_t  has_ea_2rdm;
    int32_t  ea_n_e_orb;
    int32_t  ea_n_sp_orb;
    double  *gamma_ea;
} ol_direct_species;

typedef struct ol_direct_ctx {
    int32_t  n_atoms;
    double  *atomic_Z;
    double  *atom_xyz;
    int32_t  has_electrons;
    int32_t  n_e_prims;
    int32_t *e_ctr0;
    int32_t *e_lxyz;
    double  *e_exp;
    int32_t  n_e_mo;
    double  *e_mo_occ;
    double  *e_mo_coeffs;
    int32_t  has_e_active_2rdm;
    int32_t  n_e_active;
    double  *e_active_rdm1;
    double  *e_active_rdm2;
    int32_t  n_species;
    int32_t  cap_species;
    ol_direct_species *species;
} ol_direct_ctx;

static void *ol_d_dup(const void *src, size_t nbytes)
{
    if (nbytes == 0 || !src) return NULL;
    void *p = malloc(nbytes);
    if (p) memcpy(p, src, nbytes);
    return p;
}

static int ol_mul_size(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0u && b > SIZE_MAX / a)) return 0;
    *out = a * b;
    return 1;
}

#ifdef OPENLOWDIN_ENABLE_AIM_DIRECT
/* JSON has no NaN or infinity: a value AIM could not evaluate is written as null */
static void ol_json_number(FILE *fp, double value)
{
    if (isfinite(value)) fprintf(fp, "%.15g", value);
    else fputs("null", fp);
}

static void ol_json_failure(const char *path, int32_t status, const char *where)
{
    if (!path || !*path) return;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "{\n  \"status\": %d,\n  \"failed_at\": \"%s\"\n}\n", (int)status, where);
    fclose(fp);
}

#define OL_NUCLEUS_RADIUS 0.3   /* bohr */
#define OL_AIM_REFUSED (-101)   /* outside the library's status codes */

static double ol_distance(const double *a, const double *b)
{
    return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

/* Every nucleus needs a (3,-3) maximum of the partitioned density of its own within 0.3 bohr, one to one, the
 * nearest pair first (AIM CONVENTIONS.md, K3). A nucleus is a centre of positive charge; ghost centres and the
 * reference centres of quantum nuclei carry none. gap_out [4 * n_atoms]: -1 in the first entry of a centre that is no
 * nucleus or has its maximum; else the distance to the nearest maximum (-2 if there is none) and that maximum.
 * Returns the number of nuclei without a maximum of their own, or a negative status when this cannot be decided. */
static int32_t ol_nuclei_without_maximum(
    aim_ctx *actx, const aim_mc_state *mc, const ol_direct_ctx *dctx, double *gap_out)
{
    const int32_t nat = dctx->n_atoms;
    if (nat <= 0 || nat > (INT32_MAX - 64) / 32) return AIM_ERR_ARG;
    aim_density_source source;
    memset(&source, 0, sizeof(source));
    int32_t st = aim_mc_state_as_density_source(mc, &source);
    if (st != AIM_OK) return st;

    const int32_t max_cps = (32 * nat + 64 > 256) ? (32 * nat + 64) : 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(*cps));
    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(*owns));
    int32_t *taken = (int32_t *)calloc((size_t)max_cps, sizeof(*taken));
    aim_cp_search_report report;
    memset(&report, 0, sizeof(report));
    st = (cps && owns && taken)
             ? aim_search_critical_points_source(actx, &source, NULL, max_cps, cps, &report)
             : AIM_ERR_NOMEM;
    /* a Poincare-Hopf mismatch leaves a complete list; anything else does not */
    if (st != AIM_OK && st != AIM_ERR_CONVERGE) {
        free(cps);
        free(owns);
        free(taken);
        return st;
    }

    for (;;) {
        double best = OL_NUCLEUS_RADIUS;
        int32_t best_a = -1, best_i = -1;
        for (int32_t a = 0; a < nat; ++a) {
            if (owns[a] || !(dctx->atomic_Z[a] > 0.0)) continue;
            for (int32_t i = 0; i < report.n_written; ++i) {
                if (taken[i] || cps[i].type != AIM_CP_ATTRACTOR) continue;
                const double d = ol_distance(cps[i].xyz, &dctx->atom_xyz[3 * a]);
                if (d <= best) { best = d; best_a = a; best_i = i; }
            }
        }
        if (best_a < 0) break;
        owns[best_a] = 1;
        taken[best_i] = 1;
    }

    int32_t missing = 0;
    for (int32_t a = 0; a < nat; ++a) {
        double *gap = &gap_out[4 * a];
        gap[0] = -1.0;
        gap[1] = gap[2] = gap[3] = 0.0;
        if (owns[a] || !(dctx->atomic_Z[a] > 0.0)) continue;
        ++missing;
        gap[0] = -2.0;
        for (int32_t i = 0; i < report.n_written; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            const double d = ol_distance(cps[i].xyz, &dctx->atom_xyz[3 * a]);
            if (gap[0] < 0.0 || d < gap[0]) {
                gap[0] = d;
                memcpy(&gap[1], cps[i].xyz, 3u * sizeof(double));
            }
        }
    }
    free(cps);
    free(owns);
    free(taken);
    return missing;
}

/* The status record of a refusal: the nuclei without a maximum, and no basin. */
static void ol_json_refusal(const char *path, const ol_direct_ctx *dctx, const double *gap)
{
    if (!path || !*path) return;
    FILE *fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "{\n  \"status\": %d,\n  \"status_text\": \"refused\",\n"
                "  \"reason\": \"a nucleus has no density maximum of its own\",\n  \"nuclei\": [",
            OL_AIM_REFUSED);
    const char *sep = "\n";
    for (int32_t a = 0; a < dctx->n_atoms; ++a) {
        const double *g = &gap[4 * a];
        if (g[0] == -1.0) continue;
        fprintf(fp, "%s    {\"center\": %d, \"atomic_charge\": %.15g, \"xyz\": [%.15g, %.15g, %.15g]", sep,
                (int)a + 1, dctx->atomic_Z[a], dctx->atom_xyz[3 * a], dctx->atom_xyz[3 * a + 1],
                dctx->atom_xyz[3 * a + 2]);
        if (g[0] >= 0.0)
            fprintf(fp, ", \"nearest_maximum_distance_bohr\": %.15g, \"nearest_maximum_xyz\": [%.15g, %.15g, %.15g]",
                    g[0], g[1], g[2], g[3]);
        fputs("}", fp);
        sep = ",\n";
    }
    fputs("\n  ]\n}\n", fp);
    fclose(fp);
}
#endif

int32_t openlowdin_aim_direct_is_enabled(void)
{
#ifdef OPENLOWDIN_ENABLE_AIM_DIRECT
    return 1;
#else
    return 0;
#endif
}

void *openlowdin_aim_direct_ctx_create(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t has_electrons,
    int32_t n_e_prims,
    const int32_t *e_prim_ctr_1based,
    const int32_t *e_prim_lxyz,
    const double *e_prim_exp,
    int32_t n_e_mo,
    const double *e_mo_occ,
    const double *e_mo_prim_c,
    int32_t has_e_active_2rdm,
    int32_t n_e_active,
    const double *e_active_rdm1,
    const double *e_active_rdm2)
{
    ol_direct_ctx *ctx = (ol_direct_ctx *)calloc(1u, sizeof(ol_direct_ctx));
    if (!ctx) return NULL;
    if (n_atoms < 0 || n_e_prims < 0 || n_e_mo < 0 || n_e_active < 0) goto fail;

    if (n_atoms > 0) {
        size_t xyz_count, z_bytes, xyz_bytes;
        if (!atomic_Z || !atom_xyz ||
            !ol_mul_size((size_t)n_atoms, 3u, &xyz_count) ||
            !ol_mul_size((size_t)n_atoms, sizeof(double), &z_bytes) ||
            !ol_mul_size(xyz_count, sizeof(double), &xyz_bytes)) goto fail;
        ctx->n_atoms = n_atoms;
        ctx->atomic_Z = (double *)ol_d_dup(atomic_Z, z_bytes);
        ctx->atom_xyz = (double *)ol_d_dup(atom_xyz, xyz_bytes);
        if (!ctx->atomic_Z || !ctx->atom_xyz) goto fail;
    }

    if (has_electrons) {
        size_t lxyz_count, mo_coeff_count;
        size_t ctr_bytes, lxyz_bytes, exp_bytes, occ_bytes, coeff_bytes;
        if (n_e_prims <= 0 || n_e_mo <= 0 || !e_prim_ctr_1based || !e_prim_lxyz ||
            !e_prim_exp || !e_mo_occ || !e_mo_prim_c ||
            !ol_mul_size((size_t)n_e_prims, 3u, &lxyz_count) ||
            !ol_mul_size((size_t)n_e_prims, sizeof(int32_t), &ctr_bytes) ||
            !ol_mul_size(lxyz_count, sizeof(int32_t), &lxyz_bytes) ||
            !ol_mul_size((size_t)n_e_prims, sizeof(double), &exp_bytes) ||
            !ol_mul_size((size_t)n_e_mo, sizeof(double), &occ_bytes) ||
            !ol_mul_size((size_t)n_e_mo, (size_t)n_e_prims, &mo_coeff_count) ||
            !ol_mul_size(mo_coeff_count, sizeof(double), &coeff_bytes)) goto fail;
        ctx->has_electrons = 1;
        ctx->n_e_prims = n_e_prims;
        ctx->e_ctr0 = (int32_t *)malloc(ctr_bytes);
        ctx->e_lxyz = (int32_t *)ol_d_dup(e_prim_lxyz, lxyz_bytes);
        ctx->e_exp = (double *)ol_d_dup(e_prim_exp, exp_bytes);
        ctx->n_e_mo = n_e_mo;
        ctx->e_mo_occ = (double *)ol_d_dup(e_mo_occ, occ_bytes);
        ctx->e_mo_coeffs = (double *)ol_d_dup(e_mo_prim_c, coeff_bytes);
        if (!ctx->e_ctr0 || !ctx->e_lxyz || !ctx->e_exp ||
            !ctx->e_mo_occ || !ctx->e_mo_coeffs) {
            goto fail;
        }
        for (int32_t i = 0; i < n_e_prims; ++i) {
            int32_t c0 = e_prim_ctr_1based[i] - 1;
            ctx->e_ctr0[i] = (c0 >= 0) ? c0 : 0;
        }
    }

    if (has_e_active_2rdm) {
        size_t n, n2, n4, rdm1_bytes, rdm2_bytes;
        if (n_e_active <= 0 || n_e_active > 64 || n_e_active != n_e_mo ||
            !e_active_rdm1 || !e_active_rdm2) goto fail;
        n = (size_t)n_e_active;
        if (n > SIZE_MAX / n) goto fail;
        n2 = n * n;
        if (n2 > SIZE_MAX / n2 || n2 * n2 > SIZE_MAX / sizeof(double)) goto fail;
        n4 = n2 * n2;
        if (!ol_mul_size(n2, sizeof(double), &rdm1_bytes) ||
            !ol_mul_size(n4, sizeof(double), &rdm2_bytes)) goto fail;
        ctx->e_active_rdm1 = (double *)ol_d_dup(e_active_rdm1, rdm1_bytes);
        ctx->e_active_rdm2 = (double *)ol_d_dup(e_active_rdm2, rdm2_bytes);
        if (!ctx->e_active_rdm1 || !ctx->e_active_rdm2) goto fail;
        ctx->has_e_active_2rdm = 1;
        ctx->n_e_active = n_e_active;
    }

    return ctx;

fail:
    free(ctx->atomic_Z);
    free(ctx->atom_xyz);
    free(ctx->e_ctr0);
    free(ctx->e_lxyz);
    free(ctx->e_exp);
    free(ctx->e_mo_occ);
    free(ctx->e_mo_coeffs);
    free(ctx->e_active_rdm1);
    free(ctx->e_active_rdm2);
    free(ctx);
    return NULL;
}

int32_t openlowdin_aim_direct_add_species(
    void *ctx_ptr,
    const char *symbol,
    double mass_me,
    double charge,
    double spin,
    int32_t stats_code,
    double n_particles,
    int32_t n_prims,
    const double *prim_xyz,
    const int32_t *prim_keith_types,
    const double *prim_exp,
    int32_t n_orb,
    const double *mo_occ,
    const double *mo_prim_c,
    int32_t has_ea_2rdm,
    int32_t ea_n_e_orb,
    int32_t ea_n_sp_orb,
    const double *gamma_ea)
{
    ol_direct_ctx *ctx = (ol_direct_ctx *)ctx_ptr;
    if (!ctx || n_prims <= 0 || n_orb < 0 || !prim_xyz || !prim_keith_types || !prim_exp ||
        (n_orb > 0 && (!mo_occ || !mo_prim_c)) ||
        (has_ea_2rdm && (ea_n_e_orb <= 0 || ea_n_sp_orb <= 0 || !gamma_ea))) return -1;

    if (ctx->n_species >= ctx->cap_species) {
        if (ctx->cap_species > INT32_MAX / 2) return -2;
        int32_t new_cap = (ctx->cap_species > 0) ? ctx->cap_species * 2 : 8;
        size_t bytes;
        if (!ol_mul_size((size_t)new_cap, sizeof(ol_direct_species), &bytes)) return -2;
        ol_direct_species *arr = (ol_direct_species *)realloc(
            ctx->species, bytes);
        if (!arr) return -2;
        ctx->species = arr;
        ctx->cap_species = new_cap;
    }

    ol_direct_species *sp = &ctx->species[ctx->n_species];
    memset(sp, 0, sizeof(*sp));
    if (symbol && *symbol) {
        size_t len = strlen(symbol);
        if (len >= sizeof(sp->symbol)) len = sizeof(sp->symbol) - 1u;
        memcpy(sp->symbol, symbol, len);
        sp->symbol[len] = '\0';
    } else {
        strcpy(sp->symbol, "SP");
    }
    sp->mass_me = mass_me;
    sp->charge = charge;
    sp->spin = spin;
    sp->stats_code = stats_code;
    sp->n_particles = n_particles;
    sp->n_prims = n_prims;

    size_t np = (size_t)n_prims;
    size_t xyz_count, xyz_bytes, prim_type_bytes, exp_bytes;
    if (!ol_mul_size(np, 3u, &xyz_count) ||
        !ol_mul_size(xyz_count, sizeof(double), &xyz_bytes) ||
        !ol_mul_size(np, sizeof(int32_t), &prim_type_bytes) ||
        !ol_mul_size(np, sizeof(double), &exp_bytes)) goto fail_sp;
    sp->coord_bohr = (double *)ol_d_dup(prim_xyz, xyz_bytes);
    sp->keith_types = (int32_t *)ol_d_dup(prim_keith_types, prim_type_bytes);
    sp->exponents = (double *)ol_d_dup(prim_exp, exp_bytes);
    if (!sp->coord_bohr || !sp->keith_types || !sp->exponents) goto fail_sp;

    if (n_orb > 0 && mo_occ && mo_prim_c) {
        size_t no = (size_t)n_orb;
        size_t occ_bytes, coeff_count, coeff_bytes;
        if (!ol_mul_size(no, sizeof(double), &occ_bytes) ||
            !ol_mul_size(no, np, &coeff_count) ||
            !ol_mul_size(coeff_count, sizeof(double), &coeff_bytes)) goto fail_sp;
        sp->n_orb = n_orb;
        sp->occ = (double *)ol_d_dup(mo_occ, occ_bytes);
        sp->orb_coeffs = (double *)ol_d_dup(mo_prim_c, coeff_bytes);
        if (!sp->occ || !sp->orb_coeffs) goto fail_sp;
    }

    if (has_ea_2rdm) {
        size_t pair_dim, total, gamma_bytes;
        if (!ol_mul_size((size_t)ea_n_e_orb, (size_t)ea_n_sp_orb, &pair_dim) ||
            !ol_mul_size(pair_dim, pair_dim, &total) ||
            !ol_mul_size(total, sizeof(double), &gamma_bytes)) goto fail_sp;
        sp->has_ea_2rdm = 1;
        sp->ea_n_e_orb = ea_n_e_orb;
        sp->ea_n_sp_orb = ea_n_sp_orb;
        sp->gamma_ea = (double *)ol_d_dup(gamma_ea, gamma_bytes);
        if (!sp->gamma_ea) goto fail_sp;
    }

    ++ctx->n_species;
    return 0;

fail_sp:
    free(sp->coord_bohr);
    free(sp->keith_types);
    free(sp->exponents);
    free(sp->occ);
    free(sp->orb_coeffs);
    free(sp->gamma_ea);
    return -2;
}

void openlowdin_aim_direct_ctx_destroy(void *ctx_ptr)
{
    ol_direct_ctx *ctx = (ol_direct_ctx *)ctx_ptr;
    if (!ctx) return;
    for (int32_t s = 0; s < ctx->n_species; ++s) {
        ol_direct_species *sp = &ctx->species[s];
        free(sp->coord_bohr);
        free(sp->keith_types);
        free(sp->exponents);
        free(sp->occ);
        free(sp->orb_coeffs);
        free(sp->gamma_ea);
    }
    free(ctx->species);
    free(ctx->atomic_Z);
    free(ctx->atom_xyz);
    free(ctx->e_ctr0);
    free(ctx->e_lxyz);
    free(ctx->e_exp);
    free(ctx->e_mo_occ);
    free(ctx->e_mo_coeffs);
    free(ctx->e_active_rdm1);
    free(ctx->e_active_rdm2);
    free(ctx);
}

/* nucleus_gap_out [4 * n_atoms]: filled when the return value is -101 (see ol_nuclei_without_maximum) */
int32_t openlowdin_aim_direct_integrate(
    void *ctx_ptr, const char *out_json_path, int32_t *n_basins_out, double *sum_gamma_n_out,
    double *nucleus_gap_out)
{
    if (n_basins_out) *n_basins_out = 0;
    if (sum_gamma_n_out) *sum_gamma_n_out = 0.0;

#ifndef OPENLOWDIN_ENABLE_AIM_DIRECT
    (void)ctx_ptr;
    (void)out_json_path;
    (void)nucleus_gap_out;
    return -1;
#else
    const ol_direct_ctx *dctx = (const ol_direct_ctx *)ctx_ptr;
    if (!dctx) return -1;

    int32_t n_threads = 0;
#ifdef _OPENMP
    int omp_threads = omp_get_max_threads();
    if (omp_threads > 0) n_threads = (int32_t)omp_threads;
#endif
    aim_ctx *actx = aim_ctx_create(AIM_EXEC_OPENMP, n_threads);
    if (!actx) {
        ol_json_failure(out_json_path, -2, "aim_ctx_create");
        return -2;
    }

    int32_t st = AIM_OK;
    aim_wfn *wfn = NULL;
    aim_mc_state *mc = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &st);
    if (!mc || st != AIM_OK) {
        if (mc) aim_mc_state_destroy(mc);
        aim_ctx_destroy(actx);
        ol_json_failure(out_json_path, (st != AIM_OK) ? st : -3, "aim_mc_state_create");
        return (st != AIM_OK) ? st : -3;
    }

    if (dctx->has_electrons && dctx->n_atoms > 0 && dctx->n_e_prims > 0 && dctx->n_e_mo > 0) {
        double ortho_err = 0.0;
        int32_t perm_rep = 0;
        wfn = aim_wfn_create_raw_prims(
            dctx->n_atoms, dctx->atomic_Z, dctx->atom_xyz,
            dctx->n_e_prims, dctx->e_ctr0, NULL, dctx->e_lxyz, dctx->e_exp,
            dctx->n_e_mo, dctx->e_mo_occ, dctx->e_mo_coeffs, NULL,
            1, &ortho_err, &perm_rep, &st);
        if (!wfn || st != AIM_OK) {
            aim_mc_state_destroy(mc);
            aim_ctx_destroy(actx);
            ol_json_failure(out_json_path, (st != AIM_OK) ? st : -4, "aim_wfn_create_raw_prims");
            return (st != AIM_OK) ? st : -4;
        }
        if (dctx->has_e_active_2rdm) {
            st = aim_wfn_set_active_2rdm(
                wfn, 0, NULL, dctx->n_e_active, NULL, NULL,
                dctx->e_active_rdm1, dctx->e_active_rdm2);
            if (st != AIM_OK) {
                aim_mc_state_destroy(mc);
                aim_wfn_destroy(wfn);
                aim_ctx_destroy(actx);
                ol_json_failure(out_json_path, st, "aim_wfn_set_active_2rdm");
                return st;
            }
        }
        st = aim_mc_state_attach_electrons_wfn(mc, wfn);
        if (st != AIM_OK) {
            aim_mc_state_destroy(mc);
            aim_wfn_destroy(wfn);
            aim_ctx_destroy(actx);
            ol_json_failure(out_json_path, st, "aim_mc_state_attach_electrons_wfn");
            return st;
        }
    }

    for (int32_t s = 0; s < dctx->n_species; ++s) {
        const ol_direct_species *sp = &dctx->species[s];
        st = aim_mc_state_add_species_gto(
            mc, sp->symbol, sp->mass_me, sp->charge, sp->spin,
            sp->stats_code, sp->n_particles, sp->n_prims,
            sp->coord_bohr, sp->keith_types, sp->exponents,
            sp->n_orb, sp->occ, sp->orb_coeffs, NULL);
        if (st != AIM_OK) {
            aim_mc_state_destroy(mc);
            if (wfn) aim_wfn_destroy(wfn);
            aim_ctx_destroy(actx);
            ol_json_failure(out_json_path, st, "aim_mc_state_add_species_gto");
            return st;
        }
        if (sp->has_ea_2rdm && sp->gamma_ea) {
            st = aim_mc_state_set_species_ea_2rdm(
                mc, s, sp->ea_n_e_orb, sp->ea_n_sp_orb, sp->gamma_ea);
            if (st != AIM_OK) {
                aim_mc_state_destroy(mc);
                if (wfn) aim_wfn_destroy(wfn);
                aim_ctx_destroy(actx);
                ol_json_failure(out_json_path, st, "aim_mc_state_set_species_ea_2rdm");
                return st;
            }
        }
    }

    int32_t max_basins = (dctx->n_atoms > 0) ? (4 * dctx->n_atoms + 32) : 32;
    aim_mc_basin_result *basins =
        (aim_mc_basin_result *)calloc((size_t)max_basins, sizeof(aim_mc_basin_result));
    if (!basins) {
        aim_mc_state_destroy(mc);
        if (wfn) aim_wfn_destroy(wfn);
        aim_ctx_destroy(actx);
        return -2;
    }

    aim_mc_report rep;
    memset(&rep, 0, sizeof(rep));
    st = aim_mc_integrate_basins(actx, mc, NULL, NULL, max_basins, basins, &rep);
    /* A nucleus without a maximum of its own is held by the basin of another, and the library says only that the
     * run did not converge. Name the nucleus instead and give no table. */
    if (st != AIM_OK && nucleus_gap_out && ol_nuclei_without_maximum(actx, mc, dctx, nucleus_gap_out) > 0)
        st = OL_AIM_REFUSED;
    if (st == AIM_OK || st == AIM_ERR_CONVERGE) {
        if (n_basins_out) *n_basins_out = rep.n_basins;
        if (sum_gamma_n_out) *sum_gamma_n_out = rep.sum_Gamma_N;
        if (out_json_path && *out_json_path) {
            FILE *fp = fopen(out_json_path, "w");
            if (fp) {
                fprintf(fp,
                        "{\n"
                        "  \"status\": %d,\n"
                        "  \"status_text\": \"%s\",\n"
                        "  \"selector_tier\": %d,\n"
                        "  \"n_basins\": %d,\n"
                        "  \"n_unconverged_basins\": %d,\n"
                        "  \"n_species\": %d,\n"
                        "  \"n_sample_points\": %d,\n",
                        (int)st, st == AIM_OK ? "ok" : "converge", (int)rep.selector_tier, (int)rep.n_basins,
                        (int)rep.n_unconverged_basins, (int)rep.n_species, (int)rep.n_sample_points);
                fputs("  \"sum_Gamma_N\": ", fp); ol_json_number(fp, rep.sum_Gamma_N);
                fputs(",\n  \"ref_Gamma_N\": ", fp); ol_json_number(fp, rep.ref_Gamma_N);
                fputs(",\n  \"closure_residual_Gamma_N\": ", fp); ol_json_number(fp, rep.closure_residual_Gamma_N);
                fputs(",\n  \"sum_L_mc\": ", fp); ol_json_number(fp, rep.sum_L_mc);
                fputs(",\n  \"species\": [\n", fp);
                for (int32_t k = 0; k < rep.n_species && k < AIM_MC_MAX_SPECIES; ++k) {
                    fprintf(fp, "    {\"symbol\": \"%s\", \"sum_N\": ",
                            (k < dctx->n_species) ? dctx->species[k].symbol : "");
                    ol_json_number(fp, rep.sum_N_species[k]);
                    fputs(", \"ref_N\": ", fp); ol_json_number(fp, rep.ref_N_species[k]);
                    fputs(", \"sum_L\": ", fp); ol_json_number(fp, rep.sum_L_species[k]);
                    fprintf(fp, "}%s\n", (k + 1 < rep.n_species) ? "," : "");
                }
                fputs("  ],\n  \"basins\": [\n", fp);
                for (int32_t b = 0; b < rep.n_basins; ++b) {
                    const aim_mc_basin_result *br = &basins[b];
                    fprintf(fp, "    {\"basin\": %d, \"atom_index\": %d, \"attractor_index\": %d, \"converged\": %d, "
                                "\"selector_tier\": %d, \"attractor_xyz\": [%.15g, %.15g, %.15g],\n"
                                "     \"Gamma_N\": ",
                            (int)b, (int)br->atom_index, (int)br->attractor_index, (int)br->converged,
                            (int)br->selector_tier, br->attractor_xyz[0], br->attractor_xyz[1], br->attractor_xyz[2]);
                    ol_json_number(fp, br->Gamma_N);
                    fputs(", \"volume\": ", fp); ol_json_number(fp, br->volume);
                    fputs(", \"G_mc\": ", fp); ol_json_number(fp, br->G_mc);
                    fputs(", \"K_mc\": ", fp); ol_json_number(fp, br->K_mc);
                    fputs(", \"L_mc\": ", fp); ol_json_number(fp, br->L_mc);
                    fputs(", \"component_sum_N_diff\": ", fp); ol_json_number(fp, br->component_sum_N_diff);
                    fputs(",\n     \"species\": [", fp);
                    for (int32_t k = 0; k < br->n_species && k < AIM_MC_MAX_SPECIES; ++k) {
                        const aim_mc_species_basin *sb = &br->species[k];
                        fprintf(fp, "%s{\"symbol\": \"%s\", \"N_s\": ", k ? ", " : "", sb->symbol);
                        ol_json_number(fp, sb->N_s);
                        fputs(", \"Gamma_N_s\": ", fp); ol_json_number(fp, sb->Gamma_N_s);
                        fputs(", \"G_s\": ", fp); ol_json_number(fp, sb->G_s);
                        fputs(", \"K_s\": ", fp); ol_json_number(fp, sb->K_s);
                        fputs(", \"L_s\": ", fp); ol_json_number(fp, sb->L_s);
                        fputs("}", fp);
                    }
                    fprintf(fp, "]}%s\n", (b + 1 < rep.n_basins) ? "," : "");
                }
                fputs("  ]\n}\n", fp);
                fclose(fp);
            }
        }
    } else if (st == OL_AIM_REFUSED) {
        ol_json_refusal(out_json_path, dctx, nucleus_gap_out);
    } else {
        ol_json_failure(out_json_path, st, "aim_mc_integrate_basins");
    }

    free(basins);
    aim_mc_state_destroy(mc);
    if (wfn) aim_wfn_destroy(wfn);
    aim_ctx_destroy(actx);
    return st;
#endif
}
