/* Copyright (C) 2026 Eric Brown */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef OPENLOWDIN_ENABLE_AIM_DIRECT
#  include "aim.h"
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
    const double *e_mo_prim_c)
{
    ol_direct_ctx *ctx = (ol_direct_ctx *)calloc(1u, sizeof(ol_direct_ctx));
    if (!ctx) return NULL;

    if (n_atoms > 0 && atomic_Z && atom_xyz) {
        size_t na = (size_t)n_atoms;
        ctx->n_atoms = n_atoms;
        ctx->atomic_Z = (double *)ol_d_dup(atomic_Z, na * sizeof(double));
        ctx->atom_xyz = (double *)ol_d_dup(atom_xyz, 3u * na * sizeof(double));
        if (!ctx->atomic_Z || !ctx->atom_xyz) goto fail;
    }

    if (has_electrons && n_e_prims > 0 && n_e_mo > 0 &&
        e_prim_ctr_1based && e_prim_lxyz && e_prim_exp && e_mo_occ && e_mo_prim_c) {
        size_t np = (size_t)n_e_prims;
        size_t nm = (size_t)n_e_mo;
        ctx->has_electrons = 1;
        ctx->n_e_prims = n_e_prims;
        ctx->e_ctr0 = (int32_t *)malloc(np * sizeof(int32_t));
        ctx->e_lxyz = (int32_t *)ol_d_dup(e_prim_lxyz, 3u * np * sizeof(int32_t));
        ctx->e_exp = (double *)ol_d_dup(e_prim_exp, np * sizeof(double));
        ctx->n_e_mo = n_e_mo;
        ctx->e_mo_occ = (double *)ol_d_dup(e_mo_occ, nm * sizeof(double));
        ctx->e_mo_coeffs = (double *)ol_d_dup(e_mo_prim_c, nm * np * sizeof(double));
        if (!ctx->e_ctr0 || !ctx->e_lxyz || !ctx->e_exp ||
            !ctx->e_mo_occ || !ctx->e_mo_coeffs) {
            goto fail;
        }
        for (int32_t i = 0; i < n_e_prims; ++i) {
            int32_t c0 = e_prim_ctr_1based[i] - 1;
            ctx->e_ctr0[i] = (c0 >= 0) ? c0 : 0;
        }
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
    if (!ctx || n_prims <= 0 || !prim_xyz || !prim_keith_types || !prim_exp) return -1;

    if (ctx->n_species >= ctx->cap_species) {
        int32_t new_cap = (ctx->cap_species > 0) ? ctx->cap_species * 2 : 8;
        ol_direct_species *arr = (ol_direct_species *)realloc(
            ctx->species, (size_t)new_cap * sizeof(ol_direct_species));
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
    sp->coord_bohr = (double *)ol_d_dup(prim_xyz, 3u * np * sizeof(double));
    sp->keith_types = (int32_t *)ol_d_dup(prim_keith_types, np * sizeof(int32_t));
    sp->exponents = (double *)ol_d_dup(prim_exp, np * sizeof(double));
    if (!sp->coord_bohr || !sp->keith_types || !sp->exponents) goto fail_sp;

    if (n_orb > 0 && mo_occ && mo_prim_c) {
        size_t no = (size_t)n_orb;
        sp->n_orb = n_orb;
        sp->occ = (double *)ol_d_dup(mo_occ, no * sizeof(double));
        sp->orb_coeffs = (double *)ol_d_dup(mo_prim_c, no * np * sizeof(double));
        if (!sp->occ || !sp->orb_coeffs) goto fail_sp;
    }

    if (has_ea_2rdm && ea_n_e_orb > 0 && ea_n_sp_orb > 0 && gamma_ea) {
        size_t ne2 = (size_t)ea_n_e_orb * (size_t)ea_n_e_orb;
        size_t na2 = (size_t)ea_n_sp_orb * (size_t)ea_n_sp_orb;
        sp->has_ea_2rdm = 1;
        sp->ea_n_e_orb = ea_n_e_orb;
        sp->ea_n_sp_orb = ea_n_sp_orb;
        sp->gamma_ea = (double *)ol_d_dup(gamma_ea, ne2 * na2 * sizeof(double));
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
    free(ctx);
}

int32_t openlowdin_aim_direct_integrate(
    void *ctx_ptr, const char *out_json_path, int32_t *n_basins_out, double *sum_gamma_n_out)
{
    if (n_basins_out) *n_basins_out = 0;
    if (sum_gamma_n_out) *sum_gamma_n_out = 0.0;

#ifndef OPENLOWDIN_ENABLE_AIM_DIRECT
    (void)ctx_ptr;
    (void)out_json_path;
    return -1;
#else
    const ol_direct_ctx *dctx = (const ol_direct_ctx *)ctx_ptr;
    if (!dctx) return -1;

    aim_ctx *actx = aim_ctx_create(AIM_EXEC_OPENMP, 0);
    if (!actx) return -2;

    int32_t st = AIM_OK;
    aim_wfn *wfn = NULL;
    aim_mc_state *mc = aim_mc_state_create("body_frame", AIM_MC_NORM_PARTICLE_COUNTING, &st);
    if (!mc || st != AIM_OK) {
        if (mc) aim_mc_state_destroy(mc);
        aim_ctx_destroy(actx);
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
            return (st != AIM_OK) ? st : -4;
        }
        st = aim_mc_state_attach_electrons_wfn(mc, wfn);
        if (st != AIM_OK) {
            aim_mc_state_destroy(mc);
            aim_wfn_destroy(wfn);
            aim_ctx_destroy(actx);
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
            return st;
        }
        if (sp->has_ea_2rdm && sp->gamma_ea) {
            st = aim_mc_state_set_species_ea_2rdm(
                mc, s, sp->ea_n_e_orb, sp->ea_n_sp_orb, sp->gamma_ea);
            if (st != AIM_OK) {
                aim_mc_state_destroy(mc);
                if (wfn) aim_wfn_destroy(wfn);
                aim_ctx_destroy(actx);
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
    if (st == AIM_OK || st == AIM_ERR_CONVERGE) {
        if (n_basins_out) *n_basins_out = rep.n_basins;
        if (sum_gamma_n_out) *sum_gamma_n_out = rep.sum_Gamma_N;
        if (out_json_path && *out_json_path) {
            FILE *fp = fopen(out_json_path, "w");
            if (fp) {
                fprintf(fp,
                        "{\n"
                        "  \"status\": %d,\n"
                        "  \"n_basins\": %d,\n"
                        "  \"n_species\": %d,\n"
                        "  \"n_sample_points\": %d,\n"
                        "  \"sum_Gamma_N\": %.15g,\n"
                        "  \"ref_Gamma_N\": %.15g,\n"
                        "  \"closure_residual_Gamma_N\": %.15g,\n"
                        "  \"sum_L_mc\": %.15g,\n"
                        "  \"basins\": [\n",
                        (int)st, (int)rep.n_basins, (int)rep.n_species, (int)rep.n_sample_points,
                        rep.sum_Gamma_N, rep.ref_Gamma_N, rep.closure_residual_Gamma_N,
                        rep.sum_L_mc);
                for (int32_t b = 0; b < rep.n_basins; ++b) {
                    const aim_mc_basin_result *br = &basins[b];
                    fprintf(fp,
                            "    {\"basin\": %d, \"atom_index\": %d, \"Gamma_N\": %.15g, \"L_mc\": %.15g, \"volume\": %.15g}%s\n",
                            (int)b, (int)br->atom_index, br->Gamma_N, br->L_mc, br->volume,
                            (b + 1 < rep.n_basins) ? "," : "");
                }
                fprintf(fp, "  ]\n}\n");
                fclose(fp);
            }
        }
    }

    free(basins);
    aim_mc_state_destroy(mc);
    if (wfn) aim_wfn_destroy(wfn);
    aim_ctx_destroy(actx);
    return st;
#endif
}
