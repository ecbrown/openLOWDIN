/* Copyright (C) 2026 Eric C. Brown
 * Part of openLOWDIN; distributed under the GNU General Public License, version 3 (see LICENSE). */

#define _POSIX_C_SOURCE 200809L

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_H5_ENABLED
#  include <hdf5.h>
#  include <pthread.h>
#  include <unistd.h>
#endif

#ifndef AIM_C_AU
#  define AIM_C_AU 137.035999084
#endif

typedef struct ol_basis_archive {
    int32_t  n_records;
    int32_t  n_primitives;
    int32_t *center0;
    int32_t *angular_momentum;
    int32_t *is_cartesian;
    int32_t *group_index;
    int32_t *coefficients_are_normalized;
    int32_t *primitive_offsets;
    double  *exponents;
    double  *contraction_coefficients;
} ol_basis_archive;

typedef struct ol_species_rec {
    char     symbol[32];
    char     statistics[32];
    double   mass_me;
    double   charge;
    double   spin;
    double   n_particles;
    int32_t  n_prims;
    double  *coord_bohr;  /* [n_prims * 3] */
    int32_t *lx;          /* [n_prims] */
    int32_t *ly;          /* [n_prims] */
    int32_t *lz;          /* [n_prims] */
    double  *exponents;   /* [n_prims] */
    ol_basis_archive basis;
    int32_t  n_orb;
    double  *occ;         /* [n_orb] */
    double  *orb_coeffs;  /* [n_orb * n_prims] */
    int32_t  has_ea_2rdm;
    int32_t  ea_n_e_orb;
    int32_t  ea_n_sp_orb;
    double  *gamma_ea;    /* [ea_n_e_orb^2 * ea_n_sp_orb^2] */
} ol_species_rec;

typedef struct ol_rdm_state_rec {
    int64_t state_id;
    int64_t native_root;
    int32_t has_native_root;
    int32_t root_index_base;
    int32_t root_resolved;
    int32_t has_ensemble_id;
    int64_t ensemble_id;
    int32_t has_ensemble_member;
    int32_t ensemble_member;
    int32_t has_multiplicity;
    int32_t multiplicity;
    int32_t has_spin_projection;
    double spin_projection;
    int32_t has_energy;
    double energy;
    int32_t has_ensemble_weight;
    double ensemble_weight;
    int32_t solved;
    int32_t converged;
    int32_t selected;
    char producer[64];
    char method[64];
    char symmetry[64];
    char spin_sector[64];
    char label[128];
    char ensemble_label[128];
    char data_status[256];
} ol_rdm_state_rec;

typedef struct ol_rdm_link_rec {
    int64_t state_id;
    int64_t record_id;
    int64_t rank;
    int32_t wfx_ordinal;
    char density_kind[64];
    char storage[32];
} ol_rdm_link_rec;

typedef struct ol_rdm_basis_root_rec {
    char basis_id[128];
    int64_t n_functions;
} ol_rdm_basis_root_rec;

typedef struct ol_rdm_axis_rec {
    int64_t dimension;
    char species[64];
    char basis_id[128];
    char spin_component[32];
} ol_rdm_axis_rec;

typedef struct ol_rdm_tensor_rec {
    int64_t record_id;
    int64_t state_id;
    int64_t rank;
    int64_t n_axes;
    int64_t value_count;
    ol_rdm_axis_rec axes[4];
    int32_t has_source_axis_permutation;
    int64_t source_axis_permutation[4];
    int32_t has_imag;
    int32_t has_trace;
    int32_t has_expected_trace;
    int32_t trace_verified;
    double trace_tolerance;
    double trace_real;
    double trace_imag;
    double expected_trace_real;
    double expected_trace_imag;
    char density_kind[64];
    char normalization[32];
    char basis_scope[32];
    char representation[64];
    char index_convention[64];
    char source_index_convention[96];
    char metric_convention[32];
    char label[128];
    double *real_values;
} ol_rdm_tensor_rec;

typedef struct ol_kv_rec {
    char key[64];
    char value[512];
} ol_kv_rec;

typedef struct ol_op_species_rec {
    int32_t index;
    char    symbol[32];
    char    kind[32];
    double  mass_me;
    double  charge;
    double  spin;
    char    statistics[16];
    double  n_particles;
    char    spin_sector[32];
    int32_t n_alpha;
    int32_t n_beta;
    int32_t n_ref;
    int32_t *ref_centres;
} ol_op_species_rec;

typedef struct ol_energy_component_rec {
    char   cls[32];
    char   species_a[32];
    char   species_b[32];
    double value;
} ol_energy_component_rec;

typedef struct ol_rdm_coverage_rec {
    int64_t state_id;
    int64_t rank;
    int64_t species_count;
    char species_by_leg[3][64];
    char density_kind[64];
    char status[32];
    char reason[192];
} ol_rdm_coverage_rec;

typedef struct ol_aim_h5_doc {
    char     title[256];
    char     model[128];
    double   energy_hartree;
    double   virial_ratio;
    double   net_charge;
    double   n_electrons;
    int32_t  n_alpha;
    int32_t  n_beta;
    int32_t  multiplicity;
    int32_t  xc_tier;
    int32_t  pair_density_unavailable;
    int32_t  no_exchange;

    int32_t  n_atoms;
    double  *atomic_numbers;  /* [n_atoms] */
    double  *nuclear_charges; /* [n_atoms] */
    double  *atom_xyz;        /* [n_atoms * 3] */

    int32_t  has_electrons;
    int32_t  n_e_prims;
    int32_t *e_ctr0;          /* [n_e_prims] */
    int32_t *e_lx;            /* [n_e_prims] */
    int32_t *e_ly;            /* [n_e_prims] */
    int32_t *e_lz;            /* [n_e_prims] */
    double  *e_exp;           /* [n_e_prims] */
    ol_basis_archive e_basis;
    int32_t separate_e_spin_shells;
    ol_basis_archive e_beta_basis;

    int32_t  n_e_mo;
    double  *e_mo_occ;        /* [n_e_mo] */
    double  *e_mo_energy;     /* [n_e_mo] */
    int32_t *e_mo_spin;       /* [n_e_mo] */
    double  *e_mo_coeffs;     /* [n_e_mo * n_e_prims] */

    int32_t  has_e_state_1rdm;
    int32_t  e_state_1rdm_dimension;
    int32_t  e_state_1rdm_index;
    char     e_state_1rdm_kind[32];
    double  *e_state_1rdm;        /* [dimension * dimension], row-major */

    int32_t  has_e_active_2rdm;
    int32_t  n_e_active;
    double  *e_active_rdm2;   /* [n_e_active^4], row-major */

    int32_t  n_species;
    int32_t  cap_species;
    ol_species_rec *species;

    int32_t rdm_state_count;
    int32_t cap_rdm_states;
    ol_rdm_state_rec *rdm_states;
    int32_t rdm_link_count;
    int32_t cap_rdm_links;
    ol_rdm_link_rec *rdm_links;
    int32_t rdm_basis_root_count;
    int32_t cap_rdm_basis_roots;
    ol_rdm_basis_root_rec *rdm_basis_roots;
    int32_t rdm_tensor_count;
    int32_t cap_rdm_tensors;
    ol_rdm_tensor_rec *rdm_tensors;
    int32_t rdm_coverage_count;
    int32_t cap_rdm_coverage;
    ol_rdm_coverage_rec *rdm_coverage;

    /* proposed layout AIM-MC-EXPORT-1: operator record, reference centres, energy ledger */
    int32_t n_kv;
    int32_t cap_kv;
    ol_kv_rec *kv;
    int32_t n_op_species;
    int32_t cap_op_species;
    ol_op_species_rec *op_species;
    int32_t n_ref_centres;
    int32_t *ref_centre;
    int32_t *ref_species;
    int32_t *ref_particle;
    int32_t n_terms;
    char    terms_state[32];
    char    terms_identity[256];
    char   (*term_names)[32];
    double *term_values;
    int32_t n_components;
    char    comp_state[32];
    char    comp_identity[256];
    ol_energy_component_rec *components;
} ol_aim_h5_doc;

static void ol_copy_cstr(char *dst, size_t cap, const char *src, const char *fallback)
{
    const char *s = (src && *src) ? src : (fallback ? fallback : "");
    size_t n = strlen(s);
    if (n >= cap) n = cap - 1u;
    memcpy(dst, s, n);
    dst[n] = '\0';
}

static void *ol_dup_bytes(const void *src, size_t nbytes)
{
    if (nbytes == 0) return NULL;
    void *p = malloc(nbytes);
    if (p && src) memcpy(p, src, nbytes);
    return p;
}

static int ol_reserve_array(void **items, int32_t *capacity, int32_t needed, size_t item_size)
{
    if (!items || !capacity || needed < 0 || item_size == 0u) return 0;
    if (needed <= *capacity) return 1;
    int32_t grown = *capacity > 0 ? *capacity : 8;
    while (grown < needed) {
        if (grown > INT32_MAX / 2) { grown = needed; break; }
        grown *= 2;
    }
    if ((size_t)grown > SIZE_MAX / item_size) return 0;
    void *replacement = realloc(*items, (size_t)grown * item_size);
    if (!replacement) return 0;
    *items = replacement;
    *capacity = grown;
    return 1;
}

static int ol_rdm_state_index(const ol_aim_h5_doc *doc, int64_t state_id)
{
    if (!doc || state_id < 0) return -1;
    for (int32_t i = 0; i < doc->rdm_state_count; ++i)
        if (doc->rdm_states[i].state_id == state_id) return i;
    return -1;
}

static int ol_rdm_basis_functions(const ol_aim_h5_doc *doc, const char *basis_id, int64_t *n_functions)
{
    if (!doc || !basis_id || !*basis_id || !n_functions) return 0;
    for (int32_t i = 0; i < doc->rdm_basis_root_count; ++i) {
        if (strcmp(doc->rdm_basis_roots[i].basis_id, basis_id) == 0) {
            *n_functions = doc->rdm_basis_roots[i].n_functions;
            return 1;
        }
    }
    return 0;
}

static void ol_basis_archive_destroy(ol_basis_archive *basis)
{
    if (!basis) return;
    free(basis->center0);
    free(basis->angular_momentum);
    free(basis->is_cartesian);
    free(basis->group_index);
    free(basis->coefficients_are_normalized);
    free(basis->primitive_offsets);
    free(basis->exponents);
    free(basis->contraction_coefficients);
    memset(basis, 0, sizeof(*basis));
}

static int ol_basis_archive_copy(
    ol_basis_archive *basis,
    int32_t n_records,
    int32_t n_primitives,
    const int32_t *center_1based,
    const int32_t *angular_momentum,
    const int32_t *is_cartesian,
    const int32_t *group_index,
    const int32_t *coefficients_are_normalized,
    const int32_t *primitive_offsets,
    const double *exponents,
    const double *contraction_coefficients,
    int32_t center_limit)
{
    if (!basis || n_records < 0 || n_primitives < 0) return 0;
    if (n_records == 0) return n_primitives == 0;
    if (n_primitives <= 0 || !center_1based || !angular_momentum || !is_cartesian || !group_index ||
        !coefficients_are_normalized || !primitive_offsets || !exponents || !contraction_coefficients ||
        center_limit <= 0 || (size_t)n_records + 1u > SIZE_MAX / sizeof(int32_t) ||
        (size_t)n_records > SIZE_MAX / sizeof(int32_t) ||
        (size_t)n_primitives > SIZE_MAX / sizeof(double)) return 0;
    if (primitive_offsets[0] != 0 || primitive_offsets[n_records] != n_primitives) return 0;

    size_t ns = (size_t)n_records, np = (size_t)n_primitives;
    basis->center0 = (int32_t *)malloc(ns * sizeof(*basis->center0));
    basis->angular_momentum = (int32_t *)ol_dup_bytes(angular_momentum, ns * sizeof(*basis->angular_momentum));
    basis->is_cartesian = (int32_t *)ol_dup_bytes(is_cartesian, ns * sizeof(*basis->is_cartesian));
    basis->group_index = (int32_t *)ol_dup_bytes(group_index, ns * sizeof(*basis->group_index));
    basis->coefficients_are_normalized =
        (int32_t *)ol_dup_bytes(coefficients_are_normalized, ns * sizeof(*basis->coefficients_are_normalized));
    basis->primitive_offsets = (int32_t *)ol_dup_bytes(primitive_offsets, (ns + 1u) * sizeof(*basis->primitive_offsets));
    basis->exponents = (double *)ol_dup_bytes(exponents, np * sizeof(*basis->exponents));
    basis->contraction_coefficients =
        (double *)ol_dup_bytes(contraction_coefficients, np * sizeof(*basis->contraction_coefficients));
    if (!basis->center0 || !basis->angular_momentum || !basis->is_cartesian || !basis->group_index ||
        !basis->coefficients_are_normalized || !basis->primitive_offsets || !basis->exponents ||
        !basis->contraction_coefficients) goto fail;

    for (int32_t i = 0; i < n_records; ++i) {
        int32_t p0 = primitive_offsets[i], p1 = primitive_offsets[i + 1];
        if (center_1based[i] <= 0 || center_1based[i] > center_limit ||
            angular_momentum[i] < 0 || (is_cartesian[i] != 0 && is_cartesian[i] != 1) ||
            group_index[i] < 0 || (coefficients_are_normalized[i] != 0 && coefficients_are_normalized[i] != 1) ||
            p0 < 0 || p1 <= p0 || p1 > n_primitives) goto fail;
        basis->center0[i] = center_1based[i] - 1;
    }
    for (int32_t p = 0; p < n_primitives; ++p) {
        if (!isfinite(exponents[p]) || exponents[p] <= 0.0 || !isfinite(contraction_coefficients[p])) goto fail;
    }
    for (int32_t i = 0; i < n_records; ++i) {
        int32_t p0 = primitive_offsets[i], p1 = primitive_offsets[i + 1];
        for (int32_t j = 0; j < i; ++j) {
            if (group_index[j] != group_index[i]) continue;
            int32_t q0 = primitive_offsets[j], q1 = primitive_offsets[j + 1];
            if (basis->center0[j] != basis->center0[i] || angular_momentum[j] != angular_momentum[i] ||
                is_cartesian[j] != is_cartesian[i] ||
                coefficients_are_normalized[j] != coefficients_are_normalized[i] ||
                p1 - p0 != q1 - q0) goto fail;
            for (int32_t p = 0; p < p1 - p0; ++p) {
                if (exponents[p0 + p] != exponents[q0 + p]) goto fail;
            }
        }
    }
    basis->n_records = n_records;
    basis->n_primitives = n_primitives;
    return 1;

fail:
    ol_basis_archive_destroy(basis);
    return 0;
}

void *openlowdin_aim_h5_doc_create(
    const char *title,
    const char *model,
    double energy_hartree,
    double virial_ratio,
    double net_charge,
    double n_electrons,
    int32_t n_alpha,
    int32_t n_beta,
    int32_t multiplicity,
    int32_t xc_tier,
    int32_t pair_density_unavailable,
    int32_t no_exchange,
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t has_electrons,
    int32_t n_e_prims,
    const int32_t *e_prim_ctr_1based,
    const int32_t *e_prim_lxyz,
    const double *e_prim_exp,
    int32_t n_e_shell_records,
    int32_t n_e_shell_primitives,
    const int32_t *e_shell_center_1based,
    const int32_t *e_shell_angular_momentum,
    const int32_t *e_shell_is_cartesian,
    const int32_t *e_shell_group_index,
    const int32_t *e_shell_coefficients_are_normalized,
    const int32_t *e_shell_primitive_offsets,
    const double *e_shell_exponents,
    const double *e_shell_contraction_coefficients,
    int32_t separate_e_spin_shells,
    int32_t n_e_beta_shell_records,
    int32_t n_e_beta_shell_primitives,
    const int32_t *e_beta_shell_center_1based,
    const int32_t *e_beta_shell_angular_momentum,
    const int32_t *e_beta_shell_is_cartesian,
    const int32_t *e_beta_shell_group_index,
    const int32_t *e_beta_shell_coefficients_are_normalized,
    const int32_t *e_beta_shell_primitive_offsets,
    const double *e_beta_shell_exponents,
    const double *e_beta_shell_contraction_coefficients,
    int32_t n_e_mo,
    const double *e_mo_occ,
    const double *e_mo_energy,
    const int32_t *e_mo_spin,
    const double *e_mo_prim_c)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)calloc(1u, sizeof(ol_aim_h5_doc));
    if (!doc) return NULL;

    ol_copy_cstr(doc->title, sizeof(doc->title), title, "openLOWDIN APMO Wavefunction");
    ol_copy_cstr(doc->model, sizeof(doc->model), model, "APMO-HF");
    doc->energy_hartree = energy_hartree;
    doc->virial_ratio = virial_ratio;
    doc->net_charge = net_charge;
    doc->n_electrons = n_electrons;
    doc->n_alpha = n_alpha;
    doc->n_beta = n_beta;
    doc->multiplicity = multiplicity;
    doc->xc_tier = xc_tier;
    doc->pair_density_unavailable = pair_density_unavailable ? 1 : 0;
    doc->no_exchange = no_exchange ? 1 : 0;

    if (n_atoms > 0 && atomic_Z && atom_xyz) {
        size_t na = (size_t)n_atoms;
        if (na > SIZE_MAX / (3u * sizeof(double))) goto fail;
        doc->n_atoms = n_atoms;
        doc->atomic_numbers = (double *)malloc(na * sizeof(double));
        doc->nuclear_charges = (double *)ol_dup_bytes(atomic_Z, na * sizeof(double));
        doc->atom_xyz = (double *)ol_dup_bytes(atom_xyz, 3u * na * sizeof(double));
        if (!doc->atomic_numbers || !doc->nuclear_charges || !doc->atom_xyz) {
            goto fail;
        }
        for (int32_t a = 0; a < n_atoms; ++a) {
            doc->atomic_numbers[a] = floor(atomic_Z[a] + 0.5);
        }
    }

    if (has_electrons && n_e_prims > 0 && n_e_mo > 0 &&
        e_prim_ctr_1based && e_prim_lxyz && e_prim_exp &&
        e_mo_occ && e_mo_energy && e_mo_spin && e_mo_prim_c) {
        size_t np = (size_t)n_e_prims;
        size_t nm = (size_t)n_e_mo;
        if (np > SIZE_MAX / (3u * sizeof(int32_t)) || nm > SIZE_MAX / 16u ||
            nm > SIZE_MAX / sizeof(double) / np) goto fail;
        doc->has_electrons = 1;
        doc->n_e_prims = n_e_prims;
        doc->e_ctr0 = (int32_t *)malloc(np * sizeof(int32_t));
        doc->e_lx = (int32_t *)malloc(np * sizeof(int32_t));
        doc->e_ly = (int32_t *)malloc(np * sizeof(int32_t));
        doc->e_lz = (int32_t *)malloc(np * sizeof(int32_t));
        doc->e_exp = (double *)ol_dup_bytes(e_prim_exp, np * sizeof(double));
        doc->n_e_mo = n_e_mo;
        doc->e_mo_occ = (double *)ol_dup_bytes(e_mo_occ, nm * sizeof(double));
        doc->e_mo_energy = (double *)ol_dup_bytes(e_mo_energy, nm * sizeof(double));
        doc->e_mo_spin = (int32_t *)ol_dup_bytes(e_mo_spin, nm * sizeof(int32_t));
        doc->e_mo_coeffs = (double *)ol_dup_bytes(e_mo_prim_c, nm * np * sizeof(double));
        if (!doc->e_ctr0 || !doc->e_lx || !doc->e_ly || !doc->e_lz || !doc->e_exp ||
            !doc->e_mo_occ || !doc->e_mo_energy || !doc->e_mo_spin || !doc->e_mo_coeffs) {
            goto fail;
        }
        for (int32_t i = 0; i < n_e_prims; ++i) {
            if (e_prim_ctr_1based[i] <= 0 || e_prim_ctr_1based[i] > n_atoms) goto fail;
            doc->e_ctr0[i] = e_prim_ctr_1based[i] - 1;
            doc->e_lx[i] = e_prim_lxyz[3u * (size_t)i + 0];
            doc->e_ly[i] = e_prim_lxyz[3u * (size_t)i + 1];
            doc->e_lz[i] = e_prim_lxyz[3u * (size_t)i + 2];
        }
    }
    if ((n_e_shell_records > 0 || n_e_shell_primitives > 0) && !doc->has_electrons) goto fail;
    if (!ol_basis_archive_copy(&doc->e_basis, n_e_shell_records, n_e_shell_primitives,
                               e_shell_center_1based, e_shell_angular_momentum, e_shell_is_cartesian,
                               e_shell_group_index, e_shell_coefficients_are_normalized,
                               e_shell_primitive_offsets, e_shell_exponents,
                               e_shell_contraction_coefficients, n_atoms)) goto fail;
    if ((separate_e_spin_shells != 0 && separate_e_spin_shells != 1) ||
        n_e_beta_shell_records < 0 || n_e_beta_shell_primitives < 0 ||
        ((n_e_beta_shell_records > 0 || n_e_beta_shell_primitives > 0) && !separate_e_spin_shells)) goto fail;
    doc->separate_e_spin_shells = separate_e_spin_shells;
    if (separate_e_spin_shells) {
        if (!doc->has_electrons || n_e_beta_shell_records <= 0 || n_e_beta_shell_primitives <= 0 ||
            n_e_shell_records <= 0 || n_e_shell_primitives <= 0) goto fail;
        if (!ol_basis_archive_copy(&doc->e_beta_basis, n_e_beta_shell_records, n_e_beta_shell_primitives,
                                   e_beta_shell_center_1based, e_beta_shell_angular_momentum,
                                   e_beta_shell_is_cartesian, e_beta_shell_group_index,
                                   e_beta_shell_coefficients_are_normalized, e_beta_shell_primitive_offsets,
                                   e_beta_shell_exponents, e_beta_shell_contraction_coefficients, n_atoms)) goto fail;
    }

    return doc;

fail:
    free(doc->atomic_numbers);
    free(doc->nuclear_charges);
    free(doc->atom_xyz);
    free(doc->e_ctr0);
    free(doc->e_lx);
    free(doc->e_ly);
    free(doc->e_lz);
    free(doc->e_exp);
    free(doc->e_mo_occ);
    free(doc->e_mo_energy);
    free(doc->e_mo_spin);
    free(doc->e_mo_coeffs);
    ol_basis_archive_destroy(&doc->e_basis);
    ol_basis_archive_destroy(&doc->e_beta_basis);
    free(doc);
    return NULL;
}

int32_t openlowdin_aim_h5_doc_set_active_2rdm(
    void *doc_ptr, int32_t n_active, const double *rdm2)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    size_t n, n2, n4;
    double *copy;
    if (!doc || !doc->has_electrons || n_active <= 0 || n_active > 64 ||
        n_active != doc->n_e_mo || !rdm2) return -1;
    n = (size_t)n_active;
    if (n > SIZE_MAX / n) return -1;
    n2 = n * n;
    if (n2 > SIZE_MAX / n2 || n2 * n2 > SIZE_MAX / sizeof(double)) return -1;
    n4 = n2 * n2;
    for (size_t i = 0; i < n4; ++i) {
        if (!isfinite(rdm2[i])) return -1;
    }
    copy = (double *)ol_dup_bytes(rdm2, n4 * sizeof(double));
    if (!copy) return -2;
    free(doc->e_active_rdm2);
    doc->e_active_rdm2 = copy;
    doc->n_e_active = n_active;
    doc->has_e_active_2rdm = 1;
    return 0;
}

int32_t openlowdin_aim_h5_doc_set_state_1rdm(
    void *doc_ptr, int32_t dimension, int32_t state_index, const char *kind, const double *rdm1)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    size_t n, n2;
    double *copy;
    if (!doc || !doc->has_electrons || dimension <= 0 || dimension > 64 ||
        dimension != doc->n_e_mo || state_index < 0 || !kind || strcmp(kind, "CI_UNRELAXED") != 0 || !rdm1) {
        return -1;
    }
    n = (size_t)dimension;
    if (n > SIZE_MAX / n || n * n > SIZE_MAX / sizeof(double)) return -1;
    n2 = n * n;
    for (size_t i = 0; i < n2; ++i) {
        if (!isfinite(rdm1[i])) return -1;
    }
    copy = (double *)ol_dup_bytes(rdm1, n2 * sizeof(double));
    if (!copy) return -2;
    free(doc->e_state_1rdm);
    doc->e_state_1rdm = copy;
    doc->e_state_1rdm_dimension = dimension;
    doc->e_state_1rdm_index = state_index;
    ol_copy_cstr(doc->e_state_1rdm_kind, sizeof(doc->e_state_1rdm_kind), kind, "CI_UNRELAXED");
    doc->has_e_state_1rdm = 1;
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_rdm_state(
    void *doc_ptr, int64_t state_id, int32_t has_native_root, int64_t native_root,
    int32_t root_index_base, int32_t root_resolved,
    int32_t has_ensemble_id, int64_t ensemble_id, int32_t has_ensemble_member, int32_t ensemble_member,
    int32_t has_multiplicity, int32_t multiplicity, int32_t has_spin_projection, double spin_projection,
    int32_t has_energy, double energy, int32_t has_ensemble_weight, double ensemble_weight,
    int32_t solved, int32_t converged, int32_t selected, const char *producer, const char *method,
    const char *symmetry, const char *spin_sector, const char *label, const char *ensemble_label,
    const char *data_status)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || state_id < 0 || (has_native_root != 0 && has_native_root != 1) ||
        (has_native_root && native_root < root_index_base) || (!has_native_root && native_root != -1) ||
        (root_resolved && !has_native_root) ||
        (root_index_base != 0 && root_index_base != 1) ||
        (root_resolved != 0 && root_resolved != 1) ||
        (has_ensemble_id != 0 && has_ensemble_id != 1) ||
        (has_ensemble_member != 0 && has_ensemble_member != 1) ||
        (ensemble_member != 0 && ensemble_member != 1) ||
        (has_multiplicity != 0 && has_multiplicity != 1) || multiplicity < 0 ||
        (has_spin_projection != 0 && has_spin_projection != 1) ||
        (has_energy != 0 && has_energy != 1) || !isfinite(energy) ||
        (has_ensemble_weight != 0 && has_ensemble_weight != 1) || !isfinite(ensemble_weight) ||
        ensemble_weight < 0.0 || (solved != 0 && solved != 1) ||
        (converged != 0 && converged != 1) || (selected != 0 && selected != 1) ||
        (converged && !solved) || (selected && !solved) ||
        (has_spin_projection && !isfinite(spin_projection)) ||
        (has_multiplicity && multiplicity < 1) ||
        (ensemble_member && !has_ensemble_member) ||
        (has_ensemble_member && ensemble_member && !has_ensemble_id) ||
        (has_ensemble_id && (!has_ensemble_member || !ensemble_member)) ||
        (has_ensemble_weight && (!has_ensemble_member || !ensemble_member)) ||
        (has_ensemble_id && ensemble_id < 0) || ol_rdm_state_index(doc, state_id) >= 0) return -1;
    if (selected) {
        for (int32_t i = 0; i < doc->rdm_state_count; ++i)
            if (doc->rdm_states[i].selected) return -1;
    }
    if (doc->rdm_state_count == INT32_MAX ||
        !ol_reserve_array((void **)&doc->rdm_states, &doc->cap_rdm_states,
                          doc->rdm_state_count + 1, sizeof(*doc->rdm_states))) return -2;
    ol_rdm_state_rec *state = &doc->rdm_states[doc->rdm_state_count];
    memset(state, 0, sizeof(*state));
    state->state_id = state_id;
    state->native_root = native_root;
    state->has_native_root = has_native_root;
    state->root_index_base = root_index_base;
    state->root_resolved = root_resolved;
    state->has_ensemble_id = has_ensemble_id;
    state->ensemble_id = ensemble_id;
    state->has_ensemble_member = has_ensemble_member;
    state->ensemble_member = ensemble_member;
    state->has_multiplicity = has_multiplicity;
    state->multiplicity = multiplicity;
    state->has_spin_projection = has_spin_projection;
    state->spin_projection = spin_projection;
    state->has_energy = has_energy;
    state->energy = energy;
    state->has_ensemble_weight = has_ensemble_weight;
    state->ensemble_weight = ensemble_weight;
    state->solved = solved;
    state->converged = converged;
    state->selected = selected;
    ol_copy_cstr(state->producer, sizeof(state->producer), producer, "");
    ol_copy_cstr(state->method, sizeof(state->method), method, "");
    ol_copy_cstr(state->symmetry, sizeof(state->symmetry), symmetry, "");
    ol_copy_cstr(state->spin_sector, sizeof(state->spin_sector), spin_sector, "");
    ol_copy_cstr(state->label, sizeof(state->label), label, "");
    ol_copy_cstr(state->ensemble_label, sizeof(state->ensemble_label), ensemble_label, "");
    ol_copy_cstr(state->data_status, sizeof(state->data_status), data_status, "");
    if (state->root_resolved && !state->symmetry[0]) return -1;
    ++doc->rdm_state_count;
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_rdm_link(
    void *doc_ptr, int64_t state_id, int64_t record_id, int64_t rank, int32_t wfx_ordinal,
    const char *density_kind, const char *storage)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || ol_rdm_state_index(doc, state_id) < 0 || record_id < -1 || rank <= 0 ||
        wfx_ordinal < 1 || !density_kind || !*density_kind || !storage || !*storage) return -1;
    int selected = 0;
    for (int32_t i = 0; i < doc->rdm_state_count; ++i)
        if (doc->rdm_states[i].state_id == state_id) selected = doc->rdm_states[i].selected;
    if (strcmp(storage, "PRIMARY_ORBITALS") == 0) {
        if (record_id != -1 || rank != 1 || wfx_ordinal != 1 ||
            strcmp(density_kind, "PRIMARY_ORBITALS") != 0 || !selected) return -1;
    } else if (strcmp(storage, "RDM_BLOCK") == 0) {
        const ol_rdm_tensor_rec *record = NULL;
        if (record_id < 0) return -1;
        for (int32_t i = 0; i < doc->rdm_tensor_count; ++i)
            if (doc->rdm_tensors[i].record_id == record_id) record = &doc->rdm_tensors[i];
        if (!record || record->state_id != state_id || record->rank != rank ||
            strcmp(record->density_kind, density_kind) != 0) return -1;
    } else if (strcmp(storage, "METADATA_ONLY") == 0) {
        if (record_id != -1) return -1;
    } else {
        return -1;
    }
    for (int32_t i = 0; i < doc->rdm_link_count; ++i) {
        const ol_rdm_link_rec *old = &doc->rdm_links[i];
        if (old->state_id == state_id && old->rank == rank && old->wfx_ordinal == wfx_ordinal &&
            strcmp(old->density_kind, density_kind) == 0 && strcmp(old->storage, storage) == 0) return -1;
    }
    if (doc->rdm_link_count == INT32_MAX ||
        !ol_reserve_array((void **)&doc->rdm_links, &doc->cap_rdm_links,
                          doc->rdm_link_count + 1, sizeof(*doc->rdm_links))) return -2;
    ol_rdm_link_rec *link = &doc->rdm_links[doc->rdm_link_count++];
    memset(link, 0, sizeof(*link));
    link->state_id = state_id;
    link->record_id = record_id;
    link->rank = rank;
    link->wfx_ordinal = wfx_ordinal;
    ol_copy_cstr(link->density_kind, sizeof(link->density_kind), density_kind, "PRIMARY_ORBITALS");
    ol_copy_cstr(link->storage, sizeof(link->storage), storage, "PRIMARY_ORBITALS");
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_rdm_basis_root(
    void *doc_ptr, const char *basis_id, int64_t n_functions)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || !basis_id || !*basis_id || n_functions <= 0 || doc->rdm_basis_root_count == INT32_MAX) return -1;
    for (int32_t i = 0; i < doc->rdm_basis_root_count; ++i)
        if (strcmp(doc->rdm_basis_roots[i].basis_id, basis_id) == 0) return -1;
    if (!ol_reserve_array((void **)&doc->rdm_basis_roots, &doc->cap_rdm_basis_roots,
                          doc->rdm_basis_root_count + 1, sizeof(*doc->rdm_basis_roots))) return -2;
    ol_rdm_basis_root_rec *root = &doc->rdm_basis_roots[doc->rdm_basis_root_count++];
    memset(root, 0, sizeof(*root));
    ol_copy_cstr(root->basis_id, sizeof(root->basis_id), basis_id, "");
    root->n_functions = n_functions;
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_rdm_tensor(
    void *doc_ptr, int64_t record_id, int64_t state_id, int64_t rank,
    const char *density_kind, const char *normalization, const char *basis_scope,
    const char *representation, const char *index_convention, const char *source_index_convention,
    const char *metric_convention, const char *label,
    const char *species0, const char *basis0, const char *spin0, int64_t dimension0,
    const char *species1, const char *basis1, const char *spin1, int64_t dimension1,
    const char *species2, const char *basis2, const char *spin2, int64_t dimension2,
    const char *species3, const char *basis3, const char *spin3, int64_t dimension3,
    int32_t has_source_axis_permutation, int64_t permutation0, int64_t permutation1,
    int64_t permutation2, int64_t permutation3, int64_t value_count, const double *real_values,
    int32_t has_trace, double trace_real, double trace_imag,
    int32_t has_expected_trace, double expected_trace_real, double expected_trace_imag,
    double trace_tolerance, int32_t trace_verified)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    const char *species[4] = {species0, species1, species2, species3};
    const char *basis[4] = {basis0, basis1, basis2, basis3};
    const char *spin[4] = {spin0, spin1, spin2, spin3};
    int64_t dimensions[4] = {dimension0, dimension1, dimension2, dimension3};
    int64_t permutation[4] = {permutation0, permutation1, permutation2, permutation3};
    if (!doc || record_id < 0 || state_id < 0 || ol_rdm_state_index(doc, state_id) < 0 ||
        (rank != 1 && rank != 2) || !density_kind || !*density_kind || !normalization || !*normalization ||
        !basis_scope || !*basis_scope || !representation || !*representation || !index_convention ||
        strcmp(index_convention, "aim.rdm.normal_ordered.v1") != 0 ||
        !source_index_convention || !metric_convention || !*metric_convention ||
        !label || value_count <= 0 || !real_values || (has_source_axis_permutation != 0 && has_source_axis_permutation != 1) ||
        (has_trace != 0 && has_trace != 1) || (has_expected_trace != 0 && has_expected_trace != 1) ||
        (trace_verified != 0 && trace_verified != 1) || !isfinite(trace_tolerance) || trace_tolerance < 0.0 ||
        (has_trace && (!isfinite(trace_real) || !isfinite(trace_imag))) ||
        (has_expected_trace && (!isfinite(expected_trace_real) || !isfinite(expected_trace_imag))) ||
        (trace_verified && !has_trace)) return -1;
    const int64_t n_axes = 2 * rank;
    int64_t expected_values = 1;
    for (int64_t axis = 0; axis < n_axes; ++axis) {
        int64_t n_functions = 0;
        if (!species[axis] || !*species[axis] || !basis[axis] || !spin[axis] || dimensions[axis] <= 0 ||
            !ol_rdm_basis_functions(doc, basis[axis], &n_functions) || n_functions != dimensions[axis] ||
            expected_values > INT64_MAX / dimensions[axis]) return -1;
        expected_values *= dimensions[axis];
        if (has_source_axis_permutation && (permutation[axis] < 0 || permutation[axis] >= n_axes)) return -1;
    }
    if (expected_values != value_count || (has_source_axis_permutation && rank != 2)) return -1;
    if (has_source_axis_permutation) {
        int seen[4] = {0, 0, 0, 0};
        for (int64_t axis = 0; axis < n_axes; ++axis) {
            if (seen[permutation[axis]]) return -1;
            seen[permutation[axis]] = 1;
        }
    }
    if ((uint64_t)value_count > (uint64_t)(SIZE_MAX / sizeof(double))) return -1;
    for (int64_t i = 0; i < value_count; ++i)
        if (!isfinite(real_values[i])) return -1;
    for (int32_t i = 0; i < doc->rdm_tensor_count; ++i)
        if (doc->rdm_tensors[i].record_id == record_id) return -1;
    if (doc->rdm_tensor_count == INT32_MAX ||
        !ol_reserve_array((void **)&doc->rdm_tensors, &doc->cap_rdm_tensors,
                          doc->rdm_tensor_count + 1, sizeof(*doc->rdm_tensors))) return -2;
    double *copy = (double *)ol_dup_bytes(real_values, (size_t)value_count * sizeof(double));
    if (!copy) return -2;
    ol_rdm_tensor_rec *record = &doc->rdm_tensors[doc->rdm_tensor_count];
    memset(record, 0, sizeof(*record));
    record->record_id = record_id;
    record->state_id = state_id;
    record->rank = rank;
    record->n_axes = n_axes;
    record->value_count = value_count;
    record->has_source_axis_permutation = has_source_axis_permutation;
    memcpy(record->source_axis_permutation, permutation, sizeof(permutation));
    record->has_trace = has_trace;
    record->has_expected_trace = has_expected_trace;
    record->trace_verified = trace_verified;
    record->trace_tolerance = trace_tolerance;
    record->trace_real = trace_real;
    record->trace_imag = trace_imag;
    record->expected_trace_real = expected_trace_real;
    record->expected_trace_imag = expected_trace_imag;
    ol_copy_cstr(record->density_kind, sizeof(record->density_kind), density_kind, "");
    ol_copy_cstr(record->normalization, sizeof(record->normalization), normalization, "");
    ol_copy_cstr(record->basis_scope, sizeof(record->basis_scope), basis_scope, "");
    ol_copy_cstr(record->representation, sizeof(record->representation), representation, "");
    ol_copy_cstr(record->index_convention, sizeof(record->index_convention), index_convention, "");
    ol_copy_cstr(record->source_index_convention, sizeof(record->source_index_convention), source_index_convention, "");
    ol_copy_cstr(record->metric_convention, sizeof(record->metric_convention), metric_convention, "");
    ol_copy_cstr(record->label, sizeof(record->label), label, "");
    for (int64_t axis = 0; axis < n_axes; ++axis) {
        record->axes[axis].dimension = dimensions[axis];
        ol_copy_cstr(record->axes[axis].species, sizeof(record->axes[axis].species), species[axis], "");
        ol_copy_cstr(record->axes[axis].basis_id, sizeof(record->axes[axis].basis_id), basis[axis], "");
        ol_copy_cstr(record->axes[axis].spin_component, sizeof(record->axes[axis].spin_component), spin[axis], "");
    }
    record->real_values = copy;
    ++doc->rdm_tensor_count;
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_rdm_coverage(
    void *doc_ptr, int64_t state_id, int64_t rank, const char *species0, const char *species1,
    const char *species2, const char *density_kind, const char *coverage_status, const char *reason)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    const char *leg[3] = {species0, species1, species2};
    if (!doc || state_id < 0 || ol_rdm_state_index(doc, state_id) < 0 || rank < 1 || rank > 3 ||
        !species0 || !*species0 || !species1 || !species2 || !density_kind || !*density_kind ||
        !coverage_status || !reason) return -1;
    for (int64_t i = 0; i < rank; ++i)
        if (!leg[i] || !*leg[i]) return -1;
    int active = strcmp(coverage_status, "AVAILABLE") == 0 ||
                 strcmp(coverage_status, "ACTIVE_SPACE_ONLY") == 0 ||
                 strcmp(coverage_status, "APPROXIMATE") == 0;
    int known = active || strcmp(coverage_status, "UNAVAILABLE") == 0 ||
                strcmp(coverage_status, "NOT_EXPORTED") == 0 || strcmp(coverage_status, "NOT_APPLICABLE") == 0;
    if (!known) return -1;
    int matches = 0;
    for (int32_t i = 0; i < doc->rdm_tensor_count; ++i) {
        const ol_rdm_tensor_rec *record = &doc->rdm_tensors[i];
        if (record->state_id != state_id || record->rank != rank ||
            strcmp(record->density_kind, density_kind) != 0) continue;
        int same = 1;
        for (int64_t k = 0; k < rank; ++k)
            if (strcmp(record->axes[k].species, leg[k]) != 0) same = 0;
        if (same) ++matches;
    }
    if (active != (matches > 0)) return -1;
    for (int32_t i = 0; i < doc->rdm_coverage_count; ++i) {
        const ol_rdm_coverage_rec *old = &doc->rdm_coverage[i];
        if (old->state_id != state_id || old->rank != rank || strcmp(old->density_kind, density_kind) != 0) continue;
        int same = 1;
        for (int64_t k = 0; k < rank; ++k)
            if (strcmp(old->species_by_leg[k], leg[k]) != 0) same = 0;
        if (same) return -1;
    }
    if (doc->rdm_coverage_count == INT32_MAX ||
        !ol_reserve_array((void **)&doc->rdm_coverage, &doc->cap_rdm_coverage,
                          doc->rdm_coverage_count + 1, sizeof(*doc->rdm_coverage))) return -2;
    ol_rdm_coverage_rec *coverage = &doc->rdm_coverage[doc->rdm_coverage_count++];
    memset(coverage, 0, sizeof(*coverage));
    coverage->state_id = state_id;
    coverage->rank = rank;
    coverage->species_count = rank;
    for (int64_t k = 0; k < rank; ++k)
        ol_copy_cstr(coverage->species_by_leg[k], sizeof(coverage->species_by_leg[k]), leg[k], "");
    ol_copy_cstr(coverage->density_kind, sizeof(coverage->density_kind), density_kind, "");
    ol_copy_cstr(coverage->status, sizeof(coverage->status), coverage_status, "");
    ol_copy_cstr(coverage->reason, sizeof(coverage->reason), reason, "");
    return 0;
}

/* ---- proposed layout AIM-MC-EXPORT-1: operator record, reference centres, energy ledger ---- */

static void ol_copy_padded(char *dst, size_t cap, const char *src, size_t width)
{
    size_t n = width < cap - 1u ? width : cap - 1u;
    memcpy(dst, src, n);
    dst[n] = '\0';
    while (n > 0 && dst[n - 1] == ' ') dst[--n] = '\0';
}

int32_t openlowdin_aim_h5_doc_add_operator_text(void *doc_ptr, const char *key, const char *value)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || !key || !*key || !value) return -1;
    if (!ol_reserve_array((void **)&doc->kv, &doc->cap_kv, doc->n_kv + 1, sizeof(*doc->kv))) return -2;
    ol_kv_rec *kv = &doc->kv[doc->n_kv++];
    memset(kv, 0, sizeof(*kv));
    ol_copy_cstr(kv->key, sizeof(kv->key), key, "");
    ol_copy_cstr(kv->value, sizeof(kv->value), value, "");
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_operator_species(
    void *doc_ptr, int32_t index, const char *symbol, const char *kind, double mass_me, double charge,
    double spin, const char *statistics, double n_particles, const char *spin_sector, int32_t n_alpha,
    int32_t n_beta, int32_t n_ref, const int32_t *ref_centres)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || index < 1 || !symbol || !*symbol || !kind || !statistics || !spin_sector || n_ref < 0 ||
        (n_ref > 0 && !ref_centres)) return -1;
    if (!ol_reserve_array((void **)&doc->op_species, &doc->cap_op_species, doc->n_op_species + 1,
                          sizeof(*doc->op_species))) return -2;
    ol_op_species_rec *sp = &doc->op_species[doc->n_op_species++];
    memset(sp, 0, sizeof(*sp));
    sp->index = index;
    ol_copy_cstr(sp->symbol, sizeof(sp->symbol), symbol, "");
    ol_copy_cstr(sp->kind, sizeof(sp->kind), kind, "");
    sp->mass_me = mass_me;
    sp->charge = charge;
    sp->spin = spin;
    ol_copy_cstr(sp->statistics, sizeof(sp->statistics), statistics, "");
    sp->n_particles = n_particles;
    ol_copy_cstr(sp->spin_sector, sizeof(sp->spin_sector), spin_sector, "");
    sp->n_alpha = n_alpha;
    sp->n_beta = n_beta;
    sp->n_ref = n_ref;
    if (n_ref > 0) {
        sp->ref_centres = (int32_t *)ol_dup_bytes(ref_centres, (size_t)n_ref * sizeof(int32_t));
        if (!sp->ref_centres) return -2;
    }
    return 0;
}

int32_t openlowdin_aim_h5_doc_set_reference_centres(
    void *doc_ptr, int32_t n, const int32_t *centre, const int32_t *species, const int32_t *particle)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || n < 0 || (n > 0 && (!centre || !species || !particle))) return -1;
    free(doc->ref_centre);
    free(doc->ref_species);
    free(doc->ref_particle);
    doc->ref_centre = doc->ref_species = doc->ref_particle = NULL;
    doc->n_ref_centres = 0;
    if (n == 0) return 0;
    doc->ref_centre = (int32_t *)ol_dup_bytes(centre, (size_t)n * sizeof(int32_t));
    doc->ref_species = (int32_t *)ol_dup_bytes(species, (size_t)n * sizeof(int32_t));
    doc->ref_particle = (int32_t *)ol_dup_bytes(particle, (size_t)n * sizeof(int32_t));
    if (!doc->ref_centre || !doc->ref_species || !doc->ref_particle) return -2;
    doc->n_ref_centres = n;
    return 0;
}

/* names: n fixed-width fields of 32 bytes (blank padded) */
int32_t openlowdin_aim_h5_doc_set_native_terms(
    void *doc_ptr, const char *state, const char *identity, int32_t n, const char *names, const double *values)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || !state || !identity || n < 1 || !names || !values) return -1;
    free(doc->term_names);
    free(doc->term_values);
    doc->term_names = (char (*)[32])calloc((size_t)n, 32u);
    doc->term_values = (double *)ol_dup_bytes(values, (size_t)n * sizeof(double));
    if (!doc->term_names || !doc->term_values) return -2;
    for (int32_t k = 0; k < n; ++k) {
        ol_copy_padded(doc->term_names[k], 32u, names + (size_t)k * 32u, 32u);
        if (!doc->term_names[k][0] || !isfinite(values[k])) return -1;
    }
    doc->n_terms = n;
    ol_copy_cstr(doc->terms_state, sizeof(doc->terms_state), state, "");
    ol_copy_cstr(doc->terms_identity, sizeof(doc->terms_identity), identity, "");
    return 0;
}

/* classes, species_a, species_b: n fixed-width fields of 32 bytes (blank padded) */
int32_t openlowdin_aim_h5_doc_set_energy_components(
    void *doc_ptr, const char *state, const char *identity, int32_t n, const char *classes,
    const char *species_a, const char *species_b, const double *values)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || !state || !identity || n < 1 || !classes || !species_a || !species_b || !values) return -1;
    free(doc->components);
    doc->components = (ol_energy_component_rec *)calloc((size_t)n, sizeof(*doc->components));
    if (!doc->components) return -2;
    for (int32_t k = 0; k < n; ++k) {
        ol_copy_padded(doc->components[k].cls, sizeof(doc->components[k].cls), classes + (size_t)k * 32u, 32u);
        ol_copy_padded(doc->components[k].species_a, sizeof(doc->components[k].species_a),
                       species_a + (size_t)k * 32u, 32u);
        ol_copy_padded(doc->components[k].species_b, sizeof(doc->components[k].species_b),
                       species_b + (size_t)k * 32u, 32u);
        doc->components[k].value = values[k];
        if (!doc->components[k].cls[0] || !isfinite(values[k])) return -1;
    }
    doc->n_components = n;
    ol_copy_cstr(doc->comp_state, sizeof(doc->comp_state), state, "");
    ol_copy_cstr(doc->comp_identity, sizeof(doc->comp_identity), identity, "");
    return 0;
}

int32_t openlowdin_aim_h5_doc_add_species(
    void *doc_ptr,
    const char *symbol,
    const char *statistics,
    double mass_me,
    double charge,
    double spin,
    double n_particles,
    int32_t n_prims,
    const double *prim_xyz,
    const int32_t *prim_lxyz,
    const double *prim_exp,
    int32_t n_orb,
    const double *mo_occ,
    const double *mo_prim_c,
    int32_t n_shell_records,
    int32_t n_shell_primitives,
    const int32_t *shell_center_1based,
    const int32_t *shell_angular_momentum,
    const int32_t *shell_is_cartesian,
    const int32_t *shell_group_index,
    const int32_t *shell_coefficients_are_normalized,
    const int32_t *shell_primitive_offsets,
    const double *shell_exponents,
    const double *shell_contraction_coefficients,
    int32_t has_ea_2rdm,
    int32_t ea_n_e_orb,
    int32_t ea_n_sp_orb,
    const double *gamma_ea)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc || n_prims <= 0 || !prim_xyz || !prim_lxyz || !prim_exp) return -1;

    if (doc->n_species >= doc->cap_species) {
        if (doc->cap_species > INT32_MAX / 2) return -2;
        int32_t new_cap = (doc->cap_species > 0) ? doc->cap_species * 2 : 8;
        if ((size_t)new_cap > SIZE_MAX / sizeof(ol_species_rec)) return -2;
        ol_species_rec *arr = (ol_species_rec *)realloc(
            doc->species, (size_t)new_cap * sizeof(ol_species_rec));
        if (!arr) return -2;
        doc->species = arr;
        doc->cap_species = new_cap;
    }

    ol_species_rec *sp = &doc->species[doc->n_species];
    memset(sp, 0, sizeof(*sp));
    ol_copy_cstr(sp->symbol, sizeof(sp->symbol), symbol, "SP");
    ol_copy_cstr(sp->statistics, sizeof(sp->statistics), statistics, "FERMION");
    sp->mass_me = mass_me;
    sp->charge = charge;
    sp->spin = spin;
    sp->n_particles = n_particles;
    sp->n_prims = n_prims;

    size_t np = (size_t)n_prims;
    if (np > SIZE_MAX / (3u * sizeof(double))) goto fail_sp;
    sp->coord_bohr = (double *)ol_dup_bytes(prim_xyz, 3u * np * sizeof(double));
    sp->lx = (int32_t *)malloc(np * sizeof(int32_t));
    sp->ly = (int32_t *)malloc(np * sizeof(int32_t));
    sp->lz = (int32_t *)malloc(np * sizeof(int32_t));
    sp->exponents = (double *)ol_dup_bytes(prim_exp, np * sizeof(double));
    if (!sp->coord_bohr || !sp->lx || !sp->ly || !sp->lz || !sp->exponents) {
        goto fail_sp;
    }
    for (int32_t i = 0; i < n_prims; ++i) {
        sp->lx[i] = prim_lxyz[3u * (size_t)i + 0];
        sp->ly[i] = prim_lxyz[3u * (size_t)i + 1];
        sp->lz[i] = prim_lxyz[3u * (size_t)i + 2];
    }
    if (!ol_basis_archive_copy(&sp->basis, n_shell_records, n_shell_primitives,
                               shell_center_1based, shell_angular_momentum, shell_is_cartesian,
                               shell_group_index, shell_coefficients_are_normalized,
                               shell_primitive_offsets, shell_exponents,
                               shell_contraction_coefficients, n_particles)) goto fail_sp;

    if (n_orb > 0 && mo_occ && mo_prim_c) {
        size_t no = (size_t)n_orb;
        if (no > SIZE_MAX / sizeof(double) / np) goto fail_sp;
        sp->n_orb = n_orb;
        sp->occ = (double *)ol_dup_bytes(mo_occ, no * sizeof(double));
        sp->orb_coeffs = (double *)ol_dup_bytes(mo_prim_c, no * np * sizeof(double));
        if (!sp->occ || !sp->orb_coeffs) goto fail_sp;
    }

    if (has_ea_2rdm && ea_n_e_orb > 0 && ea_n_sp_orb > 0 && gamma_ea) {
        size_t ne = (size_t)ea_n_e_orb, nq = (size_t)ea_n_sp_orb;
        if (ne > SIZE_MAX / nq) goto fail_sp;
        size_t pair = ne * nq;
        if (pair > SIZE_MAX / sizeof(double) / pair) goto fail_sp;
        sp->has_ea_2rdm = 1;
        sp->ea_n_e_orb = ea_n_e_orb;
        sp->ea_n_sp_orb = ea_n_sp_orb;
        sp->gamma_ea = (double *)ol_dup_bytes(gamma_ea, pair * pair * sizeof(double));
        if (!sp->gamma_ea) goto fail_sp;
    }

    ++doc->n_species;
    return 0;

fail_sp:
    free(sp->coord_bohr);
    free(sp->lx);
    free(sp->ly);
    free(sp->lz);
    free(sp->exponents);
    free(sp->occ);
    free(sp->orb_coeffs);
    free(sp->gamma_ea);
    ol_basis_archive_destroy(&sp->basis);
    return -2;
}

void openlowdin_aim_h5_doc_destroy(void *doc_ptr)
{
    ol_aim_h5_doc *doc = (ol_aim_h5_doc *)doc_ptr;
    if (!doc) return;
    for (int32_t s = 0; s < doc->n_species; ++s) {
        ol_species_rec *sp = &doc->species[s];
        free(sp->coord_bohr);
        free(sp->lx);
        free(sp->ly);
        free(sp->lz);
        free(sp->exponents);
        free(sp->occ);
        free(sp->orb_coeffs);
        free(sp->gamma_ea);
        ol_basis_archive_destroy(&sp->basis);
    }
    free(doc->species);
    free(doc->atomic_numbers);
    free(doc->nuclear_charges);
    free(doc->atom_xyz);
    free(doc->e_ctr0);
    free(doc->e_lx);
    free(doc->e_ly);
    free(doc->e_lz);
    free(doc->e_exp);
    free(doc->e_mo_occ);
    free(doc->e_mo_energy);
    free(doc->e_mo_spin);
    free(doc->e_mo_coeffs);
    ol_basis_archive_destroy(&doc->e_basis);
    ol_basis_archive_destroy(&doc->e_beta_basis);
    free(doc->e_state_1rdm);
    free(doc->e_active_rdm2);
    for (int32_t i = 0; i < doc->rdm_tensor_count; ++i) free(doc->rdm_tensors[i].real_values);
    free(doc->rdm_states);
    free(doc->rdm_links);
    free(doc->rdm_basis_roots);
    free(doc->rdm_tensors);
    free(doc->rdm_coverage);
    free(doc->kv);
    for (int32_t i = 0; i < doc->n_op_species; ++i) free(doc->op_species[i].ref_centres);
    free(doc->op_species);
    free(doc->ref_centre);
    free(doc->ref_species);
    free(doc->ref_particle);
    free(doc->term_names);
    free(doc->term_values);
    free(doc->components);
    free(doc);
}

#ifdef AIM_H5_ENABLED

static pthread_mutex_t g_ol_h5_mutex = PTHREAD_MUTEX_INITIALIZER;

static hid_t ol_make_fcpl(void)
{
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    if (fcpl < 0) return -1;
    (void)H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return fcpl;
}

static hid_t ol_make_gcpl(void)
{
    hid_t gcpl = H5Pcreate(H5P_GROUP_CREATE);
    if (gcpl < 0) return -1;
    (void)H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return gcpl;
}

static hid_t ol_group_create(hid_t loc, const char *name)
{
    hid_t gcpl = ol_make_gcpl();
    hid_t gid = H5Gcreate2(loc, name, H5P_DEFAULT, gcpl >= 0 ? gcpl : H5P_DEFAULT, H5P_DEFAULT);
    if (gcpl >= 0) H5Pclose(gcpl);
    return gid;
}

static int ol_put_str_attr(hid_t loc, const char *name, const char *val)
{
    const char *s = val ? val : "";
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, strlen(s) + 1u);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t aid = (st >= 0) ? H5Acreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (aid >= 0) {
        st = H5Awrite(aid, tid, s);
        H5Aclose(aid);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

static int ol_put_i32_attr(hid_t loc, const char *name, int32_t val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_INT32, &val) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

static int ol_put_i64_attr(hid_t loc, const char *name, int64_t val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_INT64, &val) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

static int ol_put_str_scalar(hid_t loc, const char *name, const char *val)
{
    const char *s = val ? val : "";
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, strlen(s) + 1u);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t did = (st >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (did >= 0) {
        st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, s);
        H5Dclose(did);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

static int ol_put_i32_scalar(hid_t loc, const char *name, int32_t val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int ol_put_i64_scalar(hid_t loc, const char *name, int64_t val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int ol_put_f64_scalar(hid_t loc, const char *name, double val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int ol_put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int ol_put_i64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int64_t *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int ol_put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

static int ol_write_contracted_shell_archive(hid_t parent, const ol_basis_archive *basis)
{
    if (!basis || basis->n_records == 0) return 1;
    if (basis->n_primitives <= 0) return 0;
    hid_t group = ol_group_create(parent, "contracted_shells");
    if (group < 0) return 0;
    hsize_t ds[1] = {(hsize_t)basis->n_records};
    hsize_t doff[1] = {(hsize_t)basis->n_records + 1u};
    hsize_t dp[1] = {(hsize_t)basis->n_primitives};
    int ok = ol_put_i32_scalar(group, "n_shell_records", basis->n_records) &&
             ol_put_i32_scalar(group, "n_primitives", basis->n_primitives) &&
             ol_put_i32_arr(group, "center_index", 1, ds, basis->center0) &&
             ol_put_i32_arr(group, "angular_momentum", 1, ds, basis->angular_momentum) &&
             ol_put_i32_arr(group, "is_cartesian", 1, ds, basis->is_cartesian) &&
             ol_put_i32_arr(group, "group_index", 1, ds, basis->group_index) &&
             ol_put_i32_arr(group, "coefficients_are_normalized", 1, ds,
                            basis->coefficients_are_normalized) &&
             ol_put_i32_arr(group, "primitive_offsets", 1, doff, basis->primitive_offsets) &&
             ol_put_f64_arr(group, "exponents", 1, dp, basis->exponents) &&
             ol_put_f64_arr(group, "contraction_coefficients", 1, dp, basis->contraction_coefficients);
    H5Gclose(group);
    return ok;
}

static int ol_write_spin_contracted_shell_archive(hid_t basis_group, const char *sector_name,
                                                   const ol_basis_archive *basis)
{
    if (!basis || basis->n_records == 0 || !sector_name) return 0;
    hid_t sector = ol_group_create(basis_group, sector_name);
    if (sector < 0) return 0;
    int ok = ol_write_contracted_shell_archive(sector, basis);
    H5Gclose(sector);
    return ok;
}

static int ol_put_str_arr(hid_t loc, const char *name, size_t n, size_t stride, const char *buf)
{
    if (n == 0 || stride == 0 || !buf) return 0;
    hsize_t dims[1] = { (hsize_t)n };
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate_simple(1, dims, NULL);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, stride);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t did = (st >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (did >= 0) {
        st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
        H5Dclose(did);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

static int ol_rdm_group_name(char *buffer, size_t capacity, const char *prefix, int32_t ordinal)
{
    if (!buffer || capacity == 0u || !prefix || ordinal < 0) return 0;
    int n = snprintf(buffer, capacity, "%s_%020d", prefix, ordinal);
    return n > 0 && (size_t)n < capacity;
}

static int ol_write_rdm_archive(hid_t g_rdm, const ol_aim_h5_doc *doc)
{
    if (doc->rdm_state_count == 0 && doc->rdm_tensor_count == 0 &&
        doc->rdm_basis_root_count == 0 && doc->rdm_coverage_count == 0) return 1;
    int ok = ol_put_i32_scalar(g_rdm, "schema_version", 1);
    hid_t gs = ok ? ol_group_create(g_rdm, "state_catalog") : -1;
    hid_t gt = ok ? ol_group_create(g_rdm, "tensors") : -1;
    hid_t gr = ok ? ol_group_create(g_rdm, "basis_roots") : -1;
    hid_t gm = ok ? ol_group_create(g_rdm, "basis_maps") : -1;
    hid_t gc = ok ? ol_group_create(g_rdm, "coverage") : -1;
    if (gs < 0 || gt < 0 || gr < 0 || gm < 0 || gc < 0) ok = 0;
    if (ok) ok = ol_put_i64_attr(gs, "record_count", doc->rdm_state_count) &&
                 ol_put_i64_attr(gt, "record_count", doc->rdm_tensor_count) &&
                 ol_put_i64_attr(gr, "record_count", doc->rdm_basis_root_count) &&
                 ol_put_i64_attr(gm, "record_count", 0) &&
                 ol_put_i64_attr(gc, "record_count", doc->rdm_coverage_count);

    for (int32_t i = 0; ok && i < doc->rdm_state_count; ++i) {
        const ol_rdm_state_rec *state = &doc->rdm_states[i];
        char name[48], link_name[48];
        if (!ol_rdm_group_name(name, sizeof(name), "state", i)) { ok = 0; break; }
        hid_t g = ol_group_create(gs, name);
        int32_t links = 0;
        for (int32_t j = 0; j < doc->rdm_link_count; ++j)
            if (doc->rdm_links[j].state_id == state->state_id) ++links;
        if (g < 0) { ok = 0; break; }
        ok = ol_put_i64_scalar(g, "state_id", state->state_id) &&
             ol_put_i32_scalar(g, "has_native_root", state->has_native_root) &&
             ol_put_i32_scalar(g, "has_ensemble_id", state->has_ensemble_id) &&
             ol_put_i32_scalar(g, "has_ensemble_member", state->has_ensemble_member) &&
             ol_put_i32_scalar(g, "has_multiplicity", state->has_multiplicity) &&
             ol_put_i32_scalar(g, "has_spin_projection", state->has_spin_projection) &&
             ol_put_i32_scalar(g, "has_energy", state->has_energy) &&
             ol_put_i32_scalar(g, "has_ensemble_weight", state->has_ensemble_weight) &&
             ol_put_i32_scalar(g, "solved", state->solved) &&
             ol_put_i32_scalar(g, "converged", state->converged) &&
             ol_put_i32_scalar(g, "selected", state->selected) &&
             ol_put_str_scalar(g, "producer", state->producer) &&
             ol_put_str_scalar(g, "method", state->method) &&
             ol_put_str_scalar(g, "symmetry", state->symmetry) &&
             ol_put_str_scalar(g, "spin_sector", state->spin_sector) &&
             ol_put_str_scalar(g, "label", state->label) &&
             ol_put_str_scalar(g, "ensemble_label", state->ensemble_label) &&
             ol_put_str_scalar(g, "data_status", state->data_status);
        if (ok && state->has_native_root)
            ok = ol_put_i64_scalar(g, "native_root", state->native_root) &&
                 ol_put_i32_scalar(g, "root_index_base", state->root_index_base) &&
                 ol_put_i32_scalar(g, "root_resolved", state->root_resolved);
        if (ok && state->has_ensemble_id) ok = ol_put_i64_scalar(g, "ensemble_id", state->ensemble_id);
        if (ok && state->has_ensemble_member) ok = ol_put_i32_scalar(g, "ensemble_member", state->ensemble_member);
        if (ok && state->has_multiplicity) ok = ol_put_i32_scalar(g, "multiplicity", state->multiplicity);
        if (ok && state->has_spin_projection) ok = ol_put_f64_scalar(g, "spin_projection", state->spin_projection);
        if (ok && state->has_energy) ok = ol_put_f64_scalar(g, "energy_hartree", state->energy);
        if (ok && state->has_ensemble_weight) ok = ol_put_f64_scalar(g, "ensemble_weight", state->ensemble_weight);
        hid_t glinks = ok ? ol_group_create(g, "links") : -1;
        if (ok && glinks < 0) ok = 0;
        if (ok) ok = ol_put_i64_attr(glinks, "record_count", links);
        int32_t link_ordinal = 0;
        for (int32_t j = 0; ok && j < doc->rdm_link_count; ++j) {
            const ol_rdm_link_rec *link = &doc->rdm_links[j];
            if (link->state_id != state->state_id) continue;
            if (!ol_rdm_group_name(link_name, sizeof(link_name), "link", link_ordinal++)) { ok = 0; break; }
            hid_t gl = ol_group_create(glinks, link_name);
            if (gl < 0) { ok = 0; break; }
            ok = ol_put_i64_scalar(gl, "state_id", link->state_id) &&
                 ol_put_i64_scalar(gl, "record_id", link->record_id) &&
                 ol_put_i64_scalar(gl, "rank", link->rank) &&
                 ol_put_i32_scalar(gl, "wfx_ordinal", link->wfx_ordinal) &&
                 ol_put_str_scalar(gl, "density_kind", link->density_kind) &&
                 ol_put_str_scalar(gl, "storage", link->storage);
            H5Gclose(gl);
        }
        if (glinks >= 0) H5Gclose(glinks);
        H5Gclose(g);
    }

    for (int32_t i = 0; ok && i < doc->rdm_basis_root_count; ++i) {
        const ol_rdm_basis_root_rec *root = &doc->rdm_basis_roots[i];
        char name[48];
        if (!ol_rdm_group_name(name, sizeof(name), "root", i)) { ok = 0; break; }
        hid_t g = ol_group_create(gr, name);
        if (g < 0) { ok = 0; break; }
        ok = ol_put_str_scalar(g, "basis_id", root->basis_id) &&
             ol_put_i64_scalar(g, "n_functions", root->n_functions);
        H5Gclose(g);
    }

    for (int32_t i = 0; ok && i < doc->rdm_tensor_count; ++i) {
        const ol_rdm_tensor_rec *record = &doc->rdm_tensors[i];
        char name[48], axis_name[48];
        if (!ol_rdm_group_name(name, sizeof(name), "record", i)) { ok = 0; break; }
        hid_t g = ol_group_create(gt, name);
        if (g < 0) { ok = 0; break; }
        ok = ol_put_i64_scalar(g, "record_id", record->record_id) &&
             ol_put_i64_scalar(g, "bra_state_id", record->state_id) &&
             ol_put_i64_scalar(g, "ket_state_id", record->state_id) &&
             ol_put_i64_scalar(g, "rank", record->rank) &&
             ol_put_i64_scalar(g, "n_axes", record->n_axes) &&
             ol_put_i64_scalar(g, "value_count", record->value_count) &&
             ol_put_str_scalar(g, "density_kind", record->density_kind) &&
             ol_put_str_scalar(g, "normalization", record->normalization) &&
             ol_put_str_scalar(g, "basis_scope", record->basis_scope) &&
             ol_put_str_scalar(g, "representation", record->representation) &&
             ol_put_str_scalar(g, "index_convention", record->index_convention) &&
             ol_put_str_scalar(g, "metric_convention", record->metric_convention) &&
             ol_put_str_scalar(g, "label", record->label) &&
             ol_put_i32_scalar(g, "has_source_axis_permutation", record->has_source_axis_permutation) &&
             ol_put_i32_scalar(g, "has_imag", record->has_imag) &&
             ol_put_i32_scalar(g, "has_trace", record->has_trace) &&
             ol_put_i32_scalar(g, "has_expected_trace", record->has_expected_trace) &&
             ol_put_i32_scalar(g, "trace_verified", record->trace_verified) &&
             ol_put_f64_scalar(g, "trace_tolerance", record->trace_tolerance) &&
             ol_put_f64_scalar(g, "trace_real", record->trace_real) &&
             ol_put_f64_scalar(g, "trace_imag", record->trace_imag) &&
             ol_put_f64_scalar(g, "expected_trace_real", record->expected_trace_real) &&
             ol_put_f64_scalar(g, "expected_trace_imag", record->expected_trace_imag);
        if (ok && record->source_index_convention[0])
            ok = ol_put_str_scalar(g, "source_index_convention", record->source_index_convention);
        if (ok) {
            hsize_t shape[1] = {(hsize_t)record->n_axes};
            int64_t dimensions[4] = {0, 0, 0, 0};
            for (int64_t axis = 0; axis < record->n_axes; ++axis) dimensions[axis] = record->axes[axis].dimension;
            ok = ol_put_i64_arr(g, "dimensions", 1, shape, dimensions);
            if (ok && record->has_source_axis_permutation)
                ok = ol_put_i64_arr(g, "source_axis_permutation", 1, shape, record->source_axis_permutation);
        }
        for (int64_t axis = 0; ok && axis < record->n_axes; ++axis) {
            if (!ol_rdm_group_name(axis_name, sizeof(axis_name), "axis", (int32_t)axis)) { ok = 0; break; }
            hid_t ga = ol_group_create(g, axis_name);
            if (ga < 0) { ok = 0; break; }
            ok = ol_put_i32_scalar(ga, "axis_ordinal", (int32_t)axis) &&
                 ol_put_i64_scalar(ga, "dimension", record->axes[axis].dimension) &&
                 ol_put_str_scalar(ga, "species", record->axes[axis].species) &&
                 ol_put_str_scalar(ga, "basis_id", record->axes[axis].basis_id);
            if (ok && record->axes[axis].spin_component[0])
                ok = ol_put_str_scalar(ga, "spin_component", record->axes[axis].spin_component);
            H5Gclose(ga);
        }
        if (ok) {
            hsize_t shape[1] = {(hsize_t)record->value_count};
            ok = ol_put_f64_arr(g, "real_values", 1, shape, record->real_values);
        }
        H5Gclose(g);
    }

    for (int32_t i = 0; ok && i < doc->rdm_coverage_count; ++i) {
        const ol_rdm_coverage_rec *coverage = &doc->rdm_coverage[i];
        char name[48], leg_name[48];
        if (!ol_rdm_group_name(name, sizeof(name), "coverage", i)) { ok = 0; break; }
        hid_t g = ol_group_create(gc, name);
        if (g < 0) { ok = 0; break; }
        ok = ol_put_i64_scalar(g, "state_id", coverage->state_id) &&
             ol_put_i64_scalar(g, "rank", coverage->rank) &&
             ol_put_i64_scalar(g, "species_count", coverage->species_count) &&
             ol_put_str_scalar(g, "density_kind", coverage->density_kind) &&
             ol_put_str_scalar(g, "status", coverage->status) &&
             ol_put_str_scalar(g, "reason", coverage->reason);
        for (int64_t leg = 0; ok && leg < coverage->species_count; ++leg) {
            if (!ol_rdm_group_name(leg_name, sizeof(leg_name), "species_leg", (int32_t)leg)) { ok = 0; break; }
            hid_t gl = ol_group_create(g, leg_name);
            if (gl < 0) { ok = 0; break; }
            ok = ol_put_i32_scalar(gl, "leg_ordinal", (int32_t)leg) &&
                 ol_put_str_scalar(gl, "species", coverage->species_by_leg[leg]);
            H5Gclose(gl);
        }
        H5Gclose(g);
    }

    if (gc >= 0) H5Gclose(gc);
    if (gm >= 0) H5Gclose(gm);
    if (gr >= 0) H5Gclose(gr);
    if (gt >= 0) H5Gclose(gt);
    if (gs >= 0) H5Gclose(gs);
    return ok;
}

static int ol_write_h5_locked(const ol_aim_h5_doc *doc, const char *tmp_path)
{
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    hid_t fcpl = ol_make_fcpl();
    if (fapl < 0 || fcpl < 0) {
        if (fapl >= 0) H5Pclose(fapl);
        if (fcpl >= 0) H5Pclose(fcpl);
        return -1;
    }
    (void)H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
    if (H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110) < 0) {
        H5Pclose(fapl);
        H5Pclose(fcpl);
        return -1;
    }

    hid_t fid = H5Fcreate(tmp_path, H5F_ACC_TRUNC, fcpl, fapl);
    H5Pclose(fcpl);
    H5Pclose(fapl);
    if (fid < 0) return -1;

    int ok = ol_put_str_attr(fid, "format", "aimh5") &&
             ol_put_str_attr(fid, "format_name", "AIM HDF5") &&
             ol_put_str_attr(fid, "format_version", "1.0.0") &&
             ol_put_str_attr(fid, "container_kind", "single_molecule") &&
             ol_put_str_attr(fid, "units", "hartree_atomic_units") &&
             ol_put_i32_attr(fid, "index_base", 0) &&
             ol_put_str_attr(fid, "producer", "openLOWDIN") &&
             ol_put_str_attr(fid, "hdf5_libver", "V110") &&
             ol_put_str_attr(fid, "title", doc->title);

    /* Canonical 14 groups */
    hid_t g_geom   = ok ? ol_group_create(fid, "geometry") : -1;
    hid_t g_sys    = ok ? ol_group_create(fid, "system") : -1;
    hid_t g_bas    = ok ? ol_group_create(fid, "basis") : -1;
    hid_t g_orb    = ok ? ol_group_create(fid, "orbitals") : -1;
    hid_t g_rdm    = ok ? ol_group_create(fid, "rdm") : -1;
    hid_t g_fld    = ok ? ol_group_create(fid, "fields") : -1;
    hid_t g_mc     = ok ? ol_group_create(fid, "multicomponent") : -1;
    hid_t g_int    = ok ? ol_group_create(fid, "integrals") : -1;
    hid_t g_approx = ok ? ol_group_create(fid, "approx_density") : -1;
    hid_t g_aim    = ok ? ol_group_create(fid, "aim") : -1;
    hid_t g_meta   = ok ? ol_group_create(fid, "metadata") : -1;
    hid_t g_traj   = ok ? ol_group_create(fid, "trajectory") : -1;
    hid_t g_resp   = ok ? ol_group_create(fid, "response") : -1;
    hid_t g_pass   = ok ? ol_group_create(fid, "wfx_passthrough") : -1;

    if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_orb < 0 || g_rdm < 0 || g_fld < 0 ||
        g_mc < 0 || g_int < 0 || g_approx < 0 || g_aim < 0 || g_meta < 0 ||
        g_traj < 0 || g_resp < 0 || g_pass < 0) {
        ok = 0;
    }

    if (ok) {
        double z3[3] = { 0.0, 0.0, 0.0 };
        hsize_t d3[1] = { 3u };
        ok = ol_put_i32_scalar(g_int, "has_integrals", 0) &&
             ol_put_i32_attr(g_approx, "present", 0) &&
             ol_put_str_scalar(g_aim, "status", "pending") &&
             ol_put_i32_scalar(g_aim, "has_topology", 0) &&
             ol_put_i32_scalar(g_aim, "has_basins", 0) &&
             ol_put_i32_scalar(g_aim, "has_iqa", 0) &&
             ol_put_str_scalar(g_meta, "producer", "openLOWDIN") &&
             ol_put_str_scalar(g_meta, "format_version", "1.0.0") &&
             ol_put_str_scalar(g_meta, "molecule_title", doc->title) &&
             ol_put_str_scalar(g_meta, "wfx_source_tag", "AIM-WFX-3.0") &&
             ol_put_i32_scalar(g_fld, "has_ext_field_frame", 0) &&
             ol_put_f64_arr(g_fld, "ext_efield_au", 1, d3, z3) &&
             ol_put_f64_arr(g_fld, "ext_bfield_au", 1, d3, z3) &&
             ol_put_i32_scalar(g_fld, "london_giao", 0);
    }

    if (ok && doc->n_atoms > 0) {
        hsize_t da[1] = { (hsize_t)doc->n_atoms };
        hsize_t dc[2] = { (hsize_t)doc->n_atoms, 3u };
        ok = ol_put_i32_scalar(g_geom, "n_atoms", doc->n_atoms) &&
             ol_put_f64_arr(g_geom, "atomic_numbers", 1, da, doc->atomic_numbers) &&
             ol_put_f64_arr(g_geom, "nuclear_charges", 1, da, doc->nuclear_charges) &&
             ol_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, doc->atom_xyz);
    }

    if (ok) {
        ok = ol_put_str_scalar(g_sys, "title", doc->title) &&
             ol_put_str_scalar(g_sys, "keywords", "GTO") &&
             ol_put_str_scalar(g_sys, "model", doc->model) &&
             ol_put_f64_scalar(g_sys, "net_charge", doc->net_charge) &&
             ol_put_f64_scalar(g_sys, "n_electrons", doc->n_electrons) &&
             ol_put_i32_scalar(g_sys, "is_four_component", 0) &&
             ol_put_i32_scalar(g_sys, "is_spinor", 0) &&
             ol_put_i32_scalar(g_sys, "is_spin_free", 1) &&
             ol_put_f64_scalar(g_sys, "c_au", AIM_C_AU) &&
             ol_put_f64_scalar(g_sys, "xc_trunc_residual", 0.0) &&
             ol_put_f64_scalar(g_sys, "horizon_lambda_c", 0.0) &&
             ol_put_i32_scalar(g_sys, "pair_density_unavailable", doc->pair_density_unavailable) &&
             ol_put_i32_scalar(g_sys, "no_exchange", doc->no_exchange) &&
             ol_put_i32_scalar(g_sys, "xc_tier", doc->xc_tier) &&
             ol_put_f64_scalar(g_sys, "energy_hartree", doc->energy_hartree) &&
             ol_put_f64_scalar(g_sys, "virial_ratio", doc->virial_ratio) &&
             ol_put_i32_scalar(g_sys, "n_alpha_electrons", doc->n_alpha) &&
             ol_put_i32_scalar(g_sys, "n_beta_electrons", doc->n_beta) &&
             ol_put_i32_scalar(g_sys, "multiplicity", doc->multiplicity) &&
             ol_put_str_scalar(g_sys, "aim_extended_wfx_version", "AIM-WFX-3.0");
    }

    if (ok && doc->has_e_state_1rdm && doc->e_state_1rdm_dimension > 0 && doc->e_state_1rdm) {
        hid_t gss = ol_group_create(g_rdm, "state_specific_1rdm");
        int32_t state_idx[1] = {doc->e_state_1rdm_index};
        char kind[32] = {0};
        hsize_t ds[1] = {1u};
        hsize_t dm[3] = {1u, (hsize_t)doc->e_state_1rdm_dimension, (hsize_t)doc->e_state_1rdm_dimension};
        (void)snprintf(kind, sizeof(kind), "%s", doc->e_state_1rdm_kind);
        if (gss < 0) {
            ok = 0;
        } else {
            ok = ol_put_i32_scalar(gss, "block_count", 1) &&
                 ol_put_i32_scalar(gss, "dimension", doc->e_state_1rdm_dimension) &&
                 ol_put_i32_arr(gss, "state_index", 1, ds, state_idx) &&
                 ol_put_str_arr(gss, "kind", 1u, sizeof(kind), kind) &&
                 ol_put_f64_arr(gss, "matrices", 3, dm, doc->e_state_1rdm);
        }
        if (gss >= 0) H5Gclose(gss);
    }

    if (ok && doc->has_e_active_2rdm && doc->n_e_active > 0 && doc->e_active_rdm2) {
        hid_t ga2 = ol_group_create(g_rdm, "active_2rdm");
        int32_t active_idx[64], state_idx[1] = {0};
        int32_t n = doc->n_e_active;
        hsize_t da[1] = {(hsize_t)n};
        hsize_t ds[1] = {1u};
        hsize_t dt[5] = {1u, (hsize_t)n, (hsize_t)n, (hsize_t)n, (hsize_t)n};
        if (ga2 < 0 || n > 64) {
            ok = 0;
        } else {
            for (int32_t i = 0; i < n; ++i) active_idx[i] = i;
            ok = ol_put_i32_scalar(ga2, "n_active", n) &&
                 ol_put_i32_arr(ga2, "active_mo_indices", 1, da, active_idx) &&
                 ol_put_i32_scalar(ga2, "block_count", 1) &&
                 ol_put_i32_arr(ga2, "state_index", 1, ds, state_idx) &&
                 ol_put_f64_arr(ga2, "tensors", 5, dt, doc->e_active_rdm2);
        }
        if (ga2 >= 0) H5Gclose(ga2);
    }

    if (ok) ok = ol_write_rdm_archive(g_rdm, doc);

    if (ok && doc->has_electrons && doc->n_e_prims > 0 && doc->n_e_mo > 0) {
        hid_t g_es = ol_group_create(g_bas, "electronic_scalar");
        hid_t g_un = (g_es >= 0) ? ol_group_create(g_es, "unrolled_primitives") : -1;
        if (g_es < 0 || g_un < 0) {
            ok = 0;
        } else {
            hsize_t dp[1] = { (hsize_t)doc->n_e_prims };
            ok = ol_put_i32_scalar(g_un, "n_primitives", doc->n_e_prims) &&
                 ol_put_i32_arr(g_un, "center_index", 1, dp, doc->e_ctr0) &&
                 ol_put_i32_arr(g_un, "lx", 1, dp, doc->e_lx) &&
                 ol_put_i32_arr(g_un, "ly", 1, dp, doc->e_ly) &&
                 ol_put_i32_arr(g_un, "lz", 1, dp, doc->e_lz) &&
                 ol_put_f64_arr(g_un, "exponents", 1, dp, doc->e_exp);
        }
        if (ok && !doc->separate_e_spin_shells) {
            ok = ol_write_contracted_shell_archive(g_es, &doc->e_basis);
        }
        if (g_un >= 0) H5Gclose(g_un);
        if (g_es >= 0) H5Gclose(g_es);
        if (ok && doc->separate_e_spin_shells) {
            ok = ol_write_spin_contracted_shell_archive(g_bas, "electronic_alpha", &doc->e_basis) &&
                 ol_write_spin_contracted_shell_archive(g_bas, "electronic_beta", &doc->e_beta_basis);
        }

        if (ok) {
            hsize_t dno[1] = { (hsize_t)doc->n_e_mo };
            hsize_t dmc[2] = { (hsize_t)doc->n_e_mo, (hsize_t)doc->n_e_prims };
            char *sbuf = (char *)calloc((size_t)doc->n_e_mo * 16u, 1u);
            if (!sbuf) {
                ok = 0;
            } else {
                for (int32_t im = 0; im < doc->n_e_mo; ++im) {
                    const char *lbl = "Alpha and Beta";
                    if (doc->e_mo_spin[im] == 1) lbl = "Alpha";
                    else if (doc->e_mo_spin[im] == 2) lbl = "Beta";
                    (void)snprintf(sbuf + (size_t)im * 16u, 16u, "%s", lbl);
                }
                ok = ol_put_i32_scalar(g_orb, "mo_count", doc->n_e_mo) &&
                     ol_put_f64_arr(g_orb, "occupations", 1, dno, doc->e_mo_occ) &&
                     ol_put_f64_arr(g_orb, "prim_coeffs_re", 2, dmc, doc->e_mo_coeffs) &&
                     ol_put_str_arr(g_orb, "spin_types", (size_t)doc->n_e_mo, 16u, sbuf) &&
                     ol_put_f64_arr(g_orb, "energies_hartree", 1, dno, doc->e_mo_energy);
                if (ok && doc->has_e_state_1rdm) {
                    ok = ol_put_i32_scalar(g_orb, "extended_mo_count", doc->n_e_mo) &&
                         ol_put_f64_arr(g_orb, "extended_prim_coeffs_re", 2, dmc, doc->e_mo_coeffs);
                }
                free(sbuf);
            }
        }
    }

    if (ok && doc->n_species > 0) {
        ok = ol_put_str_scalar(g_mc, "coordinate_frame", "body_frame") &&
             ol_put_i32_scalar(g_mc, "rdm_norm", 1) &&
             ol_put_i32_scalar(g_mc, "n_species", doc->n_species);
        for (int32_t s = 0; ok && s < doc->n_species; ++s) {
            const ol_species_rec *sp = &doc->species[s];
            char gname[32];
            (void)snprintf(gname, sizeof(gname), "species_%d", (int)s);
            hid_t gs = ol_group_create(g_mc, gname);
            if (gs < 0) {
                ok = 0;
                break;
            }
            hsize_t dc[2] = { (hsize_t)sp->n_prims, 3u };
            hsize_t dp[1] = { (hsize_t)sp->n_prims };
            ok = ol_put_str_scalar(gs, "symbol", sp->symbol) &&
                 ol_put_f64_scalar(gs, "mass_me", sp->mass_me) &&
                 ol_put_f64_scalar(gs, "charge", sp->charge) &&
                 ol_put_f64_scalar(gs, "spin", sp->spin) &&
                 ol_put_str_scalar(gs, "statistics", sp->statistics) &&
                 ol_put_f64_scalar(gs, "n_particles", sp->n_particles) &&
                 ol_put_i32_scalar(gs, "n_prims", sp->n_prims) &&
                 ol_put_f64_arr(gs, "coordinates_bohr", 2, dc, sp->coord_bohr) &&
                 ol_put_i32_arr(gs, "lx", 1, dp, sp->lx) &&
                 ol_put_i32_arr(gs, "ly", 1, dp, sp->ly) &&
                 ol_put_i32_arr(gs, "lz", 1, dp, sp->lz) &&
                 ol_put_f64_arr(gs, "exponents", 1, dp, sp->exponents);
            if (ok) ok = ol_write_contracted_shell_archive(gs, &sp->basis);
            if (ok && sp->n_orb > 0 && sp->occ && sp->orb_coeffs) {
                hsize_t dno[1] = { (hsize_t)sp->n_orb };
                hsize_t dmc[2] = { (hsize_t)sp->n_orb, (hsize_t)sp->n_prims };
                ok = ol_put_i32_scalar(gs, "n_orb", sp->n_orb) &&
                     ol_put_f64_arr(gs, "occ", 1, dno, sp->occ) &&
                     ol_put_f64_arr(gs, "orb_coeffs", 2, dmc, sp->orb_coeffs);
            }
            if (ok && sp->has_ea_2rdm && sp->gamma_ea) {
                size_t ne2 = (size_t)sp->ea_n_e_orb * (size_t)sp->ea_n_e_orb;
                size_t na2 = (size_t)sp->ea_n_sp_orb * (size_t)sp->ea_n_sp_orb;
                hsize_t dea[1] = { (hsize_t)(ne2 * na2) };
                ok = ol_put_i32_scalar(gs, "has_ea_2rdm", 1) &&
                     ol_put_i32_scalar(gs, "ea_n_e_orb", sp->ea_n_e_orb) &&
                     ol_put_i32_scalar(gs, "ea_n_sp_orb", sp->ea_n_sp_orb) &&
                     ol_put_f64_arr(gs, "gamma_ea", 1, dea, sp->gamma_ea);
            }
            H5Gclose(gs);
        }
    }

    /* host energy manifest (DIRAC contract): /system/native_energy_terms */
    if (ok && doc->n_terms > 0) {
        hid_t g_nt = ol_group_create(g_sys, "native_energy_terms");
        if (g_nt < 0) {
            ok = 0;
        } else {
            hsize_t dn[1] = { (hsize_t)doc->n_terms };
            ok = ol_put_str_scalar(g_nt, "state", doc->terms_state) &&
                 ol_put_str_scalar(g_nt, "identity", doc->terms_identity) &&
                 ol_put_str_arr(g_nt, "names", (size_t)doc->n_terms, 32u, (const char *)doc->term_names) &&
                 ol_put_f64_arr(g_nt, "values_hartree", 1, dn, doc->term_values);
            H5Gclose(g_nt);
        }
    }

    /* operator record, finest energy table and quantum reference centres: /multicomponent/... */
    if (ok && (doc->n_kv > 0 || doc->n_op_species > 0)) {
        hid_t g_op = ol_group_create(g_mc, "operator");
        if (g_op < 0) {
            ok = 0;
        } else {
            for (int32_t i = 0; ok && i < doc->n_kv; ++i)
                ok = ol_put_str_scalar(g_op, doc->kv[i].key, doc->kv[i].value);
            ok = ok && ol_put_i32_scalar(g_op, "species_count", doc->n_op_species);
            for (int32_t i = 0; ok && i < doc->n_op_species; ++i) {
                const ol_op_species_rec *sp = &doc->op_species[i];
                char gname[40];
                (void)snprintf(gname, sizeof(gname), "species_%d", (int)sp->index);
                hid_t gs = ol_group_create(g_op, gname);
                if (gs < 0) { ok = 0; break; }
                ok = ol_put_i32_scalar(gs, "index", sp->index) &&
                     ol_put_str_scalar(gs, "symbol", sp->symbol) &&
                     ol_put_str_scalar(gs, "kind", sp->kind) &&
                     ol_put_f64_scalar(gs, "mass_me", sp->mass_me) &&
                     ol_put_f64_scalar(gs, "charge", sp->charge) &&
                     ol_put_f64_scalar(gs, "spin", sp->spin) &&
                     ol_put_str_scalar(gs, "statistics", sp->statistics) &&
                     ol_put_f64_scalar(gs, "particle_count", sp->n_particles) &&
                     ol_put_str_scalar(gs, "spin_sector", sp->spin_sector) &&
                     ol_put_i32_scalar(gs, "n_alpha", sp->n_alpha) &&
                     ol_put_i32_scalar(gs, "n_beta", sp->n_beta);
                if (ok && sp->n_ref > 0) {
                    hsize_t dr[1] = { (hsize_t)sp->n_ref };
                    ok = ol_put_i32_arr(gs, "reference_centers", 1, dr, sp->ref_centres);
                }
                H5Gclose(gs);
            }
            H5Gclose(g_op);
        }
    }
    if (ok && doc->n_ref_centres > 0) {
        hid_t g_rc = ol_group_create(g_mc, "quantum_reference_centers");
        if (g_rc < 0) {
            ok = 0;
        } else {
            hsize_t dr[1] = { (hsize_t)doc->n_ref_centres };
            ok = ol_put_i32_arr(g_rc, "centre_index", 1, dr, doc->ref_centre) &&
                 ol_put_i32_arr(g_rc, "species_index", 1, dr, doc->ref_species) &&
                 ol_put_i32_arr(g_rc, "particle_index", 1, dr, doc->ref_particle);
            H5Gclose(g_rc);
        }
    }
    if (ok && doc->n_components > 0) {
        hid_t g_ec = ol_group_create(g_mc, "energy_components");
        if (g_ec < 0) {
            ok = 0;
        } else {
            size_t n = (size_t)doc->n_components;
            char *cls = (char *)calloc(n, 32u), *sa = (char *)calloc(n, 32u), *sb = (char *)calloc(n, 32u);
            double *val = (double *)calloc(n, sizeof(double));
            if (!cls || !sa || !sb || !val) {
                ok = 0;
            } else {
                for (size_t k = 0; k < n; ++k) {
                    memcpy(cls + k * 32u, doc->components[k].cls, 31u);
                    memcpy(sa + k * 32u, doc->components[k].species_a, 31u);
                    memcpy(sb + k * 32u, doc->components[k].species_b, 31u);
                    val[k] = doc->components[k].value;
                }
                hsize_t dn[1] = { (hsize_t)n };
                ok = ol_put_str_scalar(g_ec, "state", doc->comp_state) &&
                     ol_put_str_scalar(g_ec, "identity", doc->comp_identity) &&
                     ol_put_str_arr(g_ec, "class", n, 32u, cls) &&
                     ol_put_str_arr(g_ec, "species_a", n, 32u, sa) &&
                     ol_put_str_arr(g_ec, "species_b", n, 32u, sb) &&
                     ol_put_f64_arr(g_ec, "values_hartree", 1, dn, val);
            }
            free(cls); free(sa); free(sb); free(val);
            H5Gclose(g_ec);
        }
    }

    if (g_pass >= 0) H5Gclose(g_pass);
    if (g_resp >= 0) H5Gclose(g_resp);
    if (g_traj >= 0) H5Gclose(g_traj);
    if (g_meta >= 0) H5Gclose(g_meta);
    if (g_aim  >= 0) H5Gclose(g_aim);
    if (g_approx >= 0) H5Gclose(g_approx);
    if (g_int  >= 0) H5Gclose(g_int);
    if (g_mc   >= 0) H5Gclose(g_mc);
    if (g_fld  >= 0) H5Gclose(g_fld);
    if (g_rdm  >= 0) H5Gclose(g_rdm);
    if (g_orb  >= 0) H5Gclose(g_orb);
    if (g_bas  >= 0) H5Gclose(g_bas);
    if (g_sys  >= 0) H5Gclose(g_sys);
    if (g_geom >= 0) H5Gclose(g_geom);
    H5Fclose(fid);

    return ok ? 0 : -1;
}

int32_t openlowdin_aim_h5_doc_write(void *doc_ptr, const char *out_path)
{
    const ol_aim_h5_doc *doc = (const ol_aim_h5_doc *)doc_ptr;
    if (!doc || !out_path || !*out_path) return -1;

    size_t plen = strlen(out_path);
    char *tmp_path = (char *)malloc(plen + 64u);
    if (!tmp_path) return -2;
    (void)snprintf(tmp_path, plen + 64u, "%s.tmp.%ld", out_path, (long)getpid());

    pthread_mutex_lock(&g_ol_h5_mutex);
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    H5Eget_auto2(H5E_DEFAULT, &old_func, &old_client);
    H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
    int rc = ol_write_h5_locked(doc, tmp_path);
    H5Eset_auto2(H5E_DEFAULT, old_func, old_client);
    pthread_mutex_unlock(&g_ol_h5_mutex);

    if (rc != 0) {
        (void)remove(tmp_path);
        free(tmp_path);
        return rc;
    }
    if (rename(tmp_path, out_path) != 0) {
        (void)remove(tmp_path);
        free(tmp_path);
        return -1;
    }
    free(tmp_path);
    return 0;
}

int32_t openlowdin_aim_h5_is_enabled(void) { return 1; }

#else

int32_t openlowdin_aim_h5_doc_write(void *doc_ptr, const char *out_path)
{
    (void)doc_ptr;
    (void)out_path;
    return -1;
}

int32_t openlowdin_aim_h5_is_enabled(void) { return 0; }

#endif
