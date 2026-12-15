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
    int32_t  n_orb;
    double  *occ;         /* [n_orb] */
    double  *orb_coeffs;  /* [n_orb * n_prims] */
    int32_t  has_ea_2rdm;
    int32_t  ea_n_e_orb;
    int32_t  ea_n_sp_orb;
    double  *gamma_ea;    /* [ea_n_e_orb^2 * ea_n_sp_orb^2] */
} ol_species_rec;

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

    int32_t  n_e_mo;
    double  *e_mo_occ;        /* [n_e_mo] */
    double  *e_mo_energy;     /* [n_e_mo] */
    int32_t *e_mo_spin;       /* [n_e_mo] */
    double  *e_mo_coeffs;     /* [n_e_mo * n_e_prims] */

    int32_t  has_e_active_2rdm;
    int32_t  n_e_active;
    double  *e_active_rdm2;   /* [n_e_active^4], row-major */

    int32_t  n_species;
    int32_t  cap_species;
    ol_species_rec *species;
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
    free(doc->e_active_rdm2);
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
        if (g_un >= 0) H5Gclose(g_un);
        if (g_es >= 0) H5Gclose(g_es);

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
