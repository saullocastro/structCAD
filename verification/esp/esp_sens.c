/* esp_sens - geometric sensitivities of an OpenCSM model at its tessellation points
 *
 *   esp_sens model.csm out.json size chord angle [-force_fd h] [-check h]
 *
 * size, chord, angle : EGADS tessellation parameters (absolute max edge length, max sag, max angle in degrees)
 * -force_fd h : never use the analytic route; OpenCSM finite differences (one-sided) with step h
 * -check h    : compare the normal velocities with the central difference of steps +h and -h, and store the
 *               largest difference in "fd_check"
 *
 * For every design parameter: ocsmSetVelD, ocsmBuild (propagates the velocities), then
 *   "tessvel" = ocsmGetTessVel : full velocity of the tessellation points (the tangential part is a convention).
 *                                Inside trimmed curved faces OpenCSM interpolates the tangential correction of the
 *                                boundary in xyz without projecting it on the local tangent plane, so there even
 *                                its NORMAL component is wrong (O(0.1)). Compare "geomvel", not this one.
 *   "geomvel" = ocsmGetVel     : configuration sensitivity; normal component only on faces, component
 *                                perpendicular to the tangent on edges, full vector on nodes
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "egads.h"
#include "common.h"
#include "OpenCSM.h"

static void die(const char *what, int status)
{
    fprintf(stderr, "ERROR: %s -> %d (%s)\n", what, status, ocsmGetText(status));
    exit(1);
}
#define CHK(call) do { int s_ = (call); if (s_ < 0) die(#call, s_); } while (0)

static void put(FILE *fp, const char *key, const double *v, int n, int m)
{
    fprintf(fp, "\"%s\":[", key);
    for (int i = 0; i < n; i++) {
        fprintf(fp, i ? ",[" : "[");
        for (int k = 0; k < m; k++) {
            if (isfinite(v[m*i+k])) fprintf(fp, k ? ",%.17g" : "%.17g", v[m*i+k]);
            else                    fprintf(fp, k ? ",null"  : "null");
        }
        fprintf(fp, "]");
    }
    fprintf(fp, "]");
}

/* outward unit normal; at a singular point of the chart (pole, apex) it is evaluated slightly inside */
static int face_normal(ego eface, int mtype, const double *uv, const double *range, double *n)
{
    double d[18], q[2] = {uv[0], uv[1]};
    int    singular = 0;
    for (int it = 0; it < 3; it++) {
        CHK(EG_evaluate(eface, q, d));
        double *a = d+3, *b = d+6;
        n[0] = a[1]*b[2] - a[2]*b[1];
        n[1] = a[2]*b[0] - a[0]*b[2];
        n[2] = a[0]*b[1] - a[1]*b[0];
        double l  = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
        double la = sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]), lb = sqrt(b[0]*b[0] + b[1]*b[1] + b[2]*b[2]);
        double lm = la > lb ? la : lb;
        if (l > 1e-9*lm*lm) {
            for (int k = 0; k < 3; k++) n[k] *= mtype/l;
            return singular;
        }
        singular = 1;
        q[0] += 1e-5*(0.5*(range[0]+range[1]) - q[0]);
        q[1] += 1e-5*(0.5*(range[2]+range[3]) - q[1]);
    }
    n[0] = n[1] = n[2] = NAN;
    return singular;
}

/* build with the current velocities and tessellate the bodies on the stack with tp */
static void build(modl_T *M, const double *tp)
{
    int built = 0, nb = 0;
    CHK(ocsmBuild(M, 0, &built, &nb, NULL));
    for (int ib = 1; ib <= M->nbody; ib++) {
        if (!M->body[ib].onstack) continue;
        if (M->body[ib].etess) { EG_deleteObject(M->body[ib].etess); M->body[ib].etess = NULL; }
        CHK(EG_attributeAdd(M->body[ib].ebody, ".tParams", ATTRREAL, 3, NULL, tp, NULL));
        CHK(ocsmTessellate(M, ib));
    }
}

static int face_tess(modl_T *M, int ib, int f, const double **xyz, const double **uv, const int **ptype,
                     const int **pindx, int *ntri, const int **tris)
{
    const int *tric; int n;
    CHK(EG_getTessFace(M->body[ib].etess, f, &n, xyz, uv, ptype, pindx, ntri, tris, &tric));
    return n;
}

int main(int argc, char *argv[])
{
    if (argc < 6) { fprintf(stderr, "usage: esp_sens model.csm out.json size chord angle [-force_fd h] [-check h]\n"); return 2; }
    double tp[3] = {atof(argv[3]), atof(argv[4]), atof(argv[5])}, force_fd = 0, hcheck = 0;
    for (int i = 6; i+1 < argc; i += 2) {
        if      (!strcmp(argv[i], "-force_fd")) force_fd = atof(argv[i+1]);
        else if (!strcmp(argv[i], "-check"))    hcheck   = atof(argv[i+1]);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }

    void *modl = NULL;
    CHK(ocsmLoad(argv[1], &modl));
    modl_T *M = (modl_T*)modl;
    CHK(ocsmCheck(M));
    M->tessAtEnd = 0;
    M->forceFDs  = force_fd;
    build(M, tp);

    int maj, min, emaj, emin; const char *occ;
    ocsmVersion(&maj, &min);
    EG_revision(&emaj, &emin, &occ);

    FILE *fp = fopen(argv[2], "w");
    if (!fp) { perror(argv[2]); return 1; }
    fprintf(fp, "{\"model\":\"%s\",\"opencsm\":\"%d.%02d\",\"egads\":\"%d.%02d\",\"occt\":\"%s\",\n\"tess\":[%g,%g,%g],\n\"bodies\":[",
            argv[1], maj, min, emaj, emin, occ, tp[0], tp[1], tp[2]);

    /* geometry; every float of the tessellation is kept in ref to verify that rebuilds reproduce it */
    int nref = 0, nb = 0; double *ref = NULL;
    for (int ib = 1; ib <= M->nbody; ib++) {
        body_T *B = &M->body[ib];
        if (!B->onstack) continue;
        double mp[14] = {0};
        CHK(EG_getMassProperties(B->ebody, mp));
        fprintf(fp, "%s\n{\"ibody\":%d,\"volume\":%.17g,\"area\":%.17g,\"nodes\":[", nb++ ? "," : "", ib, mp[0], mp[1]);
        for (int i = 1; i <= B->nnode; i++)
            fprintf(fp, "%s{\"id\":%d,\"xyz\":[%.17g,%.17g,%.17g]}", i > 1 ? "," : "", i, B->node[i].x, B->node[i].y, B->node[i].z);
        fprintf(fp, "],\n\"edges\":[");
        for (int e = 1, first = 1; e <= B->nedge; e++) {
            if (B->edge[e].itype == DEGENERATE) continue;
            int n, nf; const double *x, *t; ego *faces;
            CHK(EG_getTessEdge(B->etess, e, &n, &x, &t));
            double *tg = malloc(3*n*sizeof(double)), d[18];
            for (int i = 0; i < n; i++) {
                CHK(EG_evaluate(B->edge[e].eedge, &t[i], d));
                double l = sqrt(d[3]*d[3] + d[4]*d[4] + d[5]*d[5]);
                for (int k = 0; k < 3; k++) tg[3*i+k] = l > 0 ? d[3+k]/l : NAN;
            }
            fprintf(fp, "%s\n{\"id\":%d,\"nodes\":[%d,%d],\"faces\":[", first ? "" : ",", e, B->edge[e].ibeg, B->edge[e].iend);
            first = 0;
            CHK(EG_getBodyTopos(B->ebody, B->edge[e].eedge, FACE, &nf, &faces));
            for (int i = 0; i < nf; i++) fprintf(fp, "%s%d", i ? "," : "", EG_indexBodyTopo(B->ebody, faces[i]));
            EG_free(faces);
            fprintf(fp, "],");
            put(fp, "t", t, n, 1);        fprintf(fp, ",");
            put(fp, "xyz", x, n, 3);      fprintf(fp, ",");
            put(fp, "tangent", tg, n, 3); fprintf(fp, "}");
            free(tg);
        }
        fprintf(fp, "],\n\"faces\":[");
        for (int f = 1; f <= B->nface; f++) {
            const double *x, *uv; const int *pt, *pi, *tri; int nt, oclass, mtype, per;
            int n = face_tess(M, ib, f, &x, &uv, &pt, &pi, &nt, &tri);
            double range[4]; ego top, prev, next;
            CHK(EG_getInfo(B->face[f].eface, &oclass, &mtype, &top, &prev, &next));
            CHK(EG_getRange(B->face[f].eface, range, &per));
            double *nr = malloc(3*n*sizeof(double));
            fprintf(fp, "%s\n{\"id\":%d,\"singular\":[", f > 1 ? "," : "", f);
            for (int i = 0, c = 0; i < n; i++)
                if (face_normal(B->face[f].eface, mtype, uv+2*i, range, nr+3*i)) fprintf(fp, "%s%d", c++ ? "," : "", i);
            /* owner of each point: ptype -1 face interior, 0 node pindx, >0 point ptype (1-based) of edge pindx */
            fprintf(fp, "],\"ptype\":[");
            for (int i = 0; i < n; i++) fprintf(fp, "%s%d", i ? "," : "", pt[i]);
            fprintf(fp, "],\"pindx\":[");
            for (int i = 0; i < n; i++) fprintf(fp, "%s%d", i ? "," : "", pi[i]);
            fprintf(fp, "],\"tris\":[");
            for (int i = 0; i < nt; i++) fprintf(fp, "%s[%d,%d,%d]", i ? "," : "", tri[3*i]-1, tri[3*i+1]-1, tri[3*i+2]-1);
            fprintf(fp, "],");
            put(fp, "uv", uv, n, 2);     fprintf(fp, ",");
            put(fp, "xyz", x, n, 3);     fprintf(fp, ",");
            put(fp, "normal", nr, n, 3); fprintf(fp, "}");
            free(nr);
            ref = realloc(ref, (nref + 3*n)*sizeof(double));
            memcpy(ref + nref, x, 3*n*sizeof(double));
            nref += 3*n;
        }
        fprintf(fp, "]}");
    }

    /* sensitivities */
    fprintf(fp, "],\n\"params\":[");
    int np = 0;
    for (int ip = 1; ip <= M->npmtr; ip++) {
        if (M->pmtr[ip].type != OCSM_DESPMTR) continue;
        for (int ir = 1; ir <= M->pmtr[ip].nrow; ir++) for (int ic = 1; ic <= M->pmtr[ip].ncol; ic++) {
            double val, dot;
            printf("=== parameter %s[%d,%d]\n", M->pmtr[ip].name, ir, ic);
            CHK(ocsmGetValu(M, ip, ir, ic, &val, &dot));
            CHK(ocsmSetDtime(M, 0));                 /* drops a previous perturbation */
            CHK(ocsmSetVelD(M, 0, 0, 0, 0.0));
            CHK(ocsmSetVelD(M, ip, ir, ic, 1.0));
            build(M, tp);

            double dmax = 0; int k = 0;
            for (int ib = 1; ib <= M->nbody; ib++) {
                if (!M->body[ib].onstack) continue;
                for (int f = 1; f <= M->body[ib].nface; f++) {
                    const double *x, *uv; const int *pt, *pi, *tri; int nt;
                    int n = face_tess(M, ib, f, &x, &uv, &pt, &pi, &nt, &tri);
                    if (k + 3*n > nref) die("tessellation changed between builds", -299);
                    for (int i = 0; i < 3*n; i++, k++) dmax = fmax(dmax, fabs(x[i] - ref[k]));
                }
            }
            if (k != nref || dmax > 1e-9) die("tessellation changed between builds", -299);

            fprintf(fp, "%s\n{\"name\":\"%s\",\"row\":%d,\"col\":%d,\"value\":%.17g,\"bodies\":[", np++ ? "," : "",
                    M->pmtr[ip].name, ir, ic, val);
            double **keep = NULL; int nkeep = 0;     /* normal velocities, for -check */
            nb = 0;
            for (int ib = 1; ib <= M->nbody; ib++) {
                body_T *B = &M->body[ib];
                if (!B->onstack) continue;
                fprintf(fp, "%s{\"ibody\":%d", nb++ ? "," : "", ib);
                const int   sel[3] = {OCSM_NODE, OCSM_EDGE, OCSM_FACE}, cnt[3] = {B->nnode, B->nedge, B->nface};
                const char *nam[3] = {"nodes", "edges", "faces"};
                for (int s = 0; s < 3; s++) {
                    fprintf(fp, ",\n\"%s\":[", nam[s]);
                    for (int i = 1, first = 1; i <= cnt[s]; i++) {
                        int n = 1; const double *tv;
                        if (s == 1 && B->edge[i].itype == DEGENERATE) continue;
                        if (s > 0) CHK(ocsmGetTessNpnt(M, ib, sel[s], i, &n));
                        double *gv = malloc(3*n*sizeof(double));
                        CHK(ocsmGetTessVel(M, ib, sel[s], i, &tv));
                        fprintf(fp, "%s\n{\"id\":%d,", first ? "" : ",", i); first = 0;
                        put(fp, "tessvel", tv, n, 3); fprintf(fp, ",");
                        CHK(ocsmGetVel(M, ib, sel[s], i, n, NULL, gv));
                        put(fp, "geomvel", gv, n, 3); fprintf(fp, "}");
                        keep = realloc(keep, (nkeep+1)*sizeof(double*));
                        keep[nkeep++] = gv;
                    }
                    fprintf(fp, "]");
                }
                fprintf(fp, "}");
            }
            fprintf(fp, "],\n");
            if (M->perturb) fprintf(fp, "\"method\":\"finite_difference\",\"dtime\":%g", M->dtime);
            else            fprintf(fp, "\"method\":\"analytic\",\"dtime\":0");
            if (M->dtime == -2) die("OpenCSM could not perturb the model", -299);
            printf("=== method %s\n", M->perturb ? "finite_difference" : "analytic");

            if (hcheck > 0) {                        /* central difference of the same quantities */
                double **sum = calloc(nkeep, sizeof(double*)), err[3] = {0, 0, 0}; int ok = 1;
                for (int pass = 0; pass < 2 && ok; pass++) {
                    CHK(ocsmSetDtime(M, 0));         /* needed: replacing a perturbation resets the step to 0 */
                    int st = ocsmSetDtime(M, pass ? -hcheck : hcheck), kk = 0;
                    /* OpenCSM changes the step when the topology changes: then there is no valid check */
                    if (st < 0 || !M->perturb || fabs(M->dtime - (pass ? -hcheck : hcheck)) > 1e-15) { ok = 0; break; }
                    for (int ib = 1; ib <= M->nbody && ok; ib++) {
                        body_T *B = &M->body[ib];
                        if (!B->onstack) continue;
                        const int sel[3] = {OCSM_NODE, OCSM_EDGE, OCSM_FACE}, cnt[3] = {B->nnode, B->nedge, B->nface};
                        for (int s = 0; s < 3; s++) for (int i = 1; i <= cnt[s]; i++) {
                            int n = 1;
                            if (s == 1 && B->edge[i].itype == DEGENERATE) continue;
                            if (s > 0) CHK(ocsmGetTessNpnt(M, ib, sel[s], i, &n));
                            double *v = malloc(3*n*sizeof(double));
                            CHK(ocsmGetVel(M, ib, sel[s], i, n, NULL, v));
                            if (!pass) sum[kk] = v;
                            else {
                                for (int j = 0; j < 3*n; j++)
                                    err[s] = fmax(err[s], fabs(0.5*(v[j] + sum[kk][j]) - keep[kk][j]));
                                free(v);
                            }
                            kk++;
                        }
                    }
                }
                if (ok) fprintf(fp, ",\"fd_check\":{\"h\":%g,\"node\":%g,\"edge\":%g,\"face\":%g}", hcheck, err[0], err[1], err[2]);
                else    fprintf(fp, ",\"fd_check\":null");
                for (int i = 0; i < nkeep; i++) free(sum[i]);
                free(sum);
            }
            fprintf(fp, "}");
            for (int i = 0; i < nkeep; i++) free(keep[i]);
            free(keep);
        }
    }
    fprintf(fp, "]}\n");
    fclose(fp);
    free(ref);
    ocsmFree(M);
    ocsmFree(NULL);
    printf("=== wrote %s (%d parameters)\n", argv[2], np);
    return 0;
}
