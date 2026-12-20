/* Minimal 2D Euler solver for the init-run of the shock-geometry proposal.
 * Cell-centred FV on a body-fitted polar O-grid (eq. 4.3), half-plane with
 * symmetry on y=0. MUSCL on primitives (rho,u,v,p), limiter: minmod/vanleer/
 * vanalbada/superbee, flux: HLLC / HLLE (Einfeldt speeds), SSP-RK2 with local
 * time stepping. Case: T6 cylinder (R=1) at Mach M.
 *
 * usage: ./euler2d Mach Nth Nr limiter flux iters offset out.dat
 *   limiter: 0 minmod 1 vanleer 2 vanalbada 3 superbee   flux: 0 HLLC 1 HLLE
 *   offset : radial grid shift delta in [0,1) of a cell (Kitamura-Roe-Ismail)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define G 1.4
#define NG 2
static int Nt, Nr, lim, fluxk;
static int charrec_on = 0, consrec_on = 0, startup = 1500, symfo = 0, fullplane = 0;
static double hyb_thr = 0, pert = 0;
static double shk_thr = 0;
static double startt = 0; static int globaldt = 0, snap_every = 0; static double tmax_phys = 0, snap_dt = 0; /* GLOBALDT=1: time-accurate (one global dt), SNAP=dt_phys: write snapshots, TMAX: stop time */ /* SHKTHR: shear diffusion only where csens > thr */
static int fluxI = -1, fluxJ = -1, maskI = 0, maskJ = 0, shearI = 0, shearJ = 0; static double epsI = 1, epsJ = 1; /* per-face-direction overrides: i-faces = between rays (theta direction), j-faces = radial */
static double Minf, rmax, sigma = 2.0, CFL = 0.4;

typedef struct { double r, u, v, p; } P;
typedef struct { double q[4]; } U;

#define IDX(i, j) (((i) + NG) * (Nr + 2 * NG) + ((j) + NG))
#define VID(i, j) ((i) * (Nr + 1) + (j))

static double *xv, *yv, *xc, *yc, *area;
static double *fix, *fiy, *fjx, *fjy; /* scaled face normals (n*len) */
static U *Uc, *U1, *U0, *R;
static P *W;
static double *dtl;

static double phi(double r) {
  if (r <= 0) return 0;
  switch (lim) {
  case 0: return fmin(1, r);
  case 1: return (r + fabs(r)) / (1 + fabs(r));
  case 2: return (r * r + r) / (r * r + 1);
  default: return fmax(0, fmax(fmin(2 * r, 1), fmin(r, 2)));
  }
}
static double slope(double back, double fwd) {
  if (back * fwd <= 0) return 0;
  return phi(fwd / back) * back;
}
static P toP(U u) {
  P p; p.r = u.q[0]; p.u = u.q[1] / p.r; p.v = u.q[2] / p.r;
  p.p = (G - 1) * (u.q[3] - 0.5 * p.r * (p.u * p.u + p.v * p.v));
  return p;
}
static U toU(P p) {
  U u; u.q[0] = p.r; u.q[1] = p.r * p.u; u.q[2] = p.r * p.v;
  u.q[3] = p.p / (G - 1) + 0.5 * p.r * (p.u * p.u + p.v * p.v);
  return u;
}
static void physF(P p, double nx, double ny, double *F) {
  double un = p.u * nx + p.v * ny, E = p.p / (G - 1) + 0.5 * p.r * (p.u * p.u + p.v * p.v);
  F[0] = p.r * un; F[1] = p.r * un * p.u + p.p * nx; F[2] = p.r * un * p.v + p.p * ny;
  F[3] = (E + p.p) * un;
}
/* unit-normal numerical flux */
static void numflux(P L, P Rr, double nx, double ny, double *F, int kind, int mask, double eps, int shear) {
  double unL = L.u * nx + L.v * ny, unR = Rr.u * nx + Rr.v * ny;
  double aL = sqrt(G * L.p / L.r), aR = sqrt(G * Rr.p / Rr.r);
  double sl = sqrt(L.r), sr = sqrt(Rr.r);
  double EL = L.p / (G - 1) + 0.5 * L.r * (L.u * L.u + L.v * L.v);
  double ER = Rr.p / (G - 1) + 0.5 * Rr.r * (Rr.u * Rr.u + Rr.v * Rr.v);
  double HL = (EL + L.p) / L.r, HR = (ER + Rr.p) / Rr.r;
  double ut = (sl * L.u + sr * Rr.u) / (sl + sr), vt = (sl * L.v + sr * Rr.v) / (sl + sr);
  double Ht = (sl * HL + sr * HR) / (sl + sr);
  double unt = ut * nx + vt * ny;
  double at = sqrt(fmax((G - 1) * (Ht - 0.5 * (ut * ut + vt * vt)), 1e-12));
  double SL = fmin(unL - aL, unt - at), SR = fmax(unR + aR, unt + at);
  double FL[4], FR[4];
  physF(L, nx, ny, FL); physF(Rr, nx, ny, FR);
  if (SL >= 0) { memcpy(F, FL, sizeof FL); return; }
  if (SR <= 0) { memcpy(F, FR, sizeof FR); return; }
  U UL = toU(L), UR = toU(Rr);
  if (kind == 2) { /* Rusanov / local Lax-Friedrichs */
    U UL2 = toU(L), UR2 = toU(Rr); double sm = fmax(fabs(unL) + aL, fabs(unR) + aR);
    for (int k = 0; k < 4; k++) F[k] = 0.5 * (FL[k] + FR[k]) - 0.5 * sm * (UR2.q[k] - UL2.q[k]);
    return;
  }
  if (kind == 1) { /* HLLE */
    for (int k = 0; k < 4; k++)
      F[k] = (SR * FL[k] - SL * FR[k] + SL * SR * (UR.q[k] - UL.q[k])) / (SR - SL);
    return;
  }
  double vth = 0;
  if (shear) { /* tangential momentum and density of the HLL state */
    double tL = -L.u * ny + L.v * nx, tR = -Rr.u * ny + Rr.v * nx;
    double rh = (SR * UR.q[0] - SL * UL.q[0] - (FR[0] - FL[0])) / (SR - SL);
    double mh = (SR * (-UR.q[1] * ny + UR.q[2] * nx) - SL * (-UL.q[1] * ny + UL.q[2] * nx) - ((-FR[1] * ny + FR[2] * nx) - (-FL[1] * ny + FL[2] * nx))) / (SR - SL);
    vth = mh / rh; (void)tL; (void)tR; }
  double Ss = (Rr.p - L.p + L.r * unL * (SL - unL) - Rr.r * unR * (SR - unR)) /
              (L.r * (SL - unL) - Rr.r * (SR - unR));
  if (Ss >= 0) {
    double c = L.r * (SL - unL) / (SL - Ss);
    double Us[4] = {c, c * (L.u + (Ss - unL) * nx), c * (L.v + (Ss - unL) * ny),
                    c * (EL / L.r + (Ss - unL) * (Ss + L.p / (L.r * (SL - unL))))};
    if (shear) { double tL = -L.u * ny + L.v * nx; double dt = vth - tL; /* tangential velocity: L's -> HLL average */
      Us[1] += c * dt * (-ny); Us[2] += c * dt * nx; Us[3] += c * (0.5 * (vth * vth - tL * tL)); }
    for (int k = 0; k < 4; k++) F[k] = FL[k] + SL * (Us[k] - UL.q[k]);
  } else {
    double c = Rr.r * (SR - unR) / (SR - Ss);
    double Us[4] = {c, c * (Rr.u + (Ss - unR) * nx), c * (Rr.v + (Ss - unR) * ny),
                    c * (ER / Rr.r + (Ss - unR) * (Ss + Rr.p / (Rr.r * (SR - unR))))};
    if (shear) { double tR = -Rr.u * ny + Rr.v * nx; double dt = vth - tR;
      Us[1] += c * dt * (-ny); Us[2] += c * dt * nx; Us[3] += c * (0.5 * (vth * vth - tR * tR)); }
    for (int k = 0; k < 4; k++) F[k] = FR[k] + SR * (Us[k] - UR.q[k]);
  }
  if (mask) { /* component-wise swap to HLLE (inconsistent mass/energy mixes blow up at start-up; kept for the record) */
    double FE[4]; for (int k = 0; k < 4; k++) FE[k] = (SR * FL[k] - SL * FR[k] + SL * SR * (UR.q[k] - UL.q[k])) / (SR - SL);
    double c[4] = {F[0], F[1] * nx + F[2] * ny, -F[1] * ny + F[2] * nx, F[3]}, e[4] = {FE[0], FE[1] * nx + FE[2] * ny, -FE[1] * ny + FE[2] * nx, FE[3]};
    for (int k = 0; k < 4; k++) if (mask & (1 << k)) c[k] = e[k];
    F[0] = c[0]; F[1] = c[1] * nx - c[2] * ny; F[2] = c[1] * ny + c[2] * nx; F[3] = c[3];
  }
  if (eps < 1.0) { /* consistent blend HLLE (eps = 0) .. HLLC (eps = 1) */
    for (int k = 0; k < 4; k++) { double FE = (SR * FL[k] - SL * FR[k] + SL * SR * (UR.q[k] - UL.q[k])) / (SR - SL); F[k] = FE + eps * (F[k] - FE); }
  }
}

static P inf_state(void) { P p = {1, Minf * sqrt(G * 1.0 / 1.0), 0, 1}; return p; }
/* nondimensionalisation: rho=1, p=1 => a=sqrt(G), u=M*a */

static void fill_ghosts(U *A) {
  /* symmetry in theta (y=0 line), v flips */
  for (int k = 0; k < NG; k++)
    for (int j = 0; j < Nr; j++) {
      if (fullplane) { A[IDX(-1 - k, j)] = A[IDX(Nt - 1 - k, j)]; A[IDX(Nt + k, j)] = A[IDX(k, j)]; continue; }
      U s = A[IDX(k, j)]; s.q[2] = -s.q[2]; A[IDX(-1 - k, j)] = s;
      s = A[IDX(Nt - 1 - k, j)]; s.q[2] = -s.q[2]; A[IDX(Nt + k, j)] = s;
    }
  /* wall and outer boundaries for all i incl. i-ghosts */
  P pin = inf_state();
  for (int i = -NG; i < Nt + NG; i++) {
    int ic = fullplane ? (i + Nt) % Nt : (i < 0 ? 0 : (i >= Nt ? Nt - 1 : i));
    double nx = xc[ic * Nr], ny = yc[ic * Nr]; double nn = hypot(nx, ny); nx /= nn; ny /= nn;
    for (int k = 0; k < NG; k++) {
      P p = toP(A[IDX(i, k)]);
      double vn = p.u * nx + p.v * ny; p.u -= 2 * vn * nx; p.v -= 2 * vn * ny;
      A[IDX(i, -1 - k)] = toU(p);
      /* outer */
      double ox = xc[ic * Nr + Nr - 1], oy = yc[ic * Nr + Nr - 1], on = hypot(ox, oy);
      if (pin.u * ox / on * 1.0 < 0) A[IDX(i, Nr + k)] = toU(pin);
      else A[IDX(i, Nr + k)] = A[IDX(i, Nr - 1)];
    }
  }
}

static int frozen = 0; static double *PH; /* stored limiter coefficients per padded cell, var, direction */
static double fslope(double *ph, double b, double f) {
  if (frozen) return *ph * b;
  if (b * f <= 0) { *ph = 0; return 0; }
  *ph = phi(f / b); return *ph * b;
}

/* Characteristic-variable MUSCL at one face (normal n). Works on (rho, un, ut, p); limiter applied
 * per characteristic field of the linearised Euler system about the face-averaged state. */
static void charrec(P m2, P m1, P p0, P p1, double nx, double ny, P *Lo, P *Ro) {
  double rb = 0.5 * (m1.r + p0.r), pb = 0.5 * (m1.p + p0.p), ab = sqrt(G * pb / rb);
  double w[4][4]; P st[4] = {m2, m1, p0, p1};
  for (int k = 0; k < 4; k++) {
    w[k][0] = st[k].r; w[k][1] = st[k].u * nx + st[k].v * ny; w[k][2] = -st[k].u * ny + st[k].v * nx; w[k][3] = st[k].p;
  }
  double cb[2][4], cf[2][4]; /* characteristic differences: [0]=backward diffs at m1,p0 ; forward at m1,p0 */
  double dd[3][4]; for (int k = 0; k < 3; k++) for (int c = 0; c < 4; c++) dd[k][c] = w[k + 1][c] - w[k][c];
  double ch[3][4];
  for (int k = 0; k < 3; k++) {
    ch[k][0] = -rb / (2 * ab) * dd[k][1] + dd[k][3] / (2 * ab * ab);
    ch[k][1] = dd[k][0] - dd[k][3] / (ab * ab);
    ch[k][2] = dd[k][2];
    ch[k][3] = rb / (2 * ab) * dd[k][1] + dd[k][3] / (2 * ab * ab);
  }
  (void)cb; (void)cf;
  double sL[4], sR[4]; /* limited slopes (char space) of cell m1 (back=dd0,fwd=dd1) and p0 (back=dd1,fwd=dd2) */
  for (int c = 0; c < 4; c++) { sL[c] = slope(ch[0][c], ch[1][c]); sR[c] = slope(ch[1][c], ch[2][c]); }
  double dL[4], dR[4]; /* back to primitives: r1=[1,-a/rho,0,a^2], r2=[1,0,0,0], r3=[0,0,1,0], r4=[1,a/rho,0,a^2] */
  #define BACK(d, s) { d[0] = s[0] + s[1] + s[3]; d[1] = ab / rb * (s[3] - s[0]); d[2] = s[2]; d[3] = ab * ab * (s[0] + s[3]); }
  BACK(dL, sL) BACK(dR, sR)
  double WL[4], WR[4];
  for (int c = 0; c < 4; c++) { WL[c] = w[1][c] + 0.5 * dL[c]; WR[c] = w[2][c] - 0.5 * dR[c]; }
  Lo->r = WL[0]; Lo->u = WL[1] * nx - WL[2] * ny; Lo->v = WL[1] * ny + WL[2] * nx; Lo->p = WL[3];
  Ro->r = WR[0]; Ro->u = WR[1] * nx - WR[2] * ny; Ro->v = WR[1] * ny + WR[2] * nx; Ro->p = WR[3];
}
static void consrec(P m2, P m1, P p0, P p1, P *Lo, P *Ro) {
  U a = toU(m2), b = toU(m1), c = toU(p0), d = toU(p1), l, r;
  for (int k = 0; k < 4; k++) {
    l.q[k] = b.q[k] + 0.5 * slope(b.q[k] - a.q[k], c.q[k] - b.q[k]);
    r.q[k] = c.q[k] - 0.5 * slope(c.q[k] - b.q[k], d.q[k] - c.q[k]);
  }
  *Lo = toP(l); *Ro = toP(r);
}
static double csens(int ic) { /* max relative pressure difference to the 4 neighbours */
  int NJ = Nr + 2 * NG; double p = W[ic].p, m = 0;
  int nb[4] = {ic - NJ, ic + NJ, ic - 1, ic + 1};
  for (int q = 0; q < 4; q++) m = fmax(m, fabs(W[nb[q]].p - p) / fmin(p, W[nb[q]].p));
  return m;
}
static int nfallback;
static void residual(U *A, double *rnorm, int order) {
  fill_ghosts(A);
  int NJ = Nr + 2 * NG;
  #pragma omp parallel for
  for (int a = 0; a < (Nt + 2 * NG) * NJ; a++) W[a] = toP(A[a]);
  static double *Fi = 0, *Fj = 0;
  if (!Fi) { Fi = malloc(sizeof(double) * 4 * (Nt + 1) * Nr); Fj = malloc(sizeof(double) * 4 * Nt * (Nr + 1)); }
  /* i-faces */
  #pragma omp parallel for collapse(2)
  for (int i = 0; i <= Nt; i++)
    for (int j = 0; j < Nr; j++) {
      P m2 = W[IDX(i - 2, j)], m1 = W[IDX(i - 1, j)], p0 = W[IDX(i, j)], p1 = W[IDX(i + 1, j)];
      P L = m1, Rr = p0;
      if (order == 2) {
        int cm1 = IDX(i - 1, j), c0 = IDX(i, j); double *PHd = PH;
        #define REC(f, k) { double sL = fslope(&PHd[4 * cm1 + k], m1.f - m2.f, p0.f - m1.f), sR = fslope(&PHd[4 * c0 + k], p0.f - m1.f, p1.f - p0.f); \
          L.f = m1.f + 0.5 * sL; Rr.f = p0.f - 0.5 * sR; }
        if (symfo && !fullplane && (i < symfo || i > Nt - symfo)) { L = m1; Rr = p0; } else
        if (charrec_on) { double fx = fix[i * Nr + j], fy = fiy[i * Nr + j], fl = hypot(fx, fy); charrec(m2, m1, p0, p1, fx / fl, fy / fl, &L, &Rr); } else
        if (consrec_on) consrec(m2, m1, p0, p1, &L, &Rr); else {
        REC(r, 0) REC(u, 1) REC(v, 2) REC(p, 3) }
        if (L.r <= 0 || L.p <= 0 || Rr.r <= 0 || Rr.p <= 0) { L = m1; Rr = p0; }
      }
      double nx = fix[i * Nr + j], ny = fiy[i * Nr + j], len = hypot(nx, ny);
      double F[4]; int fk = fluxI >= 0 ? fluxI : fluxk;
      int kind = (hyb_thr > 0 && (csens(IDX(i - 1, j)) > hyb_thr || csens(IDX(i, j)) > hyb_thr)) ? 2 : fk;
      numflux(L, Rr, nx / len, ny / len, F, kind, maskI, epsI, shearI && (shk_thr <= 0 || csens(IDX(i - 1, j)) > shk_thr || csens(IDX(i, j)) > shk_thr));
      for (int k = 0; k < 4; k++) Fi[4 * (i * Nr + j) + k] = F[k] * len;
    }
  #pragma omp parallel for collapse(2)
  for (int i = 0; i < Nt; i++)
    for (int j = 0; j <= Nr; j++) {
      P m2 = W[IDX(i, j - 2)], m1 = W[IDX(i, j - 1)], p0 = W[IDX(i, j)], p1 = W[IDX(i, j + 1)];
      P L = m1, Rr = p0;
      if (order == 2) {
        int cm1 = IDX(i, j - 1), c0 = IDX(i, j); double *PHd = PH + 4 * (size_t)(Nt + 2 * NG) * (Nr + 2 * NG);
        if (charrec_on) { double fx = fjx[i * (Nr + 1) + j], fy = fjy[i * (Nr + 1) + j], fl = hypot(fx, fy); charrec(m2, m1, p0, p1, fx / fl, fy / fl, &L, &Rr); } else
        if (consrec_on) consrec(m2, m1, p0, p1, &L, &Rr); else {
        REC(r, 0) REC(u, 1) REC(v, 2) REC(p, 3) }
        if (L.r <= 0 || L.p <= 0 || Rr.r <= 0 || Rr.p <= 0) { L = m1; Rr = p0; }
      }
      double nx = fjx[i * (Nr + 1) + j], ny = fjy[i * (Nr + 1) + j], len = hypot(nx, ny);
      double F[4]; int fk = fluxJ >= 0 ? fluxJ : fluxk;
      int kind = (hyb_thr > 0 && (csens(IDX(i, j - 1)) > hyb_thr || csens(IDX(i, j)) > hyb_thr)) ? 2 : fk;
      numflux(L, Rr, nx / len, ny / len, F, kind, maskJ, epsJ, shearJ && (shk_thr <= 0 || csens(IDX(i, j - 1)) > shk_thr || csens(IDX(i, j)) > shk_thr));
      for (int k = 0; k < 4; k++) Fj[4 * (i * (Nr + 1) + j) + k] = F[k] * len;
    }
  double rn = 0;
  #pragma omp parallel for collapse(2) reduction(+ : rn)
  for (int i = 0; i < Nt; i++)
    for (int j = 0; j < Nr; j++) {
      U r; double sum[4];
      for (int k = 0; k < 4; k++) {
        sum[k] = Fi[4 * ((i + 1) * Nr + j) + k] - Fi[4 * (i * Nr + j) + k] +
                 Fj[4 * (i * (Nr + 1) + j + 1) + k] - Fj[4 * (i * (Nr + 1) + j) + k];
        r.q[k] = -sum[k] / area[i * Nr + j];
      }
      R[IDX(i, j)] = r; rn += r.q[0] * r.q[0];
    }
  *rnorm = sqrt(rn / (Nt * Nr));
  (void)nfallback;
}

static void local_dt(void) {
  #pragma omp parallel for collapse(2)
  for (int i = 0; i < Nt; i++)
    for (int j = 0; j < Nr; j++) {
      P p = toP(Uc[IDX(i, j)]); double a = sqrt(G * p.p / p.r), s = 0;
      double n1x = fix[(i + 1) * Nr + j] + fix[i * Nr + j], n1y = fiy[(i + 1) * Nr + j] + fiy[i * Nr + j];
      double n2x = fjx[i * (Nr + 1) + j + 1] + fjx[i * (Nr + 1) + j], n2y = fjy[i * (Nr + 1) + j + 1] + fjy[i * (Nr + 1) + j];
      /* sum_f (|un|+a) l / 2 */
      double l1 = 0.5 * (hypot(fix[(i + 1) * Nr + j], fiy[(i + 1) * Nr + j]) + hypot(fix[i * Nr + j], fiy[i * Nr + j]));
      double l2 = 0.5 * (hypot(fjx[i * (Nr + 1) + j + 1], fjy[i * (Nr + 1) + j + 1]) + hypot(fjx[i * (Nr + 1) + j], fjy[i * (Nr + 1) + j]));
      s = (fabs(p.u * n1x + p.v * n1y) * 0.5 + a * l1) + (fabs(p.u * n2x + p.v * n2y) * 0.5 + a * l2);
      s = s; dtl[i * Nr + j] = CFL * area[i * Nr + j] / s;
    }
}

int main(int argc, char **argv) {
  if (argc < 9) { fprintf(stderr, "usage: Mach Nth Nr limiter flux iters offset out\n"); return 1; }
  Minf = atof(argv[1]); Nt = atoi(argv[2]); Nr = atoi(argv[3]); lim = atoi(argv[4]);
  fluxk = atoi(argv[5]); int iters = atoi(argv[6]); double delta = atof(argv[7]);
  { char *rc = getenv("RECON"); charrec_on = rc && !strcmp(rc, "char"); consrec_on = rc && !strcmp(rc, "cons"); }
  if (getenv("STARTUP")) startup = atoi(getenv("STARTUP"));
  if (getenv("HYB")) hyb_thr = atof(getenv("HYB"));
  if (getenv("FLUXI")) fluxI = atoi(getenv("FLUXI"));
  if (getenv("FLUXJ")) fluxJ = atoi(getenv("FLUXJ"));
  if (getenv("MASKI")) maskI = atoi(getenv("MASKI"));
  if (getenv("MASKJ")) maskJ = atoi(getenv("MASKJ"));
  if (getenv("EPSI")) epsI = atof(getenv("EPSI"));
  if (getenv("EPSJ")) epsJ = atof(getenv("EPSJ"));
  if (getenv("SHKTHR")) shk_thr = atof(getenv("SHKTHR"));
  if (getenv("SHEARI")) shearI = atoi(getenv("SHEARI"));
  if (getenv("SHEARJ")) shearJ = atoi(getenv("SHEARJ"));
  if (getenv("SYMFO")) symfo = atoi(getenv("SYMFO"));
  if (getenv("FULL")) fullplane = atoi(getenv("FULL"));
  if (getenv("PERT")) pert = atof(getenv("PERT"));
  if (getenv("CFL")) CFL = atof(getenv("CFL"));
  rmax = Minf < 8 ? 4.0 : 5.0;
  int nv = (Nt + 1) * (Nr + 1);
  xv = malloc(nv * 8); yv = malloc(nv * 8);
  /* radial stretching (4.3); delta shifts the radial lines by delta of first cell */
  double *rj = malloc((Nr + 1) * 8);
  for (int j = 0; j <= Nr; j++) {
    double eta = (double)j / Nr;
    rj[j] = 1.0 + (rmax - 1.0) * (exp(sigma * eta) - 1) / (exp(sigma) - 1);
  }
  for (int i = 0; i <= Nt; i++)
    for (int j = 0; j <= Nr; j++) {
      double th = (fullplane ? 2 * M_PI : M_PI) * i / Nt, r = rj[j];
      if (j > 0 && j < Nr) r += delta * (rj[j + 1] - rj[j]);
      xv[VID(i, j)] = -r * cos(th); yv[VID(i, j)] = r * sin(th);
    }
  int nc = Nt * Nr;
  xc = malloc(nc * 8); yc = malloc(nc * 8); area = malloc(nc * 8);
  fix = malloc((Nt + 1) * Nr * 8); fiy = malloc((Nt + 1) * Nr * 8);
  fjx = malloc(Nt * (Nr + 1) * 8); fjy = malloc(Nt * (Nr + 1) * 8);
  dtl = malloc(nc * 8);
  for (int i = 0; i < Nt; i++)
    for (int j = 0; j < Nr; j++) {
      int a = VID(i, j), b = VID(i + 1, j), c = VID(i + 1, j + 1), d = VID(i, j + 1);
      xc[i * Nr + j] = 0.25 * (xv[a] + xv[b] + xv[c] + xv[d]);
      yc[i * Nr + j] = 0.25 * (yv[a] + yv[b] + yv[c] + yv[d]);
      area[i * Nr + j] = fabs(0.5 * ((xv[a] * yv[b] - xv[b] * yv[a]) + (xv[b] * yv[c] - xv[c] * yv[b]) +
                                      (xv[c] * yv[d] - xv[d] * yv[c]) + (xv[d] * yv[a] - xv[a] * yv[d])));
    }
  for (int i = 0; i <= Nt; i++)
    for (int j = 0; j < Nr; j++) {
      int a = VID(i, j), b = VID(i, j + 1);
      double nx = yv[b] - yv[a], ny = -(xv[b] - xv[a]);
      double mx = 0.5 * (xv[a] + xv[b]), my = 0.5 * (yv[a] + yv[b]);
      double rx, ry;
      if (i < Nt) { rx = xc[i * Nr + j] - mx; ry = yc[i * Nr + j] - my; }
      else { rx = mx - xc[(Nt - 1) * Nr + j]; ry = my - yc[(Nt - 1) * Nr + j]; }
      if (nx * rx + ny * ry < 0) { nx = -nx; ny = -ny; }
      fix[i * Nr + j] = nx; fiy[i * Nr + j] = ny;
    }
  for (int i = 0; i < Nt; i++)
    for (int j = 0; j <= Nr; j++) {
      int a = VID(i, j), b = VID(i + 1, j);
      double nx = yv[b] - yv[a], ny = -(xv[b] - xv[a]);
      double mx = 0.5 * (xv[a] + xv[b]), my = 0.5 * (yv[a] + yv[b]);
      double rx, ry;
      if (j < Nr) { rx = xc[i * Nr + j] - mx; ry = yc[i * Nr + j] - my; }
      else { rx = mx - xc[i * Nr + Nr - 1]; ry = my - yc[i * Nr + Nr - 1]; }
      if (nx * rx + ny * ry < 0) { nx = -nx; ny = -ny; }
      fjx[i * (Nr + 1) + j] = nx; fjy[i * (Nr + 1) + j] = ny;
    }
  size_t tot = (size_t)(Nt + 2 * NG) * (Nr + 2 * NG);
  Uc = calloc(tot, sizeof(U)); U1 = calloc(tot, sizeof(U)); R = calloc(tot, sizeof(U)); W = calloc(tot, sizeof(P));
  PH = calloc(8 * tot, sizeof(double));
  int freeze_it = argc > 9 ? atoi(argv[9]) : 0;
  for (size_t a = 0; a < tot; a++) Uc[a] = toU(inf_state());
  if (pert > 0) for (int i = 0; i < Nt; i++) for (int j = 0; j < Nr; j++) { /* seed v with a smooth asymmetric pattern */
    P pp = toP(Uc[IDX(i, j)]); pp.v += pert * sin(2 * M_PI * 3.0 * i / Nt + 0.7) * sin(0.1 * j); Uc[IDX(i, j)] = toU(pp); }
  FILE *hist = fopen("residual.log", "w");
  double r0 = 0, tphys = 0, next_snap = 0; int nsnap = 0;
  if (getenv("GLOBALDT")) globaldt = atoi(getenv("GLOBALDT"));
  if (getenv("SNAP")) snap_dt = atof(getenv("SNAP"));
  if (getenv("TMAX")) tmax_phys = atof(getenv("TMAX"));
  if (getenv("STARTT")) startt = atof(getenv("STARTT"));
  if (snap_dt > 0) { if (system("mkdir -p snaps")) {} }
  for (int it = 1; it <= iters; it++) {
    if (freeze_it && it > freeze_it) frozen = 1;
    int order = it < startup ? 1 : 2; /* first-order start-up */
    if (globaldt && startt > 0) order = tphys < startt ? 1 : 2; /* time-accurate runs: first order until physical time STARTT */
    double rn;
    local_dt();
    if (globaldt) { double dm = 1e30; for (int q = 0; q < Nt * Nr; q++) if (dtl[q] < dm) dm = dtl[q]; for (int q = 0; q < Nt * Nr; q++) dtl[q] = dm; tphys += dm; }
    residual(Uc, &rn, order);
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < Nt; i++) for (int j = 0; j < Nr; j++)
      for (int k = 0; k < 4; k++) U1[IDX(i, j)].q[k] = Uc[IDX(i, j)].q[k] + dtl[i * Nr + j] * R[IDX(i, j)].q[k];
    double rn2; residual(U1, &rn2, order);
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < Nt; i++) for (int j = 0; j < Nr; j++)
      for (int k = 0; k < 4; k++)
        Uc[IDX(i, j)].q[k] = 0.5 * Uc[IDX(i, j)].q[k] + 0.5 * (U1[IDX(i, j)].q[k] + dtl[i * Nr + j] * R[IDX(i, j)].q[k]);
    if (it == startup || r0 == 0) r0 = rn;
    if (snap_dt > 0 && globaldt && tphys >= next_snap) { /* binary snapshot: int Nt,Nr; double t; float rho,u,v,p arrays */
      char nm[64]; snprintf(nm, sizeof nm, "snaps/s%05d.bin", nsnap++); FILE *fs = fopen(nm, "wb");
      if (fs) { fwrite(&Nt, 4, 1, fs); fwrite(&Nr, 4, 1, fs); fwrite(&tphys, 8, 1, fs);
        for (int k = 0; k < 4; k++) for (int i = 0; i < Nt; i++) for (int j = 0; j < Nr; j++) { P p = toP(Uc[IDX(i, j)]); float v = k == 0 ? p.r : k == 1 ? p.u : k == 2 ? p.v : p.p; fwrite(&v, 4, 1, fs); } fclose(fs); }
      next_snap += snap_dt; }
    if (tmax_phys > 0 && tphys >= tmax_phys) { fprintf(stderr, "reached t=%g at iter %d\n", tphys, it); break; }
    if (it % 200 == 0) { fprintf(hist, "%d %.6e\n", it, rn); fflush(hist); }
    if (it % 100 == 0) { /* shock radius on flank rays: outermost crossing of rho=2 */
      static FILE *sp = 0; if (!sp) sp = fopen("shockpos.log", "w");
      int rays[3] = {Nt / 9, Nt * 27 / 96, Nt / 2 - 1}; fprintf(sp, "%d", it);
      for (int q = 0; q < 3; q++) { int i = rays[q], j = Nr - 2; double rs = 0;
        while (j > 0 && Uc[IDX(i, j)].q[0] < 2.0) j--;
        double a = Uc[IDX(i, j)].q[0], b = Uc[IDX(i, j + 1)].q[0];
        double r0 = hypot(xc[i * Nr + j], yc[i * Nr + j]), r1 = hypot(xc[i * Nr + j + 1], yc[i * Nr + j + 1]);
        rs = r0 + (a - 2.0) / (a - b) * (r1 - r0); fprintf(sp, " %.6f", rs); }
      fprintf(sp, "\n"); fflush(sp);
      { static FILE *pc = 0; static int pi_ = -1, pj_ = -1;
        if (pi_ < 0) { char *a = getenv("PROBE_I"), *b = getenv("PROBE_J"); pi_ = a ? atoi(a) : -2; pj_ = b ? atoi(b) : -2; }
        if (pi_ >= 0) { if (!pc) pc = fopen("probecell.log", "w");
          fprintf(pc, "%d %.6f %.6f %.6f\n", it, Uc[IDX(pi_, pj_)].q[0], Uc[IDX(pi_ + 1, pj_)].q[0], Uc[IDX(pi_, pj_ - 1)].q[0]); fflush(pc); } }
    }
    if (!(rn == rn)) { fprintf(stderr, "NaN at iter %d\n", it); return 2; }
    if (it > (startup > 1500 ? startup : 1500) && rn / r0 < 1e-10) { fprintf(stderr, "converged at %d\n", it); break; }
  }
  { /* dump final-step density residual per cell for diagnosis */
    double rn; residual(Uc, &rn, 2);
    FILE *fr = fopen("resfield.dat", "w");
    fprintf(fr, "# i j x y drho_dt\n");
    for (int i = 0; i < Nt; i++) for (int j = 0; j < Nr; j++)
      fprintf(fr, "%d %d %.6e %.6e %.6e\n", i, j, xc[i * Nr + j], yc[i * Nr + j], R[IDX(i, j)].q[0]);
    fclose(fr);
  }
  FILE *f = fopen(argv[8], "w");
  fprintf(f, "# Nt Nr Mach rmax %d %d %g %g\n# x y rho u v p\n", Nt, Nr, Minf, rmax);
  for (int i = 0; i < Nt; i++) for (int j = 0; j < Nr; j++) {
    P p = toP(Uc[IDX(i, j)]);
    fprintf(f, "%.8e %.8e %.8e %.8e %.8e %.8e\n", xc[i * Nr + j], yc[i * Nr + j], p.r, p.u, p.v, p.p);
  }
  fclose(f);
  return 0;
}
