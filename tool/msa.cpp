// pmsa: posterior-consistency multiple sequence aligner.
// Pair-HMM posteriors -> consistency transform -> progressive MEA alignment
// on a UPGMA guide tree -> iterative refinement by bipartition realignment.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <functional>

using namespace std;

static int NTHREADS = 8;

template <class F>
static void parallel_for(int n, F f) {
  int nt = min(NTHREADS, max(1, n));
  if (nt <= 1) { for (int i = 0; i < n; i++) f(i, 0); return; }
  atomic<int> next(0);
  vector<thread> th;
  for (int t = 0; t < nt; t++)
    th.emplace_back([&, t]() {
      for (;;) {
        int i = next.fetch_add(1);
        if (i >= n) break;
        f(i, t);
      }
    });
  for (auto &x : th) x.join();
}

// ---------------- sequences ----------------
struct Seq { string name, header, raw; vector<int> code; };

static const char *AA = "ARNDCQEGHILKMFPSTWYV";
static int aaidx[256];

static vector<Seq> read_fasta(const char *path) {
  ifstream in(path);
  if (!in) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
  vector<Seq> v; string line;
  while (getline(in, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') { v.push_back(Seq()); v.back().header = line.substr(1); continue; }
    if (v.empty()) continue;
    for (char c : line) if (!isspace((unsigned char)c) && c != '-' && c != '.') v.back().raw += c;
  }
  for (auto &s : v) {
    for (char c : s.raw) s.code.push_back(aaidx[(unsigned char)c]);
  }
  return v;
}

// ---------------- scoring model ----------------
static const int B62[20][20] = {
{ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
{-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
{-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
{ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
{-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
{ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
{-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
{-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
{ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
{ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
{ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}};

struct HMMParams {
  float init[5];
  float open[4];  // M->Ix, M->Iy, M->Ix2, M->Iy2
  float ext[4];
};
static const HMMParams HP0 = {{0.6814756989f, 8.615339902e-05f, 8.615339902e-05f, 0.1591759622f, 0.1591759622f},
                       {0.0119511066f, 0.0119511066f, 0.008008334786f, 0.008008334786f},
                       {0.3965826333f, 0.3965826333f, 0.8988758326f, 0.8988758326f}};

// emission odds ratio p(a,b)/(q_a q_b); index 20 = unknown (ratio 1)
struct Model { float em[21][21]; HMMParams hp; float weight; };
static vector<Model> MODELS;

// symmetric Jacobi eigendecomposition (n=20)
static void jacobi(double A[20][20], double V[20][20], double d[20]) {
  const int n = 20;
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) V[i][j] = (i == j);
  for (int sweep = 0; sweep < 100; sweep++) {
    double off = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off < 1e-22) break;
    for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) {
      if (fabs(A[p][q]) < 1e-300) continue;
      double th = (A[q][q] - A[p][p]) / (2 * A[p][q]);
      double t = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1));
      double c = 1 / sqrt(t * t + 1), s = t * c;
      for (int k = 0; k < n; k++) { double akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; }
      for (int k = 0; k < n; k++) { double apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
      for (int k = 0; k < n; k++) { double vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; }
    }
  }
  for (int i = 0; i < n; i++) d[i] = A[i][i];
}

// Build a model: BLOSUM62 joint at temperature temp, evolved to distance t (matrix power).
static Model make_model(double temp, double tpow, const HMMParams &hp, float weight) {
  const double bg[20] = {.074,.052,.045,.054,.025,.034,.054,.074,.026,.068,.099,.058,.025,.047,.039,.057,.051,.013,.032,.073};
  double lam = log(2.0) / 2.0 * temp;
  double tot = 0, P[20][20], q[20] = {0};
  for (int a = 0; a < 20; a++) for (int b = 0; b < 20; b++) { P[a][b] = bg[a] * bg[b] * exp(lam * B62[a][b]); tot += P[a][b]; }
  for (int a = 0; a < 20; a++) for (int b = 0; b < 20; b++) { P[a][b] /= tot; q[a] += P[a][b]; }
  if (fabs(tpow - 1.0) > 1e-9) {
    // symmetric S = D^-1/2 P D^-1/2 ; M = D^-1 P ; M^t = D^-1/2 S^t D^1/2 ; joint_t = D M^t = D^1/2 S^t D^1/2
    double A[20][20], V[20][20], d[20];
    for (int a = 0; a < 20; a++) for (int b = 0; b < 20; b++) A[a][b] = P[a][b] / sqrt(q[a] * q[b]);
    jacobi(A, V, d);
    for (int a = 0; a < 20; a++) for (int b = 0; b < 20; b++) {
      double v = 0;
      for (int k = 0; k < 20; k++) v += V[a][k] * V[b][k] * (d[k] > 0 ? pow(d[k], tpow) : 0.0);
      P[a][b] = max(1e-12, v * sqrt(q[a] * q[b]));
    }
  }
  Model M; M.hp = hp; M.weight = weight;
  for (int a = 0; a < 21; a++) for (int b = 0; b < 21; b++) M.em[a][b] = 1.0f;
  for (int a = 0; a < 20; a++) for (int b = 0; b < 20; b++) M.em[a][b] = (float)(P[a][b] / (q[a] * q[b]));
  return M;
}

static void init_model() {
  for (int i = 0; i < 256; i++) aaidx[i] = 20;
  for (int i = 0; i < 20; i++) { aaidx[(unsigned char)AA[i]] = i; aaidx[(unsigned char)tolower(AA[i])] = i; }
  // B, Z, J ambiguity: map to nearest
  aaidx['B'] = aaidx['b'] = 3; aaidx['Z'] = aaidx['z'] = 6; aaidx['J'] = aaidx['j'] = 10;
}

// ---------------- sparse posterior matrices ----------------
struct Entry { int j; float p; };
struct Sparse {
  int n = 0, m = 0;
  vector<int> rowptr;  // size n+2, rows indexed 1..n
  vector<Entry> e;
  Sparse transpose() const {
    Sparse t; t.n = m; t.m = n;
    vector<int> cnt(m + 2, 0);
    for (auto &x : e) cnt[x.j]++;
    t.rowptr.assign(m + 2, 0);
    for (int j = 1; j <= m; j++) t.rowptr[j + 1] = t.rowptr[j] + cnt[j];
    t.rowptr[0] = 0; t.rowptr[1] = 0;
    // rowptr[1]=0; rowptr[j+1]=rowptr[j]+cnt[j]
    t.e.resize(e.size());
    vector<int> pos(t.rowptr.begin(), t.rowptr.end());
    for (int i = 1; i <= n; i++)
      for (int k = rowptr[i]; k < rowptr[i + 1]; k++) {
        const Entry &x = e[k];
        t.e[pos[x.j]++] = {i, x.p};
      }
    return t;
  }
};

static const float POST_CUT = 0.01f;

// Forward-backward on 5-state pair HMM, returns sparse match posteriors.
// E: n*m emission odds, row-major (residue i of x vs residue j of y, 0-based)
static Sparse pair_posterior(int n, int m, const float *E, vector<float> &buf, const HMMParams &HP) {
  const int S = 5;
  size_t W = (size_t)(m + 1) * S;
  buf.resize((size_t)(n + 1) * W);
  vector<double> fs(n + 1, 0.0);  // log scale per row
  float tMM = 1.f - HP.open[0] - HP.open[1] - HP.open[2] - HP.open[3];
  float tMI[4] = {HP.open[0], HP.open[1], HP.open[2], HP.open[3]};
  float tII[4] = {HP.ext[0], HP.ext[1], HP.ext[2], HP.ext[3]};
  float tIM[4] = {1 - tII[0], 1 - tII[1], 1 - tII[2], 1 - tII[3]};
  // states: 0=M, 1=Ix (x emits, gap in y), 2=Iy, 3=Ix2, 4=Iy2
  // forward
  float *F = buf.data();
  // row 0
  for (size_t k = 0; k < W; k++) F[k] = 0;
  for (int j = 1; j <= m; j++) {
    float *c = F + (size_t)j * S, *l = F + (size_t)(j - 1) * S;
    if (j == 1) { c[2] = HP.init[2]; c[4] = HP.init[4]; }
    else { c[2] = l[0] * tMI[1] + l[2] * tII[1]; c[4] = l[0] * tMI[3] + l[4] * tII[3]; }
  }
  { // scale row 0
    float mx = 0; for (size_t k = 0; k < W; k++) mx = max(mx, F[k]);
    if (mx > 0) { for (size_t k = 0; k < W; k++) F[k] /= mx; fs[0] = log((double)mx); }
  }
  for (int i = 1; i <= n; i++) {
    float *cur = F + (size_t)i * W, *prev = F + (size_t)(i - 1) * W;
    const float *em = E + (size_t)(i - 1) * m;
    // column 0
    cur[0] = 0; cur[2] = 0; cur[4] = 0;
    if (i == 1) { // prev row is scaled by exp(fs[0]); init terms live in unscaled space
      float sc = (float)exp(-fs[0]); cur[1] = HP.init[1] * sc; cur[3] = HP.init[3] * sc; }
    else { cur[1] = prev[0] * tMI[0] + prev[1] * tII[0]; cur[3] = prev[0] * tMI[2] + prev[3] * tII[2]; }
    for (int j = 1; j <= m; j++) {
      float *c = cur + (size_t)j * S;
      const float *d = prev + (size_t)(j - 1) * S, *u = prev + (size_t)j * S, *l = cur + (size_t)(j - 1) * S;
      float mm = d[0] * tMM + d[1] * tIM[0] + d[2] * tIM[1] + d[3] * tIM[2] + d[4] * tIM[3];
      if (i == 1 && j == 1) mm += HP.init[0] * (float)exp(-fs[0]);
      c[0] = mm * em[j - 1];
      c[1] = u[0] * tMI[0] + u[1] * tII[0];
      c[3] = u[0] * tMI[2] + u[3] * tII[2];
      c[2] = l[0] * tMI[1] + l[2] * tII[1];
      c[4] = l[0] * tMI[3] + l[4] * tII[3];
    }
    float mx = 0; for (size_t k = 0; k < W; k++) mx = max(mx, cur[k]);
    if (mx <= 0) mx = 1e-30f;
    float inv = 1.f / mx;
    for (size_t k = 0; k < W; k++) cur[k] *= inv;
    fs[i] = fs[i - 1] + log((double)mx);
  }
  // total log likelihood
  float *last = F + (size_t)n * W + (size_t)m * S;
  double Zs = 0; for (int s = 0; s < S; s++) Zs += last[s];
  double logZ = log(Zs) + fs[n];
  // backward: two rows
  vector<float> Bn(W), Bc(W);
  double bsn = 0;  // log scale of Bn row
  Sparse P; P.n = n; P.m = m; P.rowptr.assign(n + 2, 0);
  vector<vector<Entry>> rows(n + 1);
  for (int i = n; i >= 0; i--) {
    // compute Bc for row i
    for (int j = m; j >= 0; j--) {
      float *c = Bc.data() + (size_t)j * S;
      if (i == n && j == m) { for (int s = 0; s < S; s++) c[s] = 1.f; continue; }
      float dm = 0, bx1 = 0, bx2 = 0, by1 = 0, by2 = 0;
      if (i < n && j < m) dm = E[(size_t)i * m + j] * Bn[(size_t)(j + 1) * S + 0];
      if (i < n) { bx1 = Bn[(size_t)j * S + 1]; bx2 = Bn[(size_t)j * S + 3]; }
      if (j < m) { by1 = c[S + 2]; by2 = c[S + 4]; }
      // mixing rows: Bn is at scale bsn, Bc at scale bsc = bsn (we compute current row in the scale of next row)
      c[0] = dm * tMM + bx1 * tMI[0] + by1 * tMI[1] + bx2 * tMI[2] + by2 * tMI[3];
      c[1] = dm * tIM[0] + bx1 * tII[0];
      c[2] = dm * tIM[1] + by1 * tII[1];
      c[3] = dm * tIM[2] + bx2 * tII[2];
      c[4] = dm * tIM[3] + by2 * tII[3];
    }
    double bsc = bsn;
    float mx = 0; for (size_t k = 0; k < W; k++) mx = max(mx, Bc[k]);
    if (mx <= 0) mx = 1e-30f;
    float inv = 1.f / mx;
    for (size_t k = 0; k < W; k++) Bc[k] *= inv;
    bsc += log((double)mx);
    if (i >= 1) {
      const float *fr = F + (size_t)i * W;
      double sc = exp(fs[i] + bsc - logZ);
      for (int j = 1; j <= m; j++) {
        float p = (float)(fr[(size_t)j * S] * Bc[(size_t)j * S] * sc);
        if (p >= POST_CUT) rows[i].push_back({j, min(p, 1.f)});
      }
    }
    swap(Bn, Bc); bsn = bsc;
  }
  for (int i = 1; i <= n; i++) P.rowptr[i + 1] = P.rowptr[i] + rows[i].size();
  P.e.reserve(P.rowptr[n + 1]);
  for (int i = 1; i <= n; i++) for (auto &q : rows[i]) P.e.push_back(q);
  return P;
}

// ---------------- MEA pairwise score for distances ----------------
static float mea_score(const Sparse &P, vector<float> &dense) {
  int n = P.n, m = P.m;
  // DP over dense (n+1)*(m+1)
  dense.assign((size_t)(n + 1) * (m + 1), 0.f);
  vector<float> post((size_t)(m + 1));
  for (int i = 1; i <= n; i++) {
    fill(post.begin(), post.end(), 0.f);
    for (int k = P.rowptr[i]; k < P.rowptr[i + 1]; k++) post[P.e[k].j] = P.e[k].p;
    float *c = &dense[(size_t)i * (m + 1)], *pr = &dense[(size_t)(i - 1) * (m + 1)];
    for (int j = 1; j <= m; j++) {
      float v = pr[j - 1] + post[j];
      v = max(v, pr[j]); v = max(v, c[j - 1]);
      c[j] = v;
    }
  }
  return dense[(size_t)n * (m + 1) + m];
}

// ---------------- profiles / alignment ----------------
// An alignment of a set of sequences: for each member sequence, the column of each residue.
struct Aln {
  vector<int> seqs;              // sequence ids
  vector<vector<int>> col;       // col[k][r] = column of residue r of seqs[k]
  int ncol = 0;
};

static int N;
static vector<Seq> SEQS;
static vector<Sparse> POST;  // N*N, POST[a*N+b] for a!=b
static vector<float> SEQW;   // sequence weights

// Align two profiles by maximizing sum of posteriors (weighted) between them.
static Aln align_profiles(const Aln &A, const Aln &B) {
  int na = A.ncol, nb = B.ncol;
  vector<float> S((size_t)(na + 1) * (nb + 1), 0.f);
  for (size_t ka = 0; ka < A.seqs.size(); ka++) {
    int a = A.seqs[ka];
    const vector<int> &ca = A.col[ka];
    for (size_t kb = 0; kb < B.seqs.size(); kb++) {
      int b = B.seqs[kb];
      const vector<int> &cb = B.col[kb];
      const Sparse &P = POST[(size_t)a * N + b];
      float w = SEQW[a] * SEQW[b];
      for (int i = 1; i <= P.n; i++) {
        float *row = &S[(size_t)(ca[i - 1] + 1) * (nb + 1) + 1];
        for (int k = P.rowptr[i]; k < P.rowptr[i + 1]; k++) row[cb[P.e[k].j - 1]] += w * P.e[k].p;
      }
    }
  }
  // NW with zero gap cost, maximize
  vector<float> D((size_t)(na + 1) * (nb + 1), 0.f);
  vector<unsigned char> T((size_t)(na + 1) * (nb + 1), 0);
  for (int i = 1; i <= na; i++) T[(size_t)i * (nb + 1)] = 1;
  for (int j = 1; j <= nb; j++) T[j] = 2;
  for (int i = 1; i <= na; i++) {
    float *c = &D[(size_t)i * (nb + 1)], *p = &D[(size_t)(i - 1) * (nb + 1)];
    const float *s = &S[(size_t)i * (nb + 1)];
    unsigned char *t = &T[(size_t)i * (nb + 1)];
    for (int j = 1; j <= nb; j++) {
      float d = p[j - 1] + s[j], u = p[j], l = c[j - 1];
      if (d >= u && d >= l) { c[j] = d; t[j] = 0; }
      else if (u >= l) { c[j] = u; t[j] = 1; }
      else { c[j] = l; t[j] = 2; }
    }
  }
  // traceback
  vector<int> mapA(na), mapB(nb);
  vector<pair<int, int>> path;
  int i = na, j = nb;
  while (i > 0 || j > 0) {
    unsigned char t = T[(size_t)i * (nb + 1) + j];
    if (t == 0) { path.push_back({i - 1, j - 1}); i--; j--; }
    else if (t == 1) { path.push_back({i - 1, -1}); i--; }
    else { path.push_back({-1, j - 1}); j--; }
  }
  reverse(path.begin(), path.end());
  for (size_t k = 0; k < path.size(); k++) {
    if (path[k].first >= 0) mapA[path[k].first] = k;
    if (path[k].second >= 0) mapB[path[k].second] = k;
  }
  Aln R; R.ncol = path.size();
  for (size_t k = 0; k < A.seqs.size(); k++) {
    R.seqs.push_back(A.seqs[k]);
    vector<int> c = A.col[k]; for (auto &x : c) x = mapA[x];
    R.col.push_back(c);
  }
  for (size_t k = 0; k < B.seqs.size(); k++) {
    R.seqs.push_back(B.seqs[k]);
    vector<int> c = B.col[k]; for (auto &x : c) x = mapB[x];
    R.col.push_back(c);
  }
  return R;
}

static Aln single(int s) {
  Aln a; a.seqs = {s}; a.ncol = SEQS[s].code.size();
  vector<int> c(a.ncol); for (int i = 0; i < a.ncol; i++) c[i] = i;
  a.col = {c};
  return a;
}

// extract sub-alignment of a subset, removing all-gap columns
static Aln subset(const Aln &A, const vector<char> &in) {
  vector<char> used(A.ncol, 0);
  Aln R;
  for (size_t k = 0; k < A.seqs.size(); k++) if (in[A.seqs[k]]) { for (int c : A.col[k]) used[c] = 1; }
  vector<int> remap(A.ncol, -1); int nc = 0;
  for (int c = 0; c < A.ncol; c++) if (used[c]) remap[c] = nc++;
  R.ncol = nc;
  for (size_t k = 0; k < A.seqs.size(); k++) if (in[A.seqs[k]]) {
    R.seqs.push_back(A.seqs[k]);
    vector<int> c = A.col[k]; for (auto &x : c) x = remap[x];
    R.col.push_back(c);
  }
  return R;
}

// objective: sum of weighted posteriors of aligned residue pairs
static double objective(const Aln &A) {
  double tot = 0;
  vector<int> pos(A.seqs.size());
  // column -> residue index per seq
  int ns = A.seqs.size();
  vector<vector<int>> at(ns, vector<int>(A.ncol, -1));
  for (int k = 0; k < ns; k++) for (size_t r = 0; r < A.col[k].size(); r++) at[k][A.col[k][r]] = r + 1;
  for (int ka = 0; ka < ns; ka++) for (int kb = ka + 1; kb < ns; kb++) {
    const Sparse &P = POST[(size_t)A.seqs[ka] * N + A.seqs[kb]];
    float w = SEQW[A.seqs[ka]] * SEQW[A.seqs[kb]];
    for (int i = 1; i <= P.n; i++) {
      int c = A.col[ka][i - 1]; int jj = at[kb][c];
      if (jj < 0) continue;
      for (int k = P.rowptr[i]; k < P.rowptr[i + 1]; k++) if (P.e[k].j == jj) { tot += w * P.e[k].p; break; }
    }
  }
  return tot;
}

// ---------------- consistency ----------------
static double DIRECT_W = 0.5;  // minimum weight fraction of the direct P(x,y) term
static void consistency(int rounds) {
  for (int r = 0; r < rounds; r++) {
    vector<Sparse> NP(POST.size());
    vector<pair<int, int>> pairs;
    for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) pairs.push_back({a, b});
    vector<vector<float>> acc(NTHREADS);
    parallel_for(pairs.size(), [&](int idx, int t) {
      int a = pairs[idx].first, b = pairs[idx].second;
      int n = SEQS[a].code.size(), m = SEQS[b].code.size();
      vector<float> &D = acc[t];
      D.assign((size_t)(n + 1) * (m + 1), 0.f);
      double wsum = 0;
      // z = a and z = b terms: P_ab itself counted twice
      const Sparse &Pab = POST[(size_t)a * N + b];
      float wab = 2.f * SEQW[a] * SEQW[b] ;
      (void)wab;
      float wz_ab = SEQW[a] + SEQW[b];
      if (DIRECT_W > 0) { double oth = 0; for (int z = 0; z < N; z++) if (z != a && z != b) oth += SEQW[z]; if (oth > 0) wz_ab = max((double)wz_ab, DIRECT_W / (1 - DIRECT_W) * oth); }
      for (int i = 1; i <= n; i++) for (int k = Pab.rowptr[i]; k < Pab.rowptr[i + 1]; k++)
        D[(size_t)i * (m + 1) + Pab.e[k].j] += wz_ab * Pab.e[k].p;
      wsum += wz_ab;
      for (int z = 0; z < N; z++) {
        if (z == a || z == b) continue;
        const Sparse &Paz = POST[(size_t)a * N + z], &Pzb = POST[(size_t)z * N + b];
        float wz = SEQW[z];
        wsum += wz;
        for (int i = 1; i <= n; i++) {
          float *row = &D[(size_t)i * (m + 1)];
          for (int k = Paz.rowptr[i]; k < Paz.rowptr[i + 1]; k++) {
            int zz = Paz.e[k].j; float p1 = Paz.e[k].p * wz;
            for (int k2 = Pzb.rowptr[zz]; k2 < Pzb.rowptr[zz + 1]; k2++) row[Pzb.e[k2].j] += p1 * Pzb.e[k2].p;
          }
        }
      }
      Sparse S; S.n = n; S.m = m; S.rowptr.assign(n + 2, 0);
      float inv = 1.f / wsum;
      for (int i = 1; i <= n; i++) {
        float *row = &D[(size_t)i * (m + 1)];
        for (int j = 1; j <= m; j++) { float p = row[j] * inv; if (p >= POST_CUT) S.e.push_back({j, p}); }
        S.rowptr[i + 1] = S.e.size();
      }
      NP[(size_t)a * N + b] = move(S);
    });
    parallel_for(pairs.size(), [&](int idx, int) {
      int a = pairs[idx].first, b = pairs[idx].second;
      NP[(size_t)b * N + a] = NP[(size_t)a * N + b].transpose();
    });
    POST.swap(NP);
  }
}

// ---------------- guide tree ----------------
struct Node { int l = -1, r = -1, seq = -1; };

static vector<Node> upgma(vector<vector<double>> d) {
  vector<Node> nodes(N);
  for (int i = 0; i < N; i++) nodes[i].seq = i;
  vector<int> active(N), size(N, 1);
  for (int i = 0; i < N; i++) active[i] = i;  // index into nodes
  // d indexed by cluster slot 0..N-1
  vector<int> slotnode(N); for (int i = 0; i < N; i++) slotnode[i] = i;
  vector<char> alive(N, 1);
  for (int it = 0; it < N - 1; it++) {
    double best = 1e18; int bi = -1, bj = -1;
    for (int i = 0; i < N; i++) if (alive[i]) for (int j = i + 1; j < N; j++) if (alive[j])
      if (d[i][j] < best) { best = d[i][j]; bi = i; bj = j; }
    Node nd; nd.l = slotnode[bi]; nd.r = slotnode[bj];
    nodes.push_back(nd);
    for (int k = 0; k < N; k++) if (alive[k] && k != bi && k != bj) {
      double v = (d[bi][k] * size[bi] + d[bj][k] * size[bj]) / (size[bi] + size[bj]);
      d[bi][k] = d[k][bi] = v;
    }
    size[bi] += size[bj]; alive[bj] = 0; slotnode[bi] = nodes.size() - 1;
  }
  return nodes;
}

static void write_out(const char *path, const Aln &A) {
  vector<string> rows(N);
  for (size_t k = 0; k < A.seqs.size(); k++) {
    int s = A.seqs[k];
    string r(A.ncol, '-');
    for (size_t i = 0; i < A.col[k].size(); i++) r[A.col[k][i]] = SEQS[s].raw[i];
    rows[s] = r;
  }
  FILE *f = fopen(path, "w");
  if (!f) { fprintf(stderr, "cannot write %s\n", path); exit(1); }
  for (int s = 0; s < N; s++) {
    fprintf(f, ">%s\n", SEQS[s].header.c_str());
    for (size_t p = 0; p < rows[s].size(); p += 60) fprintf(f, "%s\n", rows[s].substr(p, 60).c_str());
  }
  fclose(f);
}

// Emission odds for a pair: plain sequence model, or profile-smoothed from a prior alignment.
static int PROF_LOG = 0;
struct ProfileCtx {
  const Aln *A = nullptr;
  double alpha = 0;
  vector<vector<int>> colOf;             // colOf[s][r]
  vector<vector<int>> resAt;             // resAt[s][c] = residue code at column c or -1
  vector<array<float, 21>> cnt;          // per column counts
  vector<float> wcol;
};

static void build_emissions(int a, int b, const Model &MD, const ProfileCtx *pc, vector<float> &E) {
  int n = SEQS[a].code.size(), m = SEQS[b].code.size();
  E.resize((size_t)n * m);
  const vector<int> &x = SEQS[a].code, &y = SEQS[b].code;
  if (!pc) {
    for (int i = 0; i < n; i++) { const float *em = MD.em[x[i]]; float *e = &E[(size_t)i * m]; for (int j = 0; j < m; j++) e[j] = em[y[j]]; }
    return;
  }
  float al = pc->alpha;
  auto prof = [&](int s, int other, int r, float *p) {
    int c = pc->colOf[s][r];
    int self = SEQS[s].code[r];
    float o[21]; float wo = pc->wcol[c] - SEQW[s];
    for (int k = 0; k < 21; k++) o[k] = pc->cnt[c][k];
    o[self] -= SEQW[s];
    int yo = pc->resAt[other][c];
    if (yo >= 0) { o[yo] -= SEQW[other]; wo -= SEQW[other]; }
    for (int k = 0; k < 21; k++) p[k] = 0;
    if (wo > 1e-6f) { for (int k = 0; k < 21; k++) p[k] = (1 - al) * max(0.f, o[k]) / wo; p[self] += al; }
    else p[self] = 1;
  };
  vector<float> VX((size_t)n * 21), PY((size_t)m * 21);
  float px[21];
  for (int i = 0; i < n; i++) {
    prof(a, b, i, px);
    float *v = &VX[(size_t)i * 21];
    for (int bb = 0; bb < 21; bb++) { float t = 0; for (int aa = 0; aa < 21; aa++) t += px[aa] * (PROF_LOG ? logf(MD.em[aa][bb]) : MD.em[aa][bb]); v[bb] = t; }
  }
  for (int j = 0; j < m; j++) prof(b, a, j, &PY[(size_t)j * 21]);
  for (int i = 0; i < n; i++) {
    const float *v = &VX[(size_t)i * 21]; float *e = &E[(size_t)i * m];
    for (int j = 0; j < m; j++) { const float *p = &PY[(size_t)j * 21]; float t = 0; for (int k = 0; k < 21; k++) t += v[k] * p[k]; e[j] = PROF_LOG ? expf(t) : t; }
  }
}

static Aln run_pipeline(int consist_rounds, int refine_iters, const Aln *prior, double alpha) {
  ProfileCtx pcx; ProfileCtx *pc = nullptr;
  if (prior) {
    pc = &pcx; pcx.A = prior; pcx.alpha = alpha;
    pcx.colOf.assign(N, {}); pcx.resAt.assign(N, vector<int>(prior->ncol, -1));
    pcx.cnt.assign(prior->ncol, array<float, 21>{}); pcx.wcol.assign(prior->ncol, 0.f);
    for (size_t k = 0; k < prior->seqs.size(); k++) {
      int s = prior->seqs[k]; pcx.colOf[s] = prior->col[k];
      for (size_t r = 0; r < prior->col[k].size(); r++) {
        int c = prior->col[k][r], code = SEQS[s].code[r];
        pcx.resAt[s][c] = code; pcx.cnt[c][code] += SEQW[s]; pcx.wcol[c] += SEQW[s];
      }
    }
  }
  POST.assign((size_t)N * N, Sparse());
  vector<pair<int, int>> pairs;
  for (int a = 0; a < N; a++) for (int b = a + 1; b < N; b++) pairs.push_back({a, b});
  vector<vector<float>> bufs(NTHREADS), ebufs(NTHREADS);
  vector<vector<double>> dist(N, vector<double>(N, 0.0));
  parallel_for(pairs.size(), [&](int idx, int t) {
    int a = pairs[idx].first, b = pairs[idx].second;
    int n = SEQS[a].code.size(), m = SEQS[b].code.size();
    Sparse P;
    if (n == 0 || m == 0) {
      P.n = n; P.m = m; P.rowptr.assign(P.n + 2, 0);
    } else if (MODELS.size() == 1) {
      build_emissions(a, b, MODELS[0], pc, ebufs[t]);
      P = pair_posterior(n, m, ebufs[t].data(), bufs[t], MODELS[0].hp);
    } else {
      vector<float> acc((size_t)(n + 1) * (m + 1), 0.f);
      float wt = 0;
      for (auto &MD : MODELS) {
        build_emissions(a, b, MD, pc, ebufs[t]);
        Sparse Q = pair_posterior(n, m, ebufs[t].data(), bufs[t], MD.hp);
        for (int i = 1; i <= n; i++) for (int k = Q.rowptr[i]; k < Q.rowptr[i + 1]; k++) acc[(size_t)i * (m + 1) + Q.e[k].j] += MD.weight * Q.e[k].p;
        wt += MD.weight;
      }
      P.n = n; P.m = m; P.rowptr.assign(n + 2, 0);
      for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= m; j++) { float v = acc[(size_t)i * (m + 1) + j] / wt; if (v >= POST_CUT) P.e.push_back({j, v}); }
        P.rowptr[i + 1] = P.e.size();
      }
    }
    float s = (P.n && P.m) ? mea_score(P, bufs[t]) : 0.f;
    int mn = max(1, (int)min(P.n, P.m));
    dist[a][b] = dist[b][a] = 1.0 - s / mn;
    POST[(size_t)b * N + a] = P.transpose();
    POST[(size_t)a * N + b] = move(P);
  });
  if (getenv("PMSA_W") && !prior) {
    double th = atof(getenv("PMSA_W"));
    double tot = 0;
    for (int a = 0; a < N; a++) { double c = 0; for (int b = 0; b < N; b++) c += (a == b) ? 1.0 : max(0.0, 1.0 - dist[a][b] / th); SEQW[a] = 1.0 / c; tot += SEQW[a]; }
    for (int a = 0; a < N; a++) SEQW[a] *= N / tot;
  }
  consistency(consist_rounds);
  vector<Node> tree = upgma(dist);
  function<Aln(int)> build = [&](int v) -> Aln {
    if (tree[v].seq >= 0) return single(tree[v].seq);
    Aln L = build(tree[v].l), R = build(tree[v].r);
    return align_profiles(L, R);
  };
  Aln A = build(tree.size() - 1);
  mt19937 rng(12345);
  for (int it = 0; it < refine_iters && N > 2; it++) {
    vector<char> in(N, 0);
    int cnt = 0;
    for (int s = 0; s < N; s++) { in[s] = rng() & 1; cnt += in[s]; }
    if (cnt == 0 || cnt == N) continue;
    vector<char> out(N); for (int s = 0; s < N; s++) out[s] = !in[s];
    Aln X = subset(A, in), Y = subset(A, out);
    A = align_profiles(X, Y);
  }
  return A;
}

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: %s in.fasta out.afa [threads]\n", argv[0]); return 1; }
  if (argc > 3) NTHREADS = max(1, atoi(argv[3]));
  int consist_rounds = 2, refine_iters = 100;
  if (getenv("PMSA_CONS")) consist_rounds = atoi(getenv("PMSA_CONS"));
  if (getenv("PMSA_REFINE")) refine_iters = atoi(getenv("PMSA_REFINE"));
  if (getenv("PMSA_DW")) DIRECT_W = atof(getenv("PMSA_DW"));
  init_model();
  // model list "temp:pow:weight,..."
  string mspec = "0.85:1:1";
  if (getenv("PMSA_MODELS")) mspec = getenv("PMSA_MODELS");
  {
    size_t p = 0;
    while (p < mspec.size()) {
      size_t q = mspec.find(',', p); if (q == string::npos) q = mspec.size();
      string tok = mspec.substr(p, q - p);
      double t = 1, pw = 1, w = 1;
      sscanf(tok.c_str(), "%lf:%lf:%lf", &t, &pw, &w);
      HMMParams hp = HP0;
      double go = getenv("PMSA_GO") ? atof(getenv("PMSA_GO")) : 1.0, ge = getenv("PMSA_GE") ? atof(getenv("PMSA_GE")) : 1.0;
      for (int k = 0; k < 4; k++) { hp.open[k] *= go; hp.ext[k] = 1 - (1 - hp.ext[k]) / ge; }
      MODELS.push_back(make_model(t, pw, hp, w));
      p = q + 1;
    }
  }
  SEQS = read_fasta(argv[1]);
  N = SEQS.size();
  if (N == 0) { fprintf(stderr, "no sequences\n"); return 1; }
  SEQW.assign(N, 1.f);
  if (N == 1) { Aln a = single(0); write_out(argv[2], a); return 0; }
  double prof_alpha = 0.0;
  int prof_rounds = 0;
  if (getenv("PMSA_PROF")) { prof_alpha = atof(getenv("PMSA_PROF")); prof_rounds = 1; }
  if (getenv("PMSA_PROFLOG")) PROF_LOG = atoi(getenv("PMSA_PROFLOG"));
  if (getenv("PMSA_PROFR")) prof_rounds = atoi(getenv("PMSA_PROFR"));
  Aln A = run_pipeline(consist_rounds, refine_iters, nullptr, 0);
  for (int r = 0; r < prof_rounds; r++) A = run_pipeline(consist_rounds, refine_iters, &A, prof_alpha);
  write_out(argv[2], A);
  return 0;
}
