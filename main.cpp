// Modifikasi A* untuk rute pejalan kaki ke HALTE TERDEKAT pada kondisi jalan dinamis
// Data: data/nodes.csv, data/edges.csv (dari unduh_graf.py). Graf tak berarah (1 edge = 2 arah).
// Pakai: main nodes.csv edges.csv <mode> [args]
//   single lat lon skenario | batch | sens | dinamis | semua
// Skenario: 1 Normal, 2 Padat (jalan primary/secondary/tertiary), 3 Hambatan berat (radius), 4 Penutupan (radius)
#include <bits/stdc++.h>
#ifdef _WIN32
#define NOMINMAX
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif
using namespace std;
const double PI = 3.14159265358979323846, RB = 6371000.0, INF = 1e18;
double V_NORMAL = 1.2, V_MAKS = 1.2;                 // m/s; V_MAKS >= semua v -> h admissible
double V_PADAT = 0.8, V_HAMB = 0.6, P_HAMB = 45, R_HAMB = 150, R_TUTUP = 40;
const int NSTART = 100; const unsigned SEED = 42;


struct Node { double lat, lon; bool halte; string nama; };
struct Edge { int a, b; double d; string tipe; double v, p; bool tutup; };
vector<Node> N; vector<Edge> E; vector<vector<int>> adj; vector<double> hmin;


double hav(double la1, double lo1, double la2, double lo2) {
    auto r = [](double x) { return x * PI / 180.0; };
    double a = pow(sin(r(la2 - la1) / 2), 2) + cos(r(la1)) * cos(r(la2)) * pow(sin(r(lo2 - lo1) / 2), 2);
    return RB * 2 * atan2(sqrt(a), sqrt(1 - a));
}
vector<string> split(const string& s) { vector<string> r; string t; stringstream ss(s); while (getline(ss, t, ',')) r.push_back(t); return r; }
bool muat(const string& fn, const string& fe) {
    ifstream a(fn), b(fe); if (!a || !b) return false; string l; getline(a, l);
    while (getline(a, l)) { auto f = split(l); if (f.size() < 4) continue;
        N.push_back({stod(f[1]), stod(f[2]), f[3] == "1", f.size() > 4 ? f[4] : ""}); }
    adj.assign(N.size(), {}); getline(b, l);
    while (getline(b, l)) { auto f = split(l); if (f.size() < 4) continue;
        int x = stoi(f[0]), y = stoi(f[1]), id = E.size();
        E.push_back({x, y, stod(f[2]), f[3], V_NORMAL, 0, false}); adj[x].push_back(id); adj[y].push_back(id); }
        
    // h(n) = jarak garis lurus ke halte TERDEKAT (admissible & konsisten, min dari fungsi konsisten)
    vector<int> H; for (int i = 0; i < (int)N.size(); i++) if (N[i].halte) H.push_back(i);
    hmin.assign(N.size(), INF);
    for (int i = 0; i < (int)N.size(); i++) for (int h : H) hmin[i] = min(hmin[i], hav(N[i].lat, N[i].lon, N[h].lat, N[h].lon));
    return !H.empty();
}


int skenario(int s, int c = -1) {   // c = simpul pusat hambatan; return jumlah ruas terdampak
    int cnt = 0;
    for (auto& e : E) { e.v = V_NORMAL; e.p = 0; e.tutup = false; }
    for (auto& e : E) {
        double ml = (N[e.a].lat + N[e.b].lat) / 2, mo = (N[e.a].lon + N[e.b].lon) / 2;
        double dc = c >= 0 ? hav(ml, mo, N[c].lat, N[c].lon) : INF;
        if (s == 2 && (e.tipe.rfind("primary", 0) == 0 || e.tipe.rfind("secondary", 0) == 0 || e.tipe.rfind("tertiary", 0) == 0)) { e.v = V_PADAT; cnt++; }
        if (s == 3 && dc <= R_HAMB) { e.v = V_HAMB; e.p = P_HAMB; cnt++; }
        if (s == 4 && dc <= R_TUTUP) { e.v = 0; e.tutup = true; cnt++; }
    }
    return cnt;
}


struct Hasil { bool ok = false; double g = INF; int tgt = -1, expanded = 0; vector<int> path, edges; vector<char> cl; };
// mode 0 = baseline: g = jarak, abaikan kondisi jalan, h = hmin
// mode 1 = modifikasi: g = d/v + p, ruas tutup dilewati, h = alpha*hmin/V_MAKS (alpha=1 normal, alpha=0 -> Dijkstra)
Hasil astar(int mode, int s, double alpha = 1.0) {
    int n = N.size(); vector<double> g(n, INF); vector<int> pe(n, -1); Hasil r; r.cl.assign(n, 0);
    auto h = [&](int u) { return mode ? alpha * hmin[u] / V_MAKS : hmin[u]; };
    priority_queue<pair<double,int>, vector<pair<double,int>>, greater<>> q; g[s] = 0; q.push({h(s), s});
    while (!q.empty()) {
        int u = q.top().second; q.pop(); if (r.cl[u]) continue;
        r.cl[u] = 1; r.expanded++;
        if (N[u].halte) { r.tgt = u; break; }                 // halte pertama keluar antrean = terdekat
        for (int id : adj[u]) { Edge& e = E[id]; if (mode && e.tutup) continue;
            int w = e.a == u ? e.b : e.a; if (r.cl[w]) continue;
            double c = mode ? e.d / e.v + e.p : e.d;
            if (g[u] + c < g[w]) { g[w] = g[u] + c; pe[w] = id; q.push({g[w] + h(w), w}); } }
    }
    if (r.tgt < 0) return r;
    r.ok = true; r.g = g[r.tgt];
    for (int u = r.tgt; u != s;) { int id = pe[u]; r.edges.push_back(id); r.path.push_back(u); u = E[id].a == u ? E[id].b : E[id].a; }
    r.path.push_back(s); reverse(r.path.begin(), r.path.end()); reverse(r.edges.begin(), r.edges.end());
    return r;
}
void nilai(const Hasil& h, double& j, double& w, bool& b) {   // dinilai pada kondisi skenario aktif
    j = w = 0; b = false;
    for (int id : h.edges) { Edge& e = E[id]; j += e.d; if (e.tutup) b = true; else w += e.d / e.v + e.p; }
}
double f1(const Hasil& D, const Hasil& X) {   // D = simpul rute Dijkstra, E = simpul dikembangkan
    int in = 0; for (int u : D.path) if (X.cl[u]) in++;
    if (!X.expanded || D.path.empty() || !in) return 0;
    double P = (double)in / X.expanded, R = (double)in / D.path.size(); return 2 * P * R / (P + R);
}
// waktu eksekusi: tiap pengukuran mengulang pencarian sampai total >= 1,5 ms (kebal timer kasar), ambil yang terkecil dari 5 kelompok
#ifdef _WIN32
double nowUs() { static LARGE_INTEGER f; static bool init = false; if (!init) { QueryPerformanceFrequency(&f); init = true; }
    LARGE_INTEGER c; QueryPerformanceCounter(&c); return c.QuadPart * 1e6 / (double)f.QuadPart; }
#else
double nowUs() { return chrono::duration<double, micro>(chrono::steady_clock::now().time_since_epoch()).count(); }
#endif
template<class F> double us(F f) { f(); double best = INF;
    for (int k = 0; k < 5; k++) { double t0 = nowUs(), el; int it = 0;
        do { f(); it++; el = nowUs() - t0; } while (el < 1500.0);
        best = min(best, el / it); }
    return best; }


vector<int> starts, centers;
void siapkan() {   // titik awal acak (seed tetap) + pusat hambatan = simpul tengah rute baseline kondisi normal
    mt19937 rng(SEED); skenario(1); int tries = 0;
    while ((int)starts.size() < NSTART && tries++ < 100000) {
        int s = rng() % N.size(); if (N[s].halte) continue;
        Hasil r = astar(0, s); if (!r.ok || r.edges.size() < 4) continue;
        starts.push_back(s); centers.push_back(r.path[r.path.size() / 2]);
    }
}


struct Stat { double eD = 0, eB = 0, eM = 0, tD = 0, tB = 0, tM = 0, fD = 0, fB = 0, fM = 0, extra = 0, aff = 0;
              int blokB = 0, bedaB = 0, lambatB = 0, optM = 0, putus = 0, n = 0; };
Stat evaluasi(int sc, double alpha = 1.0) {
    Stat S;
    for (int i = 0; i < (int)starts.size(); i++) {
        int aff = skenario(sc, centers[i]); int s = starts[i]; Hasil D, B, M;
        double tD = us([&] { D = astar(1, s, 0); });
        if (!D.ok) { S.putus++; continue; }
        double tB = us([&] { B = astar(0, s); }), tM = us([&] { M = astar(1, s, alpha); });
        S.n++; S.aff += aff; S.eD += D.expanded; S.eB += B.expanded; S.eM += M.expanded; S.tD += tD; S.tB += tB; S.tM += tM;
        S.fD += f1(D, D); S.fB += f1(D, B); S.fM += f1(D, M);
        if (M.ok && fabs(M.g - D.g) < 1e-6) S.optM++;
        double j, w; bool bl; nilai(B, j, w, bl);
        if (bl) S.blokB++; else if (w > D.g + 1e-6) { S.lambatB++; S.extra += w - D.g; }
        if (B.tgt != D.tgt) S.bedaB++;
    }
    return S;
}
void cetakStat(const string& lab, const Stat& S) {
    double n = max(1, S.n);
    printf("%-14s| %5d | %7.1f %7.1f %7.1f | %8.1f %8.1f %8.1f | %.3f %.3f %.3f | %5.1f %5.1f %5.1f %5.1f | %6.1f | %6.1f\n",
           lab.c_str(), S.n, S.eD / n, S.eB / n, S.eM / n, S.tD / n, S.tB / n, S.tM / n, S.fD / n, S.fB / n, S.fM / n,
           100.0 * S.blokB / n, 100.0 * S.bedaB / n, 100.0 * S.lambatB / n, 100.0 * S.optM / n,
           S.lambatB ? S.extra / S.lambatB : 0.0, S.aff / n);
}
void kepala() {
    printf("%-14s| %5s | %7s %7s %7s | %8s %8s %8s | %5s %5s %5s | %5s %5s %5s %5s | %6s | %6s\n", "kasus", "n",
           "expD", "expB", "expM", "us D", "us B", "us M", "F1 D", "F1 B", "F1 M", "blokB", "bedaB", "lmbtB", "optM", "extraB", "ruasX");
    printf("  (exp=simpul dikembangkan rata-rata; D=Dijkstra, B=A* baseline, M=A* modifikasi; F1 thd rute Dijkstra;\n   blokB/bedaB/lmbtB/optM dalam %% titik awal; extraB=rata-rata selisih waktu B vs optimal (dtk); ruasX=ruas terdampak)\n");
}
void modeBatch() {
    printf("\n== BAB 4.5 & 4.6: 4 skenario x %d titik awal ==\n", (int)starts.size()); kepala();
    const char* nm[] = {"", "1 Normal", "2 Padat", "3 Hambatan", "4 Penutupan"};
    for (int sc = 1; sc <= 4; sc++) cetakStat(nm[sc], evaluasi(sc));
}
void modeSens() {
    printf("\n== BAB 4.7: Sensitivitas (skenario 3 kecuali dinyatakan lain) ==\n"); kepala();
    double v0 = V_HAMB, p0 = P_HAMB, r0 = R_HAMB, vp0 = V_PADAT;
    for (double a : {0.5, 1.0, 1.5, 2.0}) cetakStat("alpha=" + to_string(a).substr(0, 3), evaluasi(3, a));
    for (double v : {0.2, 0.4, 0.6, 0.8, 1.0, 1.2}) { V_HAMB = v; cetakStat("v=" + to_string(v).substr(0, 3), evaluasi(3)); } V_HAMB = v0;
    for (double p : {0.0, 15.0, 30.0, 45.0, 90.0}) { P_HAMB = p; cetakStat("p=" + to_string((int)p), evaluasi(3)); } P_HAMB = p0;
    for (double r : {50.0, 100.0, 150.0, 300.0}) { R_HAMB = r; cetakStat("R=" + to_string((int)r) + "m", evaluasi(3)); } R_HAMB = r0;
    for (double v : {0.4, 0.6, 0.8, 1.0}) { V_PADAT = v; cetakStat("padat v=" + to_string(v).substr(0, 3), evaluasi(2)); } V_PADAT = vp0;
}
void modeDinamis() {   // pejalan sudah 1/3 jalan, ruas di depan tiba-tiba ditutup -> hitung ulang dari posisi sekarang
    int ada = 0, terdampak = 0, okM = 0, blokB = 0, optM = 0; double extra = 0;
    for (int i = 0; i < (int)starts.size(); i++) {
        skenario(1); int s = starts[i]; Hasil M = astar(1, s); if (!M.ok) continue;
        int sz = M.path.size(), k = (sz - 1) / 3, mid = (k + sz - 1) / 2; if (mid <= k) continue; ada++;
        double lama = 0; for (int x = k; x < (int)M.edges.size(); x++) lama += E[M.edges[x]].d / E[M.edges[x]].v + E[M.edges[x]].p;
        int cur = M.path[k]; skenario(4, M.path[mid]); bool blok = false;
        for (int x = k; x < (int)M.edges.size(); x++) if (E[M.edges[x]].tutup) blok = true;
        if (!blok) continue; terdampak++;
        Hasil R = astar(1, cur), D = astar(1, cur, 0), B = astar(0, cur);
        if (R.ok) { okM++; extra += R.g - lama; if (fabs(R.g - D.g) < 1e-6) optM++; }
        double j, w; bool bl; if (B.ok) { nilai(B, j, w, bl); if (bl) blokB++; }
    }
    printf("\n== BAB 4.8: Uji dinamis (penutupan radius %.0f m di depan pejalan, hitung ulang dari posisi saat ini) ==\n", R_TUTUP);
    printf("  titik awal diuji           : %d\n  rute lama terhalang        : %d (%.1f%%)\n", ada, terdampak, ada ? 100.0 * terdampak / ada : 0);
    printf("  modifikasi: rute baru ada  : %d / %d | optimal (= Dijkstra): %d\n  modifikasi: tambahan waktu rata-rata: %.1f dtk\n", okM, terdampak, optM, okM ? extra / okM : 0);
    printf("  baseline hitung ulang tetap lewat ruas tutup: %d / %d\n", blokB, terdampak);
}
void modeSingle(double lat, double lon, int sc) {
    int s = 0; double bd = INF; for (int i = 0; i < (int)N.size(); i++) { double d = hav(lat, lon, N[i].lat, N[i].lon); if (d < bd) { bd = d; s = i; } }
    printf("Titik awal -> simpul %d (%.0f m dari input)\n", s, bd); if (bd > 500) printf("[PERINGATAN] di luar area graf.\n");
    skenario(1); Hasil r0 = astar(0, s); int c = r0.ok ? r0.path[r0.path.size() / 2] : -1; int aff = skenario(sc, c);
    printf("Skenario %d, ruas terdampak: %d\n", sc, aff);
    for (int m = 0; m < 3; m++) { Hasil r = m == 0 ? astar(0, s) : astar(1, s, m == 1 ? 1.0 : 0.0); const char* nm[] = {"A* BASELINE", "A* MODIFIKASI", "DIJKSTRA (ref)"};
        if (!r.ok) { printf("%s: tidak ada rute\n", nm[m]); continue; } double j, w; bool b; nilai(r, j, w, b);
        printf("%-15s halte %d '%s' | jarak %.1f m | %s | simpul dikembangkan %d\n", nm[m], r.tgt, N[r.tgt].nama.c_str(), j,
               b ? "TERHALANG" : (to_string((int)w) + " dtk").c_str(), r.expanded); }
}
int main(int argc, char** argv) {
    if (argc < 4 || !muat(argv[1], argv[2])) { puts("Pakai: main nodes.csv edges.csv <single lat lon sk|batch|sens|dinamis|semua>"); return 1; }
    string m = argv[3];
    printf("Graf: %d simpul, %d ruas, %d halte\n", (int)N.size(), (int)E.size(), (int)count_if(N.begin(), N.end(), [](const Node& x) { return x.halte; }));
    if (m == "single" && argc >= 7) { modeSingle(atof(argv[4]), atof(argv[5]), atoi(argv[6])); return 0; }
    siapkan(); printf("Titik awal valid: %d (seed %u)\n", (int)starts.size(), SEED);
    if (m == "batch" || m == "semua") modeBatch();
    if (m == "sens" || m == "semua") modeSens();
    if (m == "dinamis" || m == "semua") modeDinamis();
    return 0;
}