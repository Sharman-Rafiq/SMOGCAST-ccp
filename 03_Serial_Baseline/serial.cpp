
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
using Clock = chrono::steady_clock;

static double seconds_since(Clock::time_point t0) {
    return chrono::duration<double>(Clock::now() - t0).count();
}

// --------------------------------------------------------------------
//  Configuration
// --------------------------------------------------------------------
struct Config {
    string tier = "S";          // S=1 km, M=250 m, L=100 m, XL=50 m
    double domain_m = 120000.0; // 120 km x 120 km
    double hours = 48.0;
    int members = 1;            // ensemble members to simulate
    double K = 50.0;            // diffusion coefficient [m^2/s]
    double lambda = 1.0e-5;     // decay rate [1/s]   (ASSUMPTION, see report)
    double uv_max = 3.0;        // |u|,|v| bound used for the stability limit [m/s]
    double C0 = 80.0;           // initial background PM2.5 [ug/m^3] (ASSUMPTION)
    double east_inflow = 200.0; // mean crop-burning inflow on east boundary [ug/m^3]
    double thr1 = 150.0, thr2 = 250.0; // client thresholds [ug/m^3]
    int topk = 20;              // hotspots per hour
    unsigned seed = 2026;
    string input_mode = "builtin";  // builtin | files
    string input_dir = "input";
    string out_dir = "output";
    bool write_output = true;
};

static double tier_dx(const string& t) {
    if (t == "S") return 1000.0;
    if (t == "M") return 250.0;
    if (t == "L") return 100.0;
    if (t == "XL") return 50.0;
    cerr << "Unknown tier '" << t << "' (use S, M, L or XL)\n";
    exit(1);
}

static void load_config(const string& path, Config& c) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open config file " << path << "\n"; exit(1); }
    string line;
    while (getline(f, line)) {
        auto hash = line.find('#');
        if (hash != string::npos) line = line.substr(0, hash);
        auto eq = line.find('=');
        if (eq == string::npos) continue;
        auto trim = [](string s) {
            s.erase(0, s.find_first_not_of(" \t\r"));
            s.erase(s.find_last_not_of(" \t\r") + 1);
            return s;
        };
        string k = trim(line.substr(0, eq)), v = trim(line.substr(eq + 1));
        if (k == "tier") c.tier = v;
        else if (k == "members") c.members = stoi(v);
        else if (k == "hours") c.hours = stod(v);
        else if (k == "K") c.K = stod(v);
        else if (k == "lambda") c.lambda = stod(v);
        else if (k == "uv_max") c.uv_max = stod(v);
        else if (k == "C0") c.C0 = stod(v);
        else if (k == "east_inflow") c.east_inflow = stod(v);
        else if (k == "threshold1") c.thr1 = stod(v);
        else if (k == "threshold2") c.thr2 = stod(v);
        else if (k == "topk") c.topk = stoi(v);
        else if (k == "seed") c.seed = (unsigned)stoul(v);
        else if (k == "input_mode") c.input_mode = v;
        else if (k == "input_dir") c.input_dir = v;
        else if (k == "out_dir") c.out_dir = v;
        else if (k == "write_output") c.write_output = (v == "1" || v == "true");
        else cerr << "Warning: unknown config key '" << k << "' ignored\n";
    }
}

// --------------------------------------------------------------------
//  Grid geometry and time step
// --------------------------------------------------------------------
struct Grid {
    int NX, NY, W;        // W = NX + 2 (row width including ghosts)
    double dx;
    double dt;            // time step [s]
    int steps_per_hour;
    int total_steps;
    size_t size() const { return (size_t)W * (NY + 2); }
    size_t idx(int i, int j) const { return (size_t)j * W + i; }
};

static Grid make_grid(const Config& c) {
    Grid g;
    g.dx = tier_dx(c.tier);
    g.NX = g.NY = (int)llround(c.domain_m / g.dx);
    g.W = g.NX + 2;
    double dt_max = 0.9 / ((2.0 * c.uv_max) / g.dx + 4.0 * c.K / (g.dx * g.dx));
    g.steps_per_hour = (int)ceil(3600.0 / dt_max);   // round dt DOWN
    g.dt = 3600.0 / g.steps_per_hour;
    g.total_steps = (int)llround(g.steps_per_hour * c.hours);
    return g;
}

// --------------------------------------------------------------------
//  Input data
//  input_mode=files   : read instructor-supplied CSV files (format to be
//                       confirmed by the instructor; see README).
//  input_mode=builtin : deterministic PLACEHOLDER fields used only until the
//                       instructor's generator output is available. Defined in
//                       physical coordinates so every tier sees the same field.
// --------------------------------------------------------------------
struct Inputs {
    vector<double> traffic, industry, crop;  // base emission fields [ug/m^3/s]
    vector<int> district;                    // 0..8, -1 for ghosts
    vector<double> pop;                      // population per cell
    // hourly spatially-uniform wind per member: wind[m][h] = {u, v}
    vector<vector<pair<double, double>>> wind;
    int ndist = 9;
};

static double diurnal_traffic(int hour_of_day) {
    // two rush-hour peaks (08:00, 18:00) on top of a base load
    auto bump = [](double h, double c) { return exp(-0.5 * pow((h - c) / 1.5, 2)); };
    double h = hour_of_day;
    return 0.4 + 0.8 * bump(h, 8) + 1.0 * bump(h, 18);
}
static double crop_factor(int hour_of_day) {
    // stubble burning peaks in the evening/night
    return 0.6 + 0.4 * cos(2.0 * M_PI * (hour_of_day - 21) / 24.0);
}

static vector<double> read_csv_grid(const string& path, const Grid& g) {
    ifstream f(path);
    if (!f) { cerr << "Cannot open input file " << path << "\n"; exit(1); }
    vector<double> a(g.size(), 0.0);
    string line;
    int j = g.NY;   // first CSV row = northern-most row
    while (getline(f, line) && j >= 1) {
        stringstream ss(line);
        string cell;
        int i = 1;
        while (getline(ss, cell, ',') && i <= g.NX) a[g.idx(i++, j)] = stod(cell);
        if (i - 1 != g.NX) { cerr << path << ": row has " << i - 1 << " values, expected " << g.NX << "\n"; exit(1); }
        --j;
    }
    if (j != 0) { cerr << path << ": expected " << g.NY << " rows\n"; exit(1); }
    return a;
}

static Inputs make_inputs(const Config& c, const Grid& g) {
    Inputs in;
    size_t N = g.size();
    in.traffic.assign(N, 0.0);
    in.industry.assign(N, 0.0);
    in.crop.assign(N, 0.0);
    in.district.assign(N, -1);
    in.pop.assign(N, 0.0);

    // 9 districts = 3 x 3 blocks of 40 km (placeholder for the instructor's mask)
    for (int j = 1; j <= g.NY; ++j)
        for (int i = 1; i <= g.NX; ++i) {
            double x = (i - 0.5) * g.dx, y = (j - 0.5) * g.dx;
            int bx = min(2, (int)(x / (c.domain_m / 3))), by = min(2, (int)(y / (c.domain_m / 3)));
            in.district[g.idx(i, j)] = by * 3 + bx;
        }

    if (c.input_mode == "files") {
        in.traffic = read_csv_grid(c.input_dir + "/emission_traffic.csv", g);
        in.industry = read_csv_grid(c.input_dir + "/emission_industry.csv", g);
        in.crop = read_csv_grid(c.input_dir + "/emission_crop.csv", g);
        in.pop = read_csv_grid(c.input_dir + "/population.csv", g);
        vector<double> d = read_csv_grid(c.input_dir + "/district_mask.csv", g);
        for (size_t k = 0; k < N; ++k) in.district[k] = (int)d[k] - 1; // file uses 1..9
        // ghosts must stay -1
        for (int j = 0; j <= g.NY + 1; ++j) { in.district[g.idx(0, j)] = -1; in.district[g.idx(g.NX + 1, j)] = -1; }
        for (int i = 0; i <= g.NX + 1; ++i) { in.district[g.idx(i, 0)] = -1; in.district[g.idx(i, g.NY + 1)] = -1; }
        // winds.csv: member,hour,u,v  (one line per member and hour)
        ifstream f(c.input_dir + "/winds.csv");
        if (!f) { cerr << "Cannot open winds.csv\n"; exit(1); }
        in.wind.assign(c.members, vector<pair<double, double>>((int)c.hours, {0, 0}));
        string line;
        while (getline(f, line)) {
            if (line.empty() || !isdigit((unsigned char)line[0])) continue; // skip header
            int m, h; double u, v; char comma;
            stringstream ss(line);
            ss >> m >> comma >> h >> comma >> u >> comma >> v;
            if (m < c.members && h < (int)c.hours) in.wind[m][h] = {u, v};
        }
        return in;
    }

    // ---------------- builtin placeholder fields ----------------
    mt19937 rng(c.seed);
    uniform_real_distribution<double> U01(0.0, 1.0);
    const double L = c.domain_m, cx = 0.5 * L, cy = 0.5 * L;
    struct Pt { double x, y, q; };
    vector<Pt> kilns;
    for (int k = 0; k < 25; ++k)
        kilns.push_back({(0.15 + 0.7 * U01(rng)) * L, (0.15 + 0.7 * U01(rng)) * L, 0.010 + 0.015 * U01(rng)});

    for (int j = 1; j <= g.NY; ++j)
        for (int i = 1; i <= g.NX; ++i) {
            size_t id = g.idx(i, j);
            double x = (i - 0.5) * g.dx, y = (j - 0.5) * g.dx;
            double r2 = (x - cx) * (x - cx) + (y - cy) * (y - cy);
            // population: dense city core + suburbs
            in.pop[id] = (g.dx * g.dx / 1e6) * (20000.0 * exp(-r2 / (2 * 12e3 * 12e3)) + 500.0);
            // traffic: city core + two arterial roads (E-W and N-S) + ring
            double core = exp(-r2 / (2 * 10e3 * 10e3));
            double road = exp(-pow((y - cy) / 800.0, 2)) + exp(-pow((x - cx) / 800.0, 2));
            double ring = exp(-pow((sqrt(r2) - 20e3) / 700.0, 2));
            in.traffic[id] = 0.0040 * core + 0.0020 * road * exp(-r2 / (2 * 40e3 * 40e3)) + 0.0015 * ring;
            // industries and brick kilns: Gaussian puffs, sigma = 1 km
            double s = 0.0;
            for (auto& p : kilns) s += p.q * exp(-((x - p.x) * (x - p.x) + (y - p.y) * (y - p.y)) / (2 * 1e3 * 1e3));
            in.industry[id] = s;
            // crop-burning band: last 10 km near the eastern boundary
            in.crop[id] = 0.003 * exp(-pow((L - x) / 6e3, 2));
        }

    // winds: easterly flow (u<0 carries crop smoke westward into the city), perturbed per member
    in.wind.assign(c.members, vector<pair<double, double>>((int)c.hours));
    for (int m = 0; m < c.members; ++m) {
        mt19937 r(c.seed * 7919u + 101u * (unsigned)m);
        normal_distribution<double> N01(0.0, 1.0);
        double du = (m == 0) ? 0.0 : 0.5 * N01(r), dv = (m == 0) ? 0.0 : 0.5 * N01(r);
        for (int h = 0; h < (int)c.hours; ++h) {
            double u = -1.2 + du + 0.4 * sin(2 * M_PI * h / 24.0) + ((m == 0) ? 0.0 : 0.2 * N01(r));
            double v = 0.3 + dv + 0.5 * cos(2 * M_PI * h / 24.0) + ((m == 0) ? 0.0 : 0.2 * N01(r));
            u = max(-c.uv_max, min(c.uv_max, u));
            v = max(-c.uv_max, min(c.uv_max, v));
            in.wind[m][h] = {u, v};
        }
    }
    return in;
}

// --------------------------------------------------------------------
//  Boundary conditions (applied to the ghost ring before every step)
//    east  : Dirichlet inflow  C = C_east(t)  (crop-burning smoke)
//    west, north, south : zero-gradient (outflow) C_ghost = C_edge
// --------------------------------------------------------------------
static void apply_boundaries(vector<double>& C, const Grid& g, double c_east) {
    for (int j = 1; j <= g.NY; ++j) {
        C[g.idx(0, j)] = C[g.idx(1, j)];
        C[g.idx(g.NX + 1, j)] = c_east;
    }
    for (int i = 1; i <= g.NX; ++i) {
        C[g.idx(i, 0)] = C[g.idx(i, 1)];
        C[g.idx(i, g.NY + 1)] = C[g.idx(i, g.NY)];
    }
}

// --------------------------------------------------------------------
//  ONE TIME STEP: 5-point stencil, reads cur, writes nxt (never in place)
//  This loop nest is the hotspot that Phase 2 parallelises.
// --------------------------------------------------------------------
static void stencil_step(const double* __restrict cur, double* __restrict nxt, const double* __restrict S,
                         const Grid& g, double K, double lambda, double u, double v) {
    const double dt = g.dt, idx1 = 1.0 / g.dx, idx2 = 1.0 / (g.dx * g.dx);
    const int W = g.W;
    for (int j = 1; j <= g.NY; ++j) {
        for (int i = 1; i <= g.NX; ++i) {
            const size_t id = (size_t)j * W + i;
            const double c = cur[id], e = cur[id + 1], w = cur[id - 1], n = cur[id + W], s = cur[id - W];
            const double diff = K * (e + w + n + s - 4.0 * c) * idx2;
            const double ax = (u >= 0.0) ? u * (c - w) * idx1 : u * (e - c) * idx1;   // upwind in x
            const double ay = (v >= 0.0) ? v * (c - s) * idx1 : v * (n - c) * idx1;   // upwind in y
            nxt[id] = c + dt * (diff - (ax + ay) - lambda * c + S[id]);
        }
    }
}

// --------------------------------------------------------------------
//  Hourly reductions
// --------------------------------------------------------------------
struct HourStats {
    vector<double> mean, maxv, expo;   // per district
    vector<long> gt1, gt2;             // cells above thresholds per district
    double expo_all;                   // population-weighted exposure, whole domain
    vector<pair<double, size_t>> hot;  // top-k (value, cell index), descending
};

static HourStats reduce_hour(const vector<double>& C, const Inputs& in, const Grid& g, const Config& c) {
    int D = in.ndist;
    HourStats h;
    vector<double> sum(D, 0), cnt(D, 0), ps(D, 0), pw(D, 0);
    h.maxv.assign(D, -1e300);
    h.gt1.assign(D, 0);
    h.gt2.assign(D, 0);
    priority_queue<pair<double, size_t>, vector<pair<double, size_t>>, greater<>> heap; // min-heap
    double PS = 0, PW = 0;
    for (int j = 1; j <= g.NY; ++j)
        for (int i = 1; i <= g.NX; ++i) {
            size_t id = g.idx(i, j);
            double v = C[id];
            int d = in.district[id];
            sum[d] += v; cnt[d] += 1;
            h.maxv[d] = max(h.maxv[d], v);
            ps[d] += in.pop[id] * v; pw[d] += in.pop[id];
            if (v > c.thr1) h.gt1[d]++;
            if (v > c.thr2) h.gt2[d]++;
            if ((int)heap.size() < c.topk) heap.push({v, id});
            else if (v > heap.top().first) { heap.pop(); heap.push({v, id}); }
        }
    h.mean.resize(D); h.expo.resize(D);
    for (int d = 0; d < D; ++d) {
        h.mean[d] = cnt[d] > 0 ? sum[d] / cnt[d] : 0;
        h.expo[d] = pw[d] > 0 ? ps[d] / pw[d] : 0;
        PS += ps[d]; PW += pw[d];
    }
    h.expo_all = PW > 0 ? PS / PW : 0;
    while (!heap.empty()) { h.hot.push_back(heap.top()); heap.pop(); }
    reverse(h.hot.begin(), h.hot.end());
    return h;
}

// 1 km coarse averages (for the public exceedance-probability map)
static void coarse_1km(const vector<double>& C, const Grid& g, int f, vector<double>& out) {
    int NC = g.NX / f;
    out.assign((size_t)NC * NC, 0.0);
    for (int j = 1; j <= g.NY; ++j)
        for (int i = 1; i <= g.NX; ++i)
            out[(size_t)((j - 1) / f) * NC + (i - 1) / f] += C[g.idx(i, j)];
    for (auto& v : out) v /= (double)f * f;
}

static uint64_t fnv1a(const vector<double>& C, const Grid& g) {
    uint64_t h = 1469598103934665603ULL;
    for (int j = 1; j <= g.NY; ++j)
        for (int i = 1; i <= g.NX; ++i) {
            uint64_t b; double v = C[g.idx(i, j)]; memcpy(&b, &v, 8);
            for (int k = 0; k < 8; ++k) { h ^= (b >> (8 * k)) & 0xff; h *= 1099511628211ULL; }
        }
    return h;
}

// --------------------------------------------------------------------
//  Timers for the profile (Step 4 / A1.4)
// --------------------------------------------------------------------
struct Timers { double setup = 0, boundary = 0, emission = 0, stencil = 0, reduce = 0, output = 0; };

// --------------------------------------------------------------------
//  Full forecast
// --------------------------------------------------------------------
static int run_forecast(const Config& c) {
    auto t_total = Clock::now();
    Timers T;
    auto t0 = Clock::now();
    Grid g = make_grid(c);
    Inputs in = make_inputs(c, g);
    const int H = (int)c.hours, f = (int)llround(1000.0 / g.dx), NC = g.NX / f;
    vector<int> ex1((size_t)NC * NC, 0), ex2((size_t)NC * NC, 0);          // members exceeding (1 km map)
    vector<double> dist_ex1(in.ndist, 0);                                       // members whose district max > thr1
    vector<double> cur(g.size()), nxt(g.size()), S(g.size(), 0.0), coarse, cmax;
    T.setup = seconds_since(t0);

    printf("SmogCast serial baseline\n");
    printf("  tier %s  dx = %.0f m  grid %d x %d  members %d\n", c.tier.c_str(), g.dx, g.NX, g.NY, c.members);
    printf("  dt = %.4f s  steps/hour = %d  total steps = %d\n", g.dt, g.steps_per_hour, g.total_steps);
    printf("  cell updates per member = %.3e\n", (double)g.NX * g.NY * g.total_steps);
    printf("  input mode: %s\n", c.input_mode.c_str());

    FILE *fs = nullptr, *fh = nullptr;
    if (c.write_output) {
        string cmd = "mkdir -p \"" + c.out_dir + "\"";
#ifdef _WIN32
        cmd = "if not exist \"" + c.out_dir + "\" mkdir \"" + c.out_dir + "\"";
#endif
        if (system(cmd.c_str()) != 0) { cerr << "cannot create output dir\n"; return 1; }
        fs = fopen((c.out_dir + "/hourly_stats.csv").c_str(), "w");
        fh = fopen((c.out_dir + "/hotspots.csv").c_str(), "w");
        if (!fs || !fh) { cerr << "cannot write output files\n"; return 1; }
        fprintf(fs, "member,hour,district,mean,max,pop_exposure,cells_gt_thr1,cells_gt_thr2\n");
        fprintf(fh, "member,hour,rank,i,j,x_km,y_km,pm25\n");
    }

    uint64_t checksum0 = 0;
    for (int m = 0; m < c.members; ++m) {
        fill(cur.begin(), cur.end(), c.C0);
        fill(nxt.begin(), nxt.end(), c.C0);
        cmax.assign((size_t)NC * NC, 0.0);
        vector<double> dmax(in.ndist, 0.0);
        for (int h = 0; h < H; ++h) {
            // hourly emission field S = traffic*f(t) + industry + crop*g(t)
            t0 = Clock::now();
            double ft = diurnal_traffic((18 + h) % 24), fc = crop_factor((18 + h) % 24); // run starts 18:00
            for (size_t k = 0; k < S.size(); ++k) S[k] = in.traffic[k] * ft + in.industry[k] + in.crop[k] * fc;
            double c_east = c.east_inflow * fc;
            double u = in.wind[m][h].first, v = in.wind[m][h].second;
            T.emission += seconds_since(t0);

            for (int s = 0; s < g.steps_per_hour; ++s) {
                t0 = Clock::now();
                apply_boundaries(cur, g, c_east);
                T.boundary += seconds_since(t0);
                t0 = Clock::now();
                stencil_step(cur.data(), nxt.data(), S.data(), g, c.K, c.lambda, u, v);
                swap(cur, nxt);                       // double buffering
                T.stencil += seconds_since(t0);
            }

            t0 = Clock::now();
            HourStats hs = reduce_hour(cur, in, g, c);
            coarse_1km(cur, g, f, coarse);
            for (size_t k = 0; k < coarse.size(); ++k) cmax[k] = max(cmax[k], coarse[k]);
            for (int d = 0; d < in.ndist; ++d) dmax[d] = max(dmax[d], hs.mean[d]);
            T.reduce += seconds_since(t0);

            if (c.write_output) {
                t0 = Clock::now();
                for (int d = 0; d < in.ndist; ++d)
                    fprintf(fs, "%d,%d,%d,%.6f,%.6f,%.6f,%ld,%ld\n", m, h + 1, d + 1, hs.mean[d], hs.maxv[d],
                            hs.expo[d], hs.gt1[d], hs.gt2[d]);
                for (size_t r = 0; r < hs.hot.size(); ++r) {
                    size_t id = hs.hot[r].second;
                    int jj = (int)(id / g.W), ii = (int)(id % g.W);
                    fprintf(fh, "%d,%d,%zu,%d,%d,%.3f,%.3f,%.6f\n", m, h + 1, r + 1, ii, jj, (ii - 0.5) * g.dx / 1000,
                            (jj - 0.5) * g.dx / 1000, hs.hot[r].first);
                }
                T.output += seconds_since(t0);
            }
        }
        for (size_t k = 0; k < cmax.size(); ++k) { ex1[k] += cmax[k] > c.thr1; ex2[k] += cmax[k] > c.thr2; }
        for (int d = 0; d < in.ndist; ++d) dist_ex1[d] += dmax[d] > c.thr1;

        uint64_t cs = fnv1a(cur, g);
        if (m == 0) checksum0 = cs;
        double mn = 1e300, mx = -1e300, sm = 0;
        for (int j = 1; j <= g.NY; ++j)
            for (int i = 1; i <= g.NX; ++i) { double v = cur[g.idx(i, j)]; mn = min(mn, v); mx = max(mx, v); sm += v; }
        printf("  member %2d done: final min %.3f  mean %.3f  max %.3f  checksum %016llx\n", m, mn,
               sm / ((double)g.NX * g.NY), mx, (unsigned long long)cs);

        if (c.write_output && m == 0) {   // reference field for Phase 2 comparisons
            t0 = Clock::now();
            FILE* fb = fopen((c.out_dir + "/final_field_member0_" + c.tier + ".bin").c_str(), "wb");
            int32_t hdr[2] = {g.NX, g.NY};
            fwrite(hdr, sizeof(int32_t), 2, fb);
            for (int j = 1; j <= g.NY; ++j) fwrite(&cur[g.idx(1, j)], sizeof(double), g.NX, fb);
            fclose(fb);
            T.output += seconds_since(t0);
        }
    }

    if (c.write_output) {
        t0 = Clock::now();
        fclose(fs); fclose(fh);
        FILE* fp = fopen((c.out_dir + "/exceedance_prob_1km.csv").c_str(), "w");
        fprintf(fp, "i_km,j_km,p_exceed_thr1,p_exceed_thr2\n");
        for (int j = 0; j < NC; ++j)
            for (int i = 0; i < NC; ++i)
                fprintf(fp, "%d,%d,%.4f,%.4f\n", i + 1, j + 1, ex1[(size_t)j * NC + i] / (double)c.members,
                        ex2[(size_t)j * NC + i] / (double)c.members);
        fclose(fp);
        FILE* fd = fopen((c.out_dir + "/district_advisory.csv").c_str(), "w");
        fprintf(fd, "district,p_hourly_mean_exceeds_thr1,advisory\n");
        for (int d = 0; d < in.ndist; ++d) {
            double p = dist_ex1[d] / c.members;
            fprintf(fd, "%d,%.4f,%s\n", d + 1, p, p >= 0.5 ? "CLOSE_SCHOOLS" : "OPEN");
        }
        fclose(fd);
        T.output += seconds_since(t0);
    }

    double total = seconds_since(t_total);
    printf("\nTiming (seconds, wall-clock, std::chrono::steady_clock)\n");
    printf("  setup/input %.4f | emission %.4f | boundary %.4f | stencil %.4f | reductions %.4f | output %.4f\n",
           T.setup, T.emission, T.boundary, T.stencil, T.reduce, T.output);
    printf("  TOTAL %.4f s   stencil share %.1f%%   ns per cell update %.3f\n", total, 100.0 * T.stencil / total,
           1e9 * T.stencil / ((double)g.NX * g.NY * g.total_steps * c.members));
    printf("  member-0 checksum %016llx\n", (unsigned long long)checksum0);

    // one machine-readable line, appended to timing.csv (used by run_baseline scripts)
    FILE* ft = fopen("timing.csv", "a");
    if (ft) {
        fseek(ft, 0, SEEK_END);
        if (ftell(ft) == 0) fprintf(ft, "tier,members,setup,emission,boundary,stencil,reduce,output,total,ns_per_update\n");
        fprintf(ft, "%s,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f\n", c.tier.c_str(), c.members, T.setup, T.emission,
                T.boundary, T.stencil, T.reduce, T.output, total,
                1e9 * T.stencil / ((double)g.NX * g.NY * g.total_steps * c.members));
        fclose(ft);
    }
    return 0;
}

// --------------------------------------------------------------------
//  Built-in verification tests (A1.3 evidence)
// --------------------------------------------------------------------
static int failures = 0;
static void check(bool ok, const string& name, const string& detail) {
    printf("  [%s] %-52s %s\n", ok ? "PASS" : "FAIL", name.c_str(), detail.c_str());
    if (!ok) ++failures;
}
static double interior_sum(const vector<double>& C, const Grid& g) {
    double s = 0;
    for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) s += C[g.idx(i, j)];
    return s;
}
static void neumann_all(vector<double>& C, const Grid& g) {   // zero-gradient on all 4 sides
    for (int j = 1; j <= g.NY; ++j) { C[g.idx(0, j)] = C[g.idx(1, j)]; C[g.idx(g.NX + 1, j)] = C[g.idx(g.NX, j)]; }
    for (int i = 1; i <= g.NX; ++i) { C[g.idx(i, 0)] = C[g.idx(i, 1)]; C[g.idx(i, g.NY + 1)] = C[g.idx(i, g.NY)]; }
}

static int run_tests() {
    printf("SmogCast serial baseline - verification tests\n");
    Config c; c.tier = "S";
    Grid g = make_grid(c);
    char buf[256];

    // T1: work table from the brief
    {
        int exp_steps[4] = {1200, 5232, 15360, 38400};
        const char* tiers[4] = {"S", "M", "L", "XL"};
        bool ok = true; string d;
        for (int t = 0; t < 4; ++t) {
            Config ct; ct.tier = tiers[t];
            Grid gt = make_grid(ct);
            ok &= gt.total_steps == exp_steps[t];
            d += string(tiers[t]) + "=" + to_string(gt.total_steps) + " ";
        }
        check(ok, "T1 steps for 48 h match CCP table", d);
    }
    vector<double> cur(g.size()), nxt(g.size()), S(g.size(), 0.0);

    // T2: uniform field stays uniform (diffusion + advection, closed boundaries, no decay/source)
    {
        fill(cur.begin(), cur.end(), 100.0);
        for (int s = 0; s < 200; ++s) { neumann_all(cur, g); stencil_step(cur.data(), nxt.data(), S.data(), g, 50, 0, 2.0, -1.5); swap(cur, nxt); }
        double err = 0;
        for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) err = max(err, fabs(cur[g.idx(i, j)] - 100.0));
        snprintf(buf, sizeof buf, "max |C-100| = %.2e", err);
        check(err < 1e-10, "T2 uniform field is a fixed point", buf);
    }
    // T3: pure decay matches the discrete solution C0*(1-lambda*dt)^n and analytic exp(-lambda t)
    {
        double lam = 1e-5; int n = 1200;
        fill(cur.begin(), cur.end(), 100.0);
        for (int s = 0; s < n; ++s) { neumann_all(cur, g); stencil_step(cur.data(), nxt.data(), S.data(), g, 50, lam, 0, 0); swap(cur, nxt); }
        double disc = 100.0 * pow(1 - lam * g.dt, n), ana = 100.0 * exp(-lam * g.dt * n);
        double v = cur[g.idx(60, 60)];
        snprintf(buf, sizeof buf, "C=%.6f discrete=%.6f analytic=%.6f", v, disc, ana);
        // forward Euler: relative error vs exp() is about n*(lambda*dt)^2/2
        double bound = 1.5 * n * pow(lam * g.dt, 2) / 2;
        check(fabs(v - disc) < 1e-9 && fabs(v - ana) / ana < bound, "T3 decay-only vs exact solution", buf);
    }
    // T4: diffusion with zero-gradient boundaries conserves total mass
    {
        fill(cur.begin(), cur.end(), 0.0);
        cur[g.idx(60, 60)] = 1e6;
        double m0 = interior_sum(cur, g);
        for (int s = 0; s < 1200; ++s) { neumann_all(cur, g); stencil_step(cur.data(), nxt.data(), S.data(), g, 50, 0, 0, 0); swap(cur, nxt); }
        double rel = fabs(interior_sum(cur, g) - m0) / m0;
        snprintf(buf, sizeof buf, "relative mass change = %.2e", rel);
        check(rel < 1e-12, "T4 diffusion conserves mass", buf);
    }
    // T5: symmetric puff stays symmetric under x and y reflection (no wind)
    {
        fill(cur.begin(), cur.end(), 0.0);
        // symmetric about the centre line between cells 60 and 61
        cur[g.idx(60, 60)] = cur[g.idx(61, 60)] = cur[g.idx(60, 61)] = cur[g.idx(61, 61)] = 1000.0;
        for (int s = 0; s < 300; ++s) { neumann_all(cur, g); stencil_step(cur.data(), nxt.data(), S.data(), g, 50, 1e-5, 0, 0); swap(cur, nxt); }
        double err = 0;
        for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) {
            err = max(err, fabs(cur[g.idx(i, j)] - cur[g.idx(g.NX + 1 - i, j)]));
            err = max(err, fabs(cur[g.idx(i, j)] - cur[g.idx(i, g.NY + 1 - j)]));
        }
        snprintf(buf, sizeof buf, "max asymmetry = %.2e", err);
        check(err < 1e-10, "T5 reflection symmetry preserved", buf);
    }
    // T6: positivity and stability with max wind at the stability limit
    {
        fill(cur.begin(), cur.end(), 0.0);
        cur[g.idx(80, 40)] = 1e4;
        double mn = 0;
        for (int s = 0; s < 100; ++s) {
            neumann_all(cur, g);
            stencil_step(cur.data(), nxt.data(), S.data(), g, 50, 1e-5, 3.0, -3.0); swap(cur, nxt);
        }
        double mx = 0;
        for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) { mn = min(mn, cur[g.idx(i, j)]); mx = max(mx, cur[g.idx(i, j)]); }
        snprintf(buf, sizeof buf, "min = %.3e  max = %.3e (start 1e4)", mn, mx);
        check(mn >= 0 && mx <= 1e4, "T6 stable & non-negative at |u|=|v|=3 m/s", buf);
    }
    // T7: puff is advected downwind in the correct direction (u>0 => moves east)
    {
        fill(cur.begin(), cur.end(), 0.0);
        cur[g.idx(30, 60)] = 1e4;
        for (int s = 0; s < 200; ++s) { neumann_all(cur, g); stencil_step(cur.data(), nxt.data(), S.data(), g, 50, 0, 2.0, 0); swap(cur, nxt); }
        double sx = 0, sm = 0;
        for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) { sx += i * cur[g.idx(i, j)]; sm += cur[g.idx(i, j)]; }
        double moved_km = (sx / sm - 30) * g.dx / 1000, expect_km = 2.0 * 200 * g.dt / 1000;
        snprintf(buf, sizeof buf, "centre moved %.2f km, expected %.2f km", moved_km, expect_km);
        check(fabs(moved_km - expect_km) < 0.05 * expect_km, "T7 advection speed and direction", buf);
    }
    // T8: in-place update is NOT equivalent (shows why double buffering is required)
    {
        vector<double> a(g.size()), b(g.size());
        mt19937 r(1); uniform_real_distribution<double> U(50, 150);
        for (auto& x : a) x = U(r);
        vector<double> inplace = a;
        neumann_all(a, g); neumann_all(inplace, g);
        stencil_step(a.data(), b.data(), S.data(), g, 50, 1e-5, 1.0, 1.0);
        // in-place: write each result straight back into the array it reads from
        for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) {
            size_t id = g.idx(i, j);
            double cc = inplace[id], w = inplace[id - 1], s = inplace[id - g.W], e = inplace[id + 1], n = inplace[id + g.W];
            inplace[id] = cc + g.dt * (50 * (e + w + n + s - 4 * cc) / (g.dx * g.dx) - (cc - w) / g.dx - (cc - s) / g.dx - 1e-5 * cc);
        }
        double diff = 0;
        for (int j = 1; j <= g.NY; ++j) for (int i = 1; i <= g.NX; ++i) diff = max(diff, fabs(inplace[g.idx(i, j)] - b[g.idx(i, j)]));
        snprintf(buf, sizeof buf, "max difference after ONE step = %.3e", diff);
        check(diff > 1e-6, "T8 in-place update differs from double-buffered", buf);
    }
    // T9: full model is deterministic (two runs, identical checksum)
    {
        Config ct; ct.tier = "S"; ct.hours = 6; ct.members = 1; ct.write_output = false;
        Grid gt = make_grid(ct);
        Inputs in = make_inputs(ct, gt);
        uint64_t cs[2];
        for (int r = 0; r < 2; ++r) {
            vector<double> A(gt.size(), ct.C0), B(gt.size(), ct.C0), SS(gt.size());
            for (int h = 0; h < 6; ++h) {
                for (size_t k = 0; k < SS.size(); ++k) SS[k] = in.traffic[k] + in.industry[k] + in.crop[k];
                for (int s = 0; s < gt.steps_per_hour; ++s) {
                    apply_boundaries(A, gt, ct.east_inflow);
                    stencil_step(A.data(), B.data(), SS.data(), gt, ct.K, ct.lambda, in.wind[0][h].first, in.wind[0][h].second);
                    swap(A, B);
                }
            }
            cs[r] = fnv1a(A, gt);
        }
        snprintf(buf, sizeof buf, "checksums %016llx / %016llx", (unsigned long long)cs[0], (unsigned long long)cs[1]);
        check(cs[0] == cs[1], "T9 bit-for-bit reproducible", buf);
    }
    printf("\n%s: %d test(s) failed\n", failures ? "FAILED" : "ALL TESTS PASSED", failures);
    return failures ? 1 : 0;
}

// --------------------------------------------------------------------
int main(int argc, char** argv) {
    Config c;
    bool test = false;
    for (int a = 1; a < argc; ++a) if (string(argv[a]) == "--config" && a + 1 < argc) load_config(argv[a + 1], c);
    for (int a = 1; a < argc; ++a) {
        string s = argv[a];
        if (s == "--test") test = true;
        else if (s == "--tier" && a + 1 < argc) c.tier = argv[++a];
        else if (s == "--members" && a + 1 < argc) c.members = atoi(argv[++a]);
        else if (s == "--hours" && a + 1 < argc) c.hours = atof(argv[++a]);
        else if (s == "--out" && a + 1 < argc) c.out_dir = argv[++a];
        else if (s == "--no-output") c.write_output = false;
        else if (s == "--config") ++a;
        else { cerr << "Unknown option " << s << "\n"; return 1; }
    }
    if (test) return run_tests();
    return run_forecast(c);
}
