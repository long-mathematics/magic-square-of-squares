// Exact two-dimensional lattice search for notes/square-gcd-sieve.md.
// Input from square_gcd_lines.py (including --small) or partial_square_gcd.py
// for the extensions in notes/partial-square-gcd.md.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

#ifdef NDEBUG
#error This verification needs assertions
#endif

using namespace std;
using I = int64_t;
using W = __int128_t;

struct Vec {
    I x, y;
    Vec operator+(Vec b) const { return {x+b.x, y+b.y}; }
    Vec operator-(Vec b) const { return {x-b.x, y-b.y}; }
    Vec operator*(I k) const { return {x*k, y*k}; }
    W dot(Vec b) const { return W(x)*b.x + W(y)*b.y; }
    W norm() const { return dot(*this); }
};

struct Basis { Vec a, b; };
struct Table {
    int p;
    vector<int> slopes, inv;
    vector<unsigned char> accept;

    int reduce(I x) const {
        int r = x%p;
        return r < 0 ? r+p : r;
    }
    int cross(Vec a, int j) const {
        return reduce(j == p ? a.x : a.y-j*a.x);
    }
    bool check(Vec a) const {
        // The caller has reduced to x > 0.
        return accept[(a.x%p)*p+reduce(a.y)];
    }
    void fill() {
        inv.resize(p);
        inv[1] = 1;
        for (int i=2; i<p; ++i) {
            inv[i] = p-(p/i)*inv[p%i]%p;
            assert(i*inv[i]%p == 1);
        }
        accept.resize(p*p);
        for (int j: slopes) {
            assert(0 <= j && j <= p);
            for (int k=1; k<p; ++k)
                accept[j == p ? k : k*p+k*j%p] = 1;
        }
    }
};

vector<Table> sieve;
vector<Basis> jobs;
struct Counts {
    I cells=0, tested=0, passed=0;
    void add(Counts r) {
        cells += r.cells;
        tested += r.tested;
        passed += r.passed;
    }
};

I bound;
int prefix, splitDepth;
bool bothSigns = false, expectPair = false;

I nearest(W num, W den) {
    return I((num + (num > 0 ? den/2 : -den/2))/den);
}

Basis refine(Basis parent, const Table& t, int j) {
    auto [a,b] = parent;
    int u = t.cross(a,j), v = t.cross(b,j);
    if (!u) {
        swap(u,v);
        swap(a,b);
    }
    assert(u);
    // The kernel of the new linear condition has index p.
    int h = t.reduce(-v*t.inv[u]);
    if (2*h > t.p) h -= t.p;
    b = b+a*h;
    a = a*t.p;
    // Euclidean reduction. Each subtraction strictly shortens b.
    while (true) {
        W A = a.norm(), C = b.norm();
        if (A > C) {
            swap(a,b);
            swap(A,C);
        }
        W J = a.dot(b);
        if (J+J <= A && J+J >= -A) return {a,b};
        b = b-a*nearest(J,A);
    }
}

void visit(Vec z, Counts& r) {
    if (z.x < 0) z = z*(-1);
    if (z.y == 0 || (!bothSigns && z.y<0) || !(z.x&1)) return;
    ++r.tested;
    for (unsigned i=prefix; i<sieve.size(); ++i)
        if (!sieve[i].check(z)) return;
    if (gcd(z.x,z.y) != 1) return;
    if (expectPair)
        assert((z.x==5 && z.y==-12) || (z.x==1517 && z.y==156));
    ++r.passed;
    #pragma omp critical
    { cout << "candidate " << z.x << ' ' << z.y << ' ' << I(z.norm()) << '\n'; }
}

void enumerate(Basis basis, Counts& r) {
    auto [a,b] = basis;
    ++r.cells;
    W A = a.norm();
    if (A > bound) return;
    visit(a,r);  // Only +/-a can be primitive on this line.
    W D = W(a.x)*b.y - W(a.y)*b.x, J = a.dot(b);
    for (I t=1; W(t)*t*D*D <= W(bound)*A; ++t) {
        // Start at the vector closest to the origin on this line.
        Vec w = b*t+a*nearest(-J*t,A);
        if (w.norm() > bound) continue;
        visit(w,r);
        for (Vec v=w+a; v.norm()<=bound; v=v+a) visit(v,r);
        for (Vec v=w-a; v.norm()<=bound; v=v-a) visit(v,r);
    }
}

void walk(Basis basis, int k, Counts& r, bool setup=false) {
    if (setup && k == splitDepth) {
        jobs.push_back(basis);
        return;
    }
    if (k == prefix) {
        enumerate(basis,r);
        return;
    }
    const Table& t = sieve[k];
    for (int j: t.slopes) walk(refine(basis,t,j), k+1, r, setup);
}

int main(int argc, char** argv) {
    string mode = argc==2 ? argv[1] : "";
    bool small = mode=="--small";
    expectPair = mode=="r";
    bothSigns = mode=="ab" || mode=="cd" || mode=="s" || mode=="r";
    int batch = 0, batches = 1;
    if (!small && argc == 3) {
        batch = stoi(argv[1]);
        batches = stoi(argv[2]);
    } else if (!small && !bothSigns && argc != 1) {
        cerr << "usage: check_square_gcd [--small | ab | cd | s | r | batch number_of_batches]\n";
        return 1;
    }
    bound = small ? 1000000 : 1000000000000000000LL;
    prefix = small ? 3 : 11;
    int scale = 4, rows = small ? 4 : 61;
    if (bothSigns) {
        if (mode != "ab") rows = 77;
        if (mode=="s" || mode=="r") scale = 2;
        prefix = mode=="ab" || mode=="r" ? 7 : 8;
        bound = mode=="r" ? 1000000000000LL :
                mode=="s" ? 100000000000000LL : 10000000000000LL;
    }
    int n;
    cin >> n;
    assert(cin && n == rows);
    sieve.resize(n);
    I determinant=scale, leaves=1;
    for (int i=0; i<n; ++i) {
        int h;
        auto& t = sieve[i];
        cin >> t.p >> h;
        assert(cin && t.p>=3 && t.p<700 && h>=1 && h<=t.p+1);
        t.slopes.resize(h);
        for (int& j: t.slopes) cin >> j;
        assert(cin);
        if (i < prefix) {
            assert(W(determinant)*t.p <= 40000000000000000LL);
            assert(W(leaves)*h <= 5500000000LL);
            determinant *= t.p;
            leaves *= h;
        }
        t.fill();
    }
    Counts total;
    splitDepth = min(6,prefix);
    walk({{1,0},{0,scale}},0,total,true);
    assert(1<=batches && batches<=int(jobs.size()) && batch>=0 && batch<batches);
    I begin = batch*I(jobs.size())/batches;
    I end = (batch+1)*I(jobs.size())/batches;
    #pragma omp parallel
    {
        Counts r;
        #pragma omp for schedule(dynamic,8)
        for (I i=begin; i<end; ++i) walk(jobs[i],splitDepth,r);
        #pragma omp critical
        { total.add(r); }
    }
    assert(total.cells == (end-begin)*(leaves/I(jobs.size())));
    cout << "batch " << batch << '/' << batches << " determinant " << determinant
         << " cells " << total.cells << " tested " << total.tested
         << " passed " << total.passed << endl;
    if (!small && total.passed != (mode=="r" ? 2 : 0)) return 2;
}
