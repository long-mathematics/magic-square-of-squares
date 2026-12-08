// Compile with g++ -O3 -std=c++17 -fopenmp code/genus_two_height.cpp -lgmpxx -lgmp.
// Input is the full stdout from MSS_HEIGHT=yes gp -fq -s 128M code/genus_two_joint_sieve.gp.
#include <algorithm>
#include <array>
#include <climits>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <gmpxx.h>

using I = __int128_t;
using namespace std;
static_assert(LONG_MAX >= 9223372036854775807LL);
constexpr long H = 2000000000000000L;
constexpr array<int,12> primes = {19,43,79,97,101,107,607,1117,1231,1669,1913,2423};

void check(bool ok) {
    if (!ok) throw runtime_error("height certificate failed");
}
int inv(int a, int p) {
    for (int i=1; i<p; ++i) if ((a*i-1)%p == 0) return i;
    throw runtime_error("non-unit");
}

// Test the sextic after multiplying by n^6. Small prime tests only save time.
bool square(long m, long n) {
    for (int p : {7,11,13,17,29,31,37,41,47}) {
        long a=m%p, b=n%p, c=a*a*a, d=a*a*b, e=a*b*b, f=b*b*b;
        long v=(8*c-12*d+4*e-f)*(16*c-12*d-4*e-f)%p;
        long power=1;
        for (int j=0; j<(p-1)/2; ++j) power=power*v%p;
        if (power && (power-1)%p) return false;
    }
    mpz_class a=m, b=n, c=a*a*a, d=a*a*b, e=a*b*b, f=b*b*b;
    mpz_class v=(8*c-12*d+4*e-f)*(16*c-12*d-4*e-f);
    return mpz_perfect_square_p(v.get_mpz_t());
}

struct Box {
    int branch;
    I modulus;
    vector<vector<I>> terms;
    long combinations=1, tried=0, reconstructed=0, found=0;

    explicit Box(istringstream& is) {
        check(bool(is >> branch) && (branch==1 || branch==2));
        // z=1/x=2/(1-t). In branch 1 use 2t=1 mod 16. In branch 2 use t=-2 mod 16.
        int two=branch==1 ? 64 : 32;
        modulus=two;
        for (int p : primes) modulus*=p;
        check(modulus > 2*I(H)*H);
        add(two,{branch==1 ? 4 : (2*inv(3,32))%32});
        for (int p : primes) {
            int q, size;
            check(bool(is >> q >> size) && q==p && size>0 && size<p);
            vector<int> values;
            for (int i=0; i<size; ++i) {
                int t;
                check(bool(is >> t) && 0<=t && t<p && t!=1);
                values.push_back(2*inv(1-t,p)%p);
            }
            add(p,values);
        }
        string extra;
        check(!(is >> extra));
    }

    void add(int p, const vector<int>& residues) {
        I cofactor=modulus/p;
        int inverse=inv(int(cofactor%p),p);
        terms.emplace_back();
        for (int r : residues) terms.back().push_back(cofactor*((inverse*r)%p));
        combinations*=long(residues.size());
    }

    void reconstruct(I r) {
        ++tried;
        // Each pair (remainder, coefficient) satisfies remainder = r*coefficient mod M.
        I old=modulus, u=r, prev=0, v=1;
        while (u>H) {
            I q=old/u, next=old-q*u, w=prev-q*v;
            prev=v; v=w; old=u; u=next;
        }
        if (!u || !v || v>H || v< -H) return;
        // u/v is the proposed reciprocal. Thus x=v/u and u is positive.
        long m=long(v), n=long(u);
        if (gcd(m,n)!=1) return;
        ++reconstructed;
        if (!square(m,n)) return;
        check(branch==1 ? (m==1 && n==4) : (m==3 && n==2));
        ++found;
    }

    void visit(size_t i=0, I r=0) {
        if (i==terms.size()) { reconstruct(r); return; }
        for (I b : terms[i]) {
            I s=r+b;
            visit(i+1,s>=modulus ? s-modulus : s);
        }
    }
};

int main() {
    vector<Box> boxes;
    string line;
    bool complete=false;
    while (getline(cin,line)) {
        check(line.find("***")==string::npos);
        if (line=="SIEVE COMPLETE") complete=true;
        if (line.compare(0,4,"BOX ")==0) {
            istringstream is(line.substr(4));
            boxes.emplace_back(is);
        }
    }
    check(complete && boxes.size()==7 && boxes[0].branch==1);
    for (size_t j=1;j<boxes.size();++j) check(boxes[j].branch==2);
    #pragma omp parallel for schedule(dynamic)
    for (int j=0;j<7;++j) boxes[j].visit();
    long total=0, half=0, even=0;
    for (const auto& b : boxes) {
        check(b.combinations==b.tried);
        total+=b.tried;
        (b.branch==1 ? half : even)+=b.found;
        cout << b.branch << "  CRT tuples " << b.tried << ", reduced fractions "
             << b.reconstructed << ", square values " << b.found << '\n';
    }
    check(half && even);
    cout << "Checked " << total << " tuples through x-height " << H
         << ". Only 1/4 and 3/2 in the two open branches.\n";
}
