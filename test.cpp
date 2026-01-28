
#include "scmp.h"
#include <iostream>
#include <vector>
#include <numeric>
#include <random>
#include <cassert>
#include <chrono>
#include <iomanip>
#include <gmpxx.h> 

// --- Configuration ---
const int BIT_LENGTH = 128; 
const size_t DIM_F = 10000;  

mpz_class MOD; 

void init_modulus() {
    mpz_ui_pow_ui(MOD.get_mpz_t(), 2, BIT_LENGTH);
}

mpz_class randVal128() {
    static gmp_randclass rng(gmp_randinit_default);
    static bool seeded = false;
    if (!seeded) {
        rng.seed(time(NULL));
        seeded = true;
    }
    return rng.get_z_range(MOD);
}

std::vector<mpz_class> randVector(size_t size) {
    std::vector<mpz_class> v(size);
    for (size_t i = 0; i < size; ++i) v[i] = randVal128();
    return v;
}

mpz_class add(const mpz_class& a, const mpz_class& b) {
    return (a + b) % MOD;
}

mpz_class sub(const mpz_class& a, const mpz_class& b) {
    mpz_class res = a - b;
    if (res < 0) res += MOD;
    return res % MOD;
}

std::vector<mpz_class> vecAdd(const std::vector<mpz_class>& a, const std::vector<mpz_class>& b) {
    std::vector<mpz_class> res(a.size());
    for (size_t i = 0; i < a.size(); ++i) res[i] = add(a[i], b[i]);
    return res;
}

std::vector<mpz_class> vecSub(const std::vector<mpz_class>& a, const std::vector<mpz_class>& b) {
    std::vector<mpz_class> res(a.size());
    for (size_t i = 0; i < a.size(); ++i) res[i] = sub(a[i], b[i]);
    return res;
}

mpz_class dotProduct(const std::vector<mpz_class>& a, const std::vector<mpz_class>& b) {
    mpz_class res = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        mpz_class prod = (a[i] * b[i]) % MOD;
        res = add(res, prod);
    }
    return res;
}

uint128_t mpz_to_u128(const mpz_class& m) {
    unsigned char buf[16];
    memset(buf, 0, 16);
    size_t count;
    mpz_export(buf, &count, 1, 1, 0, 0, m.get_mpz_t());
    
    uint128_t res = 0;
    for(int i=15; i>=0; i--) {
        res = (res << 8) | buf[i];
    }
    return res;
}

struct PartyInput {
    std::vector<mpz_class> x;
    std::vector<mpz_class> w;
    mpz_class t;
};

struct OfflineKeys {
    SCMPKey k;      
    mpz_class h;     
    std::vector<mpz_class> p; 
    std::vector<mpz_class> q; 
    mpz_class r;     
    mpz_class v;     
    uint32_t o;      
};

// --- Main Test ---

int main() {
    init_modulus();
    std::setvbuf(stdout, nullptr, _IONBF, 0);

    std::cout << "--- Linear-SVM Protocol Test (128-bit Arithmetic) ---\n";
    std::cout << "Configuration:\n";
    std::cout << "  Field Size: 2^" << BIT_LENGTH << "\n";
    std::cout << "  Features (f): " << DIM_F << "\n\n";

    std::vector<mpz_class> x_real = randVector(DIM_F);
    std::vector<mpz_class> w_real = randVector(DIM_F);
    mpz_class t_real = randVal128();

    PartyInput P0_in, P1_in;
    P0_in.x = randVector(DIM_F);
    P0_in.w = randVector(DIM_F);
    P0_in.t = randVal128();

    P1_in.x = vecSub(x_real, P0_in.x);
    P1_in.w = vecSub(w_real, P0_in.w);
    P1_in.t = sub(t_real, P0_in.t);

    std::vector<mpz_class> p = randVector(DIM_F);
    std::vector<mpz_class> q = randVector(DIM_F);
    mpz_class r = randVal128();
    uint32_t o = 5; 
    uint32_t u = 1; 
    mpz_class v = randVal128(); 

    mpz_class pq = dotProduct(p, q);
    mpz_class h = add(add(pq, r), u);

    OfflineKeys K0, K1;
    K0.o = o; K1.o = o;

    K0.p = randVector(DIM_F);
    K0.q = randVector(DIM_F);
    K0.r = randVal128();
    K0.v = randVal128();
    K0.h = randVal128();

    K1.p = vecSub(p, K0.p);
    K1.q = vecSub(q, K0.q);
    K1.r = sub(r, K0.r);
    K1.v = sub(v, K0.v);
    K1.h = sub(h, K0.h);

    auto keys = GenSCMP(32, u, o, (uint128_t)mpz_to_u128(v));
    K0.k = keys.first;
    K1.k = keys.second;

    std::vector<double> times_ms;
    const int ITERATIONS = 10;

    for (int iter = 0; iter < ITERATIONS; ++iter) {
        auto start_time = std::chrono::high_resolution_clock::now();

        std::vector<mpz_class> hat_x0 = vecSub(P0_in.x, K0.p);
        std::vector<mpz_class> hat_w0 = vecSub(P0_in.w, K0.q);
        mpz_class hat_t0 = sub(P0_in.t, K0.r);

        std::vector<mpz_class> hat_x1 = vecSub(P1_in.x, K1.p);
        std::vector<mpz_class> hat_w1 = vecSub(P1_in.w, K1.q);
        mpz_class hat_t1 = sub(P1_in.t, K1.r);

        std::vector<mpz_class> hat_x = vecAdd(hat_x0, hat_x1);
        std::vector<mpz_class> hat_w = vecAdd(hat_w0, hat_w1);
        mpz_class hat_t = add(hat_t0, hat_t1);

        mpz_class g_hat0 = add(add(dotProduct(hat_x, K0.q), dotProduct(K0.p, hat_w)), K0.h);

        mpz_class term1 = dotProduct(hat_x, hat_w);
        mpz_class term2 = dotProduct(hat_x, K1.q);
        mpz_class term3 = dotProduct(K1.p, hat_w);
        mpz_class g_hat1 = add(add(add(add(term1, term2), term3), hat_t), K1.h);

        mpz_class g_hat = add(g_hat0, g_hat1);

        uint128_t z_val = mpz_to_u128(g_hat);

        uint128_t beta_hat0 = EvalSCMP(0, K0.k, z_val, o);
        uint128_t beta_hat1 = EvalSCMP(1, K1.k, z_val, o);

        (void)beta_hat0; (void)beta_hat1;

        auto end_time = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double, std::milli> duration = end_time - start_time;
        times_ms.push_back(duration.count());

        std::cout << "Iteration " << (iter + 1) << ": " 
                  << std::fixed << std::setprecision(4) << duration.count() << " ms" << std::endl;
    }

    double sum = 0;
    for(double t : times_ms) sum += t;
    std::cout << "\n------------------------------------------------\n";
    std::cout << "Average Online Time (128-bit Linear-SVM): " << (sum / ITERATIONS) << " ms\n";
    std::cout << "------------------------------------------------\n";

    return 0;
}