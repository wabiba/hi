
#include "scmp.h"
#include <iostream>
#include <vector>
#include <numeric>
#include <random>
#include <cassert>
#include <chrono>
#include <iomanip>
#include <gmpxx.h> 

const int BIT_LENGTH = 128; 
const size_t DIM_F = 10000; 
const size_t DIM_M = 300;    
const uint32_t DEGREE_D = 2; 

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

using Matrix = std::vector<std::vector<mpz_class>>;

Matrix randMatrix(size_t rows, size_t cols) {
    Matrix m(rows, std::vector<mpz_class>(cols));
    for(size_t i=0; i<rows; ++i)
        for(size_t j=0; j<cols; ++j) m[i][j] = randVal128();
    return m;
}

Matrix matAdd(const Matrix& A, const Matrix& B) {
    size_t rows = A.size();
    size_t cols = A[0].size();
    Matrix R(rows, std::vector<mpz_class>(cols));
    for(size_t i=0; i<rows; ++i)
        for(size_t j=0; j<cols; ++j) R[i][j] = add(A[i][j], B[i][j]);
    return R;
}

Matrix matSub(const Matrix& A, const Matrix& B) {
    size_t rows = A.size();
    size_t cols = A[0].size();
    Matrix R(rows, std::vector<mpz_class>(cols));
    for(size_t i=0; i<rows; ++i)
        for(size_t j=0; j<cols; ++j) R[i][j] = sub(A[i][j], B[i][j]);
    return R;
}

std::vector<mpz_class> vecMatMul(const std::vector<mpz_class>& v, const Matrix& M) {
    size_t f = v.size();
    size_t m = M[0].size();
    std::vector<mpz_class> res(m, 0);
    for (size_t j = 0; j < m; ++j) {
        for (size_t i = 0; i < f; ++i) {
            mpz_class prod = (v[i] * M[i][j]) % MOD;
            res[j] = add(res[j], prod);
        }
    }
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

mpz_class power(mpz_class base, uint32_t exp) {
    mpz_class res;
    mpz_powm_ui(res.get_mpz_t(), base.get_mpz_t(), exp, MOD.get_mpz_t());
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


struct ServerInput {
    std::vector<mpz_class> x; 
    Matrix S;                 
    std::vector<mpz_class> w; 
    std::vector<mpz_class> c; 
    mpz_class t;              
};

struct OfflineData {
    std::vector<mpz_class> p; 
    Matrix Q;                 
    std::vector<mpz_class> r; 
    std::vector<mpz_class> e; 
    std::vector<mpz_class> u_share; 
    mpz_class a;
    mpz_class v;
    std::vector<mpz_class> h; 
    mpz_class j;
    SCMPKey k;
    uint32_t o; 
};

int main() {
    init_modulus();
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    
    std::cout << "--- Polynomial-SVM Protocol Test (128-bit Arithmetic) ---\n";
    std::cout << "Configuration:\n";
    std::cout << "  Field Size: 2^" << BIT_LENGTH << "\n";
    std::cout << "  Features (f): " << DIM_F << "\n";
    std::cout << "  Support Vectors (m): " << DIM_M << "\n";
    std::cout << "  Polynomial Degree (d): " << DEGREE_D << "\n\n";

    std::vector<mpz_class> x_real = randVector(DIM_F);
    Matrix S_real = randMatrix(DIM_F, DIM_M);
    std::vector<mpz_class> w_real = randVector(DIM_M);
    std::vector<mpz_class> c_real = randVector(DIM_M);
    mpz_class t_real = randVal128();

    ServerInput I0, I1;
    I0.x = randVector(DIM_F);
    I0.S = randMatrix(DIM_F, DIM_M);
    I0.w = randVector(DIM_M);
    I0.c = randVector(DIM_M);
    I0.t = randVal128();

    I1.x = vecSub(x_real, I0.x);
    I1.S = matSub(S_real, I0.S);
    I1.w = vecSub(w_real, I0.w);
    I1.c = vecSub(c_real, I0.c);
    I1.t = sub(t_real, I0.t);

    std::cout << "[Offline] Generating Keys and Masks...\n";
    
    std::vector<mpz_class> p = randVector(DIM_F);
    Matrix Q = randMatrix(DIM_F, DIM_M);
    std::vector<mpz_class> r = randVector(DIM_M);
    std::vector<mpz_class> u = randVector(DIM_M); 
    std::vector<mpz_class> e = randVector(DIM_M);
    mpz_class a = randVal128();
    mpz_class v = randVal128();
    uint32_t o = 5; 
    uint32_t gamma_small = 12345; 

    std::vector<mpz_class> pQ = vecMatMul(p, Q);
    std::vector<mpz_class> h = vecSub(vecAdd(pQ, r), u);
    mpz_class ue = dotProduct(u, e);
    mpz_class j = add(add(ue, a), gamma_small);

    auto keys = GenSCMP(32, gamma_small, o, (uint32_t)v.get_ui());

    OfflineData K0, K1;
    K0.o = o; K1.o = o;

    K0.p = randVector(DIM_F);
    K0.Q = randMatrix(DIM_F, DIM_M);
    K0.r = randVector(DIM_M);
    K0.e = randVector(DIM_M);
    K0.u_share = randVector(DIM_M);
    K0.a = randVal128();
    K0.v = randVal128();
    K0.h = randVector(DIM_M);
    K0.j = randVal128();
    K0.k = keys.first;

    K1.p = vecSub(p, K0.p);
    K1.Q = matSub(Q, K0.Q);
    K1.r = vecSub(r, K0.r);
    K1.e = vecSub(e, K0.e);
    K1.u_share = vecSub(u, K0.u_share);
    K1.a = sub(a, K0.a);
    K1.v = sub(v, K0.v);
    K1.h = vecSub(h, K0.h);
    K1.j = sub(j, K0.j);
    K1.k = keys.second;


    std::vector<double> times_ms;
    const int ITERATIONS = 10;

    for (int iter = 0; iter < ITERATIONS; ++iter) {
        auto start_time = std::chrono::high_resolution_clock::now();

        std::vector<mpz_class> hat_x0 = vecSub(I0.x, K0.p);
        Matrix hat_S0 = matSub(I0.S, K0.Q);
        std::vector<mpz_class> hat_c0 = vecSub(I0.c, K0.r);
        std::vector<mpz_class> hat_w0 = vecSub(I0.w, K0.e);
        mpz_class hat_t0 = sub(I0.t, K0.a);

        std::vector<mpz_class> hat_x1 = vecSub(I1.x, K1.p);
        Matrix hat_S1 = matSub(I1.S, K1.Q);
        std::vector<mpz_class> hat_c1 = vecSub(I1.c, K1.r);
        std::vector<mpz_class> hat_w1 = vecSub(I1.w, K1.e);
        mpz_class hat_t1 = sub(I1.t, K1.a);

        std::vector<mpz_class> hat_x = vecAdd(hat_x0, hat_x1);
        Matrix hat_S = matAdd(hat_S0, hat_S1);
        std::vector<mpz_class> hat_c = vecAdd(hat_c0, hat_c1);
        std::vector<mpz_class> hat_w = vecAdd(hat_w0, hat_w1);
        mpz_class hat_t = add(hat_t0, hat_t1);

        std::vector<mpz_class> g_term0_1 = vecMatMul(hat_x, K0.Q);
        std::vector<mpz_class> g_term0_2 = vecMatMul(K0.p, hat_S);
        std::vector<mpz_class> hat_g0 = vecAdd(vecAdd(g_term0_1, g_term0_2), K0.h);

        std::vector<mpz_class> g_term1_1 = vecMatMul(hat_x, hat_S);
        std::vector<mpz_class> g_term1_2 = vecMatMul(hat_x, K1.Q);
        std::vector<mpz_class> g_term1_3 = vecMatMul(K1.p, hat_S);
        std::vector<mpz_class> hat_g1 = vecAdd(vecAdd(vecAdd(vecAdd(g_term1_1, g_term1_2), g_term1_3), hat_c), K1.h);

        std::vector<mpz_class> hat_g = vecAdd(hat_g0, hat_g1);
        std::vector<mpz_class> g = vecAdd(hat_g, u);

        std::vector<mpz_class> kappa(DIM_M);
        for(size_t i=0; i<DIM_M; ++i) {
            kappa[i] = power(g[i], DEGREE_D);
        }

        std::vector<mpz_class> hat_kappa = vecAdd(kappa, u);

        mpz_class z0_term1 = dotProduct(hat_kappa, K0.e);
        mpz_class z0_term2 = dotProduct(K0.u_share, hat_w);
        mpz_class hat_z0 = add(add(z0_term1, z0_term2), K0.j);

        mpz_class z1_term0 = dotProduct(hat_kappa, hat_w);
        mpz_class z1_term1 = dotProduct(hat_kappa, K1.e);
        mpz_class z1_term2 = dotProduct(K1.u_share, hat_w);
        mpz_class hat_z1 = add(add(add(add(z1_term0, z1_term1), z1_term2), hat_t), K1.j);

        mpz_class hat_z = add(hat_z0, hat_z1);

        uint128_t z_val = mpz_to_u128(hat_z);

        uint128_t beta_hat0 = EvalSCMP(0, K0.k, z_val, o);
        uint128_t beta_hat1 = EvalSCMP(1, K1.k, z_val, o);

        (void)beta_hat0; (void)beta_hat1;

        auto end_time = std::chrono::high_resolution_clock::now();
        
        std::chrono::duration<double, std::milli> duration = end_time - start_time;
        times_ms.push_back(duration.count());

        std::cout << "Iteration " << (iter+1) << ": " 
                  << std::fixed << std::setprecision(4) << duration.count() << " ms" << std::endl;
    }

    double sum = 0;
    for(double t : times_ms) sum += t;
    std::cout << "------------------------------------------------\n";
    std::cout << "Average Online Time (128-bit Poly-SVM): " << (sum / ITERATIONS) << " ms\n";
    std::cout << "------------------------------------------------\n";

    return 0;
}