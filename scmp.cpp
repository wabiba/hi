#include "scmp.h"

std::pair<SCMPKey, SCMPKey> GenSCMP(uint32_t n, uint128_t r1, uint128_t r2, uint128_t rout) {
    uint128_t mask = ((uint128_t)1 << n) - 1;
    if(n == 128) mask = (uint128_t)-1;

    uint128_t diff = (r1 - r2) & mask;
    uint128_t y    = ((mask + 1) - diff) & mask;
    
    // 取 MSB (第 n-1 位)
    uint128_t y_n1  = (y >> (n - 1)) & 1;
    uint128_t alpha = y & (((uint128_t)1 << (n - 1)) - 1); // 低 n-1 位

    uint128_t beta1 = 1 ^ y_n1;
    uint128_t beta2 = y_n1;

    auto ddcf_keys = GenDDCF(n, alpha, beta1, beta2);

    // 生成随机数 R_0, R_1
    uint128_t r_0 = 0; // 简单起见用 0，实际应用应用随机数
    for(int i=0; i<4; i++) r_0 = (r_0 << 32) | (rand() & 0xFFFFFFFF);
    r_0 &= mask;

    uint128_t r_1 = (rout + mask + 1 - r_0) & mask;

    SCMPKey key0 = {ddcf_keys.first, r_0};
    SCMPKey key1 = {ddcf_keys.second, r_1};
    
    return {key0, key1};
}

uint128_t EvalSCMP(uint32_t b, const SCMPKey& key, uint128_t x, uint128_t y) {
    // 动态获取 n (从 key 中)
    uint32_t n = key.Keyddcf.fpk->numBits;
    uint128_t mask = ((uint128_t)1 << n) - 1;
    if(n == 128) mask = (uint128_t)-1;

    // z = x - y mod 2^n
    uint128_t z = (x + mask + 1 - y) & mask;
    
    // z_n1 = MSB of z
    uint128_t z_n1 = (z >> (n - 1)) & 1;
    
    // z_low = Lower n-1 bits of z, INVERTED? 
    // 原代码逻辑: (1<<(n-1)) - 1 - (z & ...) 实际上是按位取反再截断
    uint128_t low_mask = ((uint128_t)1 << (n - 1)) - 1;
    uint128_t z_low_bits = z & low_mask;
    uint128_t z_n_minus_1 = low_mask - z_low_bits;

    DDCFKey ddcf_copy = key.Keyddcf;
    uint128_t mb = EvalDDCF(b, ddcf_copy, z_n_minus_1);

    uint128_t res = (b - (b * z_n1 + mb - 2 * z_n1 * mb) + key.Rb) & mask;
    return res;
}