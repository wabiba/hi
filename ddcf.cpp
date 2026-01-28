#include "ddcf.h"
#include <random>

// 生成 128-bit 随机数的辅助函数
uint128_t rand128() {
    uint128_t r = 0;
    for(int i=0; i<4; i++) {
        r = (r << 32) | (rand() & 0xFFFFFFFF);
    }
    return r;
}

std::pair<DDCFKey, DDCFKey> GenDDCF(uint32_t n, uint128_t alpha, uint128_t beta1, uint128_t beta2) {
    // 128-bit 掩码
    uint128_t mask = ((uint128_t)1 << n) - 1; 
    if(n == 128) mask = (uint128_t)-1; // 处理溢出情况

    // 去掉 % 16，改为位掩码
    uint128_t beta = (beta1 - beta2) & mask;

    Fss* fClient = new Fss();
    initializeClient(fClient, n, 2);

    ServerKeyLt k0, k1;
    memset(&k0, 0, sizeof(ServerKeyLt));
    memset(&k1, 0, sizeof(ServerKeyLt));
    
    // 注意：这里调用底层 FSS，FSS 必须支持 uint128_t
    generateTreeLt(fClient, &k0, &k1, alpha, beta);

    uint128_t S0 = rand128() & mask;
    uint128_t S1 = (-beta2 + mask + 1 + S0) & mask;

    DDCFKey key0 = {k0, S0, fClient};
    DDCFKey key1 = {k1, S1, fClient};

    return {key0, key1};
}

uint128_t EvalDDCF(uint32_t b, DDCFKey& key, uint128_t x) {
    if (!key.fpk || !key.fpk->aes_keys) throw std::runtime_error("Key error");

    Fss fServer;
    initializeServer(&fServer, key.fpk);

    uint128_t mask = ((uint128_t)1 << key.fpk->numBits) - 1;
    if(key.fpk->numBits == 128) mask = (uint128_t)-1;

    // 调用底层 FSS 评估
    uint128_t yb = evaluateLt(&fServer, &key.KeyPart, x) & mask;

    if (b == 0) return (yb + key.S) & mask;
    else return (mask + 1 - yb - key.S) & mask;
}