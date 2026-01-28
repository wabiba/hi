#ifndef DDCF_H
#define DDCF_H

#include "fss-client.h"
#include "fss-server.h"

struct DDCFKey {
    ServerKeyLt KeyPart;
    uint128_t S;     // 修改: uint32_t -> uint128_t
    Fss* fpk; 
};

// 修改接口参数为 uint128_t
std::pair<DDCFKey, DDCFKey> GenDDCF(uint32_t n, uint128_t alpha, uint128_t beta1, uint128_t beta2);
uint128_t EvalDDCF(uint32_t b, DDCFKey& key, uint128_t x);

#endif