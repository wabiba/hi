#ifndef SCMP_H
#define SCMP_H

#include "ddcf.h"

struct SCMPKey {
    DDCFKey Keyddcf;
    uint128_t Rb; // 修改: uint32_t -> uint128_t
};

// 修改接口参数为 uint128_t
std::pair<SCMPKey, SCMPKey> GenSCMP(uint32_t n, uint128_t r1, uint128_t r2, uint128_t rout);
uint128_t EvalSCMP(uint32_t b, const SCMPKey& key, uint128_t x, uint128_t y);

#endif