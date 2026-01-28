#ifndef FSS_COMMON_H
#define FSS_COMMON_H

#include <cpuid.h>
#include <gmp.h>
#include <gmpxx.h>
#include <iostream>
#include <openssl/aes.h>
#include <openssl/evp.h>
#include <openssl/rand.h>
#include <stdint.h>
#include <string>
#include <cstring> 

using namespace std;

// Define 128-bit Integer Type
typedef unsigned __int128 uint128_t;

const int initPRFLen = 4;

struct Fss {
    AES_KEY* aes_keys;
    uint32_t numBits; 
    mpz_class prime;
    uint32_t numParties; 
    uint32_t numKeys;
};

struct CWEq {
    unsigned char cs[2][16];
    unsigned char ct[2];
};

struct CWLt {
    unsigned char cs[2][16];
    unsigned char ct[2];
    uint128_t cv[2]; // 128-bit support
};

struct ServerKeyEq {
    unsigned char s[2][16];
    unsigned char t[2];
    CWEq* cw[2];
    mpz_class w;
};

struct ServerKeyLt {
    unsigned char s[2][16];
    unsigned char t[2];
    uint128_t v[2]; // 128-bit support
    CWLt* cw[2];
};

struct MPLtKey {
    unsigned char*** s;
    uint32_t** aValue;
    uint32_t** cw;
    uint32_t* wVal;
};

// Restored MPKey struct
struct MPKey {
    unsigned char** sigma;
    uint32_t** cw;
};

// Helper: Get bit from 128-bit integer
inline int getBit(uint128_t n, uint32_t pos) {
    return (int)((n >> (128 - pos)) & 1);
}

// Helper: Bytes to 128-bit
inline uint128_t byteArr2Int128(unsigned char* arr) {
    uint128_t val = 0;
    // Assume Little Endian for consistency with GMP export/import in tests
    // Or simpler: construct by shifting
    for(int i=15; i>=0; i--) {
        val = (val << 8) | arr[i];
    }
    return val;
}

// Restored: Bytes to 64-bit (Required for internal PRF tree logic)
inline uint64_t byteArr2Int64(unsigned char* arr)
{
    uint64_t i = ((unsigned long) arr[7] << 56) | ((unsigned long)arr[6] << 48) | ((unsigned long)arr[5] << 40) |
                ((unsigned long) arr[4] << 32) | ((unsigned long) arr[3] << 24) |
                ((unsigned long) arr[2] << 16) | ((unsigned long) arr[1] << 8) | ((unsigned long) arr[0]);
    return i;
}

// Restored: Bytes to 32-bit (Required for MP protocols)
inline uint32_t byteArr2Int32(unsigned char* arr)
{
    uint32_t a = uint32_t((unsigned char)(arr[0]) << 24 |
            (unsigned char)(arr[1]) << 16 |
            (unsigned char)(arr[2]) << 8 |
            (unsigned char)(arr[3]));
    return a;
}

AES_KEY* prf(unsigned char* out, unsigned char* key, uint64_t in_size, AES_KEY* aes_keys, uint32_t numKeys);

#endif