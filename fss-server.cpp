#include "fss-server.h"

void initializeServer(Fss* fServer, Fss* fClient) {
    fServer->numKeys = fClient->numKeys;
    fServer->aes_keys = (AES_KEY*) malloc(sizeof(AES_KEY)*fClient->numKeys);
    memcpy(fServer->aes_keys, fClient->aes_keys, sizeof(AES_KEY)*fClient->numKeys);
    fServer->numBits = fClient->numBits;
    fServer->numParties = fClient->numParties;
    fServer->prime = fClient->prime;
}

mpz_class evaluateEq(Fss* f, ServerKeyEq *k, uint64_t x) {
    // Keep mostly original
    uint32_t n = f->numBits;
    int xi = getBit(x, (64-n+1));
    unsigned char s[16];
    memcpy(s, k->s[xi], 16);
    unsigned char t = k->t[xi];
    unsigned char sArray[32], temp[2], out[48];
    for (uint32_t i = 1; i < n+1; i++) {
        if(i!=n) xi = getBit(x, (64-n+i+1)); else xi = 0;
        prf(out, s, 48, f->aes_keys, f->numKeys);
        memcpy(sArray, out, 32);
        temp[0] = out[32] % 2; temp[1] = out[33] % 2;
        if (i == n) break;
        int xStart = 16 * xi;
        memcpy(s, (unsigned char*) (sArray + xStart), 16);
        for (uint32_t j = 0; j < 16; j++) s[j] = s[j] ^ k->cw[t][i-1].cs[xi][j];
        t = temp[xi] ^ k->cw[t][i-1].ct[xi];
    }
    mpz_class ans;
    unsigned char sIntArray[34];
    memcpy(sIntArray, sArray, 32);
    sIntArray[32] = temp[0]; sIntArray[33] = temp[1];
    mpz_import(ans.get_mpz_t(), 34, 1, sizeof(sIntArray[0]), 0, 0, sIntArray);
    ans = ans * k->w;
    ans = ans % f->prime;
    return ans;
}

// Updated for 128-bit
uint128_t evaluateLt(Fss* f, ServerKeyLt *k, uint128_t x) {
    uint32_t n = f->numBits;
    int xi = getBit(x, (128-n+1)); // Updated for 128-bit
    unsigned char s[16];
    memcpy(s, k->s[xi], 16);
    unsigned char t = k->t[xi];
    uint128_t v = k->v[xi];

    unsigned char sArray[32], temp[2], out[64];
    uint128_t temp_v;
    for (uint32_t i = 1; i < n; i++) {
        if(i!=n) xi = getBit(x, (128-n+i+1)); else xi = 0;
        prf(out, s, 64, f->aes_keys, f->numKeys);
        memcpy(sArray, out, 32);
        temp[0] = out[32] % 2; temp[1] = out[33] % 2;

        // Cast 64-bit PRF chunk to 128-bit
        temp_v = (uint128_t)byteArr2Int64((unsigned char*) (out + 40 + (8*xi)));
        
        int xStart = 16 * xi;
        memcpy(s, (unsigned char*) (sArray + xStart), 16);
        for (uint32_t j = 0; j < 16; j++) s[j] = s[j] ^ k->cw[t][i-1].cs[xi][j];
        v = (v + temp_v);
        v = (v + k->cw[t][i-1].cv[xi]);
        t = temp[xi] ^ k->cw[t][i-1].ct[xi];
    }
    return v;
}

// Stub
uint32_t evaluateEqMParty(Fss *f, MPKey* key, uint32_t x) { return 0; }