#include "fss-client.h"
#include <openssl/rand.h>
#include <openssl/aes.h>
#include <cstring> // For memset, memcpy

void initializeClient(Fss* f, uint32_t numBits, uint32_t numParties) {
    f->numBits = numBits;
    f->aes_keys = (AES_KEY*) malloc(sizeof(AES_KEY)*initPRFLen);
    for (int i = 0; i < initPRFLen; i++) {
        unsigned char rand_bytes[16];
        if (!RAND_bytes(rand_bytes, 16)) printf("Random bytes failed.\n");
        AES_set_encrypt_key(rand_bytes, 128, &(f->aes_keys[i]));
    }
    f->numParties = numParties;
    mpz_class p;
    mpz_ui_pow_ui(p.get_mpz_t(), 2, 32);
    mpz_nextprime(f->prime.get_mpz_t(), p.get_mpz_t());
    f->numKeys = initPRFLen;
}

void generateTreeEq(Fss* f, ServerKeyEq* k0, ServerKeyEq* k1, uint64_t a_i, uint64_t b_i){
    uint32_t n = f->numBits;
    k0->cw[0] = (CWEq*) malloc(sizeof(CWEq) * (n-1));
    k0->cw[1] = (CWEq*) malloc(sizeof(CWEq) * (n-1));
    k1->cw[0] = (CWEq*) malloc(sizeof(CWEq) * (n-1));
    k1->cw[1] = (CWEq*) malloc(sizeof(CWEq) * (n-1));
    int a = getBit(a_i, (64-n+1));
    int na = a ^ 1;
    unsigned char s0[32], s1[32];
    int aStart = 16 * a;
    int naStart = 16 *na;
    RAND_bytes((unsigned char*) (s0 + aStart), 16);
    RAND_bytes((unsigned char*) (s1 + aStart), 16);
    RAND_bytes((unsigned char*) (s0 + naStart), 16);
    memcpy((unsigned char*)(s1 + naStart), (unsigned char*)(s0 + naStart), 16);
    unsigned char t0[2], t1[2], temp[2];
    RAND_bytes((unsigned char*) temp, 2);
    t0[a] = temp[0] % 2;
    t1[a] = (t0[a] + 1) % 2;
    t0[na] = temp[1] % 2;
    t1[na] = t0[na];
    memcpy(k0->s[0], s0, 16);
    memcpy(k0->s[1], (unsigned char*)(s0 + 16), 16);
    memcpy(k1->s[0], s1, 16);
    memcpy(k1->s[1], (unsigned char*) (s1 + 16), 16);
    k0->t[0] = t0[0]; k0->t[1] = t0[1];
    k1->t[0] = t1[0]; k1->t[1] = t1[1];
    unsigned char key0[16], key1[16];
    memcpy(key0, (unsigned char*) (s0 + aStart), 16);
    memcpy(key1, (unsigned char*) (s1 + aStart), 16);
    unsigned char tbit0 = t0[a], tbit1 = t1[a];
    unsigned char cs0[32], cs1[32], ct0[2], ct1[2], out0[48], out1[48];
    for (uint32_t i = 0; i < n; i++) {
        f->aes_keys = prf(out0, key0, 48, f->aes_keys, f->numKeys);
        f->aes_keys = prf(out1, key1, 48, f->aes_keys, f->numKeys);
        memcpy(s0, out0, 32); memcpy(s1, out1, 32);
        t0[0] = out0[32] % 2; t0[1] = out0[33] % 2;
        t1[0] = out1[32] % 2; t1[1] = out1[33] % 2;
        if (i == n-1) break;
        a = getBit(a_i, (64-n+i+2)); na = a ^ 1;
        aStart = 16 * a; naStart = 16 * na;
        RAND_bytes((unsigned char*) (cs0 + aStart), 16);
        RAND_bytes((unsigned char*) (cs1 + aStart), 16);
        RAND_bytes((unsigned char*) (cs0 + naStart), 16);
        for (uint32_t j = 0; j < 16; j++) cs1[naStart+j] = s0[naStart+j] ^ s1[naStart+j] ^ cs0[naStart+j];
        RAND_bytes(temp, 2);
        ct0[a] = temp[0] % 2; ct1[a] = ct0[a] ^ t0[a] ^ t1[a] ^ 1;
        ct0[na] = temp[1] % 2; ct1[na] = ct0[na] ^ t0[na] ^ t1[na];
        memcpy(k0->cw[0][i].cs[0], cs0, 16); memcpy(k0->cw[0][i].cs[1], (unsigned char*) (cs0 + 16), 16);
        k0->cw[0][i].ct[0] = ct0[0]; k0->cw[0][i].ct[1] = ct0[1];
        memcpy(k0->cw[1][i].cs[0], cs1, 16); memcpy(k0->cw[1][i].cs[1], (unsigned char*) (cs1 + 16), 16);
        k0->cw[1][i].ct[0] = ct1[0]; k0->cw[1][i].ct[1] = ct1[1];
        memcpy(k1->cw[0][i].cs[0], cs0, 16); memcpy(k1->cw[0][i].cs[1], (unsigned char*) (cs0 + 16), 16);
        k1->cw[0][i].ct[0] = ct0[0]; k1->cw[0][i].ct[1] = ct0[1];
        memcpy(k1->cw[1][i].cs[0], cs1, 16); memcpy(k1->cw[1][i].cs[1], (unsigned char*) (cs1 + 16), 16);
        k1->cw[1][i].ct[0] = ct1[0]; k1->cw[1][i].ct[1] = ct1[1];
        unsigned char* cs; unsigned char* ct;
        if (tbit0 == 1) { cs = cs1; ct = ct1; } else { cs = cs0; ct = ct0; }
        for (uint32_t j = 0; j < 16; j++) key0[j] = s0[aStart+j] ^ cs[aStart+j];
        tbit0 = t0[a] ^ ct[a];
        if (tbit1 == 1) { cs = cs1; ct = ct1; } else { cs = cs0; ct = ct0; }
        for (uint32_t j = 0; j < 16; j++) key1[j] = s1[aStart+j] ^ cs[aStart+j];
        tbit1 = t1[a] ^ ct[a];
    }
    k0->w = 0; k1->w = 0;
}

// 128-bit version
void generateTreeLt(Fss* f, ServerKeyLt* k0, ServerKeyLt* k1, uint128_t a_i, uint128_t b_i){
    uint32_t n = f->numBits;
    k0->cw[0] = (CWLt*) malloc(sizeof(CWLt) * (n-1));
    k0->cw[1] = (CWLt*) malloc(sizeof(CWLt) * (n-1));
    k1->cw[0] = (CWLt*) malloc(sizeof(CWLt) * (n-1));
    k1->cw[1] = (CWLt*) malloc(sizeof(CWLt) * (n-1));

    int a = getBit(a_i, (128-n+1));
    int na = a ^ 1;
    unsigned char s0[32], s1[32];
    int aStart = 16 * a; int naStart = 16 *na;
    RAND_bytes((unsigned char*) (s0 + aStart), 16);
    RAND_bytes((unsigned char*) (s1 + aStart), 16);
    RAND_bytes((unsigned char*) (s0 + naStart), 16);
    memcpy((unsigned char*)(s1 + naStart), (unsigned char*)(s0 + naStart), 16);
    unsigned char t0[2], t1[2], temp[2];
    RAND_bytes((unsigned char*) temp, 2);
    t0[a] = temp[0] % 2; t1[a] = (t0[a] + 1) % 2;
    t0[na] = temp[1] % 2; t1[na] = t0[na];

    unsigned char temp_v[16]; 
    RAND_bytes(temp_v, 16);
    k0->v[a] = byteArr2Int128(temp_v);
    k1->v[a] = k0->v[a];

    RAND_bytes(temp_v, 16);
    k0->v[na] = byteArr2Int128(temp_v);
    k1->v[na] = k0->v[na] - b_i*a;

    memcpy(k0->s[0], s0, 16); memcpy(k0->s[1], (unsigned char*)(s0 + 16), 16);
    memcpy(k1->s[0], s1, 16); memcpy(k1->s[1], (unsigned char*) (s1 + 16), 16);
    k0->t[0] = t0[0]; k0->t[1] = t0[1];
    k1->t[0] = t1[0]; k1->t[1] = t1[1];

    unsigned char key0[16], key1[16];
    memcpy(key0, (unsigned char*) (s0 + aStart), 16);
    memcpy(key1, (unsigned char*) (s1 + aStart), 16);
    unsigned char tbit0 = t0[a], tbit1 = t1[a];
    unsigned char cs0[32], cs1[32], ct0[2], ct1[2], out0[64], out1[64];
    
    uint128_t v0[2], v1[2], cv[2][2], v;

    for (uint32_t i = 0; i < n-1; i++) {
        f->aes_keys = prf(out0, key0, 64, f->aes_keys, f->numKeys);
        f->aes_keys = prf(out1, key1, 64, f->aes_keys, f->numKeys);
        memcpy(s0, out0, 32); memcpy(s1, out1, 32);
        t0[0] = out0[32] % 2; t0[1] = out0[33] % 2;
        t1[0] = out1[32] % 2; t1[1] = out1[33] % 2;

        v0[0] = (uint128_t)byteArr2Int64((unsigned char*) (out0 + 40));
        v0[1] = (uint128_t)byteArr2Int64((unsigned char*) (out0 + 48));
        v1[0] = (uint128_t)byteArr2Int64((unsigned char*) (out1 + 40));
        v1[1] = (uint128_t)byteArr2Int64((unsigned char*) (out1 + 48));

        a = getBit(a_i, (128-n+i+2)); na = a ^ 1;
        aStart = 16 * a; naStart = 16 * na;
        RAND_bytes((unsigned char*) (cs0 + aStart), 16);
        RAND_bytes((unsigned char*) (cs1 + aStart), 16);
        RAND_bytes((unsigned char*) (cs0 + naStart), 16);
        for (uint32_t j = 0; j < 16; j++) cs1[naStart+j] = s0[naStart+j] ^ s1[naStart+j] ^ cs0[naStart+j];
        RAND_bytes(temp, 2);
        ct0[a] = temp[0] % 2; ct1[a] = ct0[a] ^ t0[a] ^ t1[a] ^ 1;
        ct0[na] = temp[1] % 2; ct1[na] = ct0[na] ^ t0[na] ^ t1[na];
        
        unsigned char temp_cv[16];
        RAND_bytes(temp_cv, 16);
        cv[tbit0][a] = byteArr2Int128(temp_cv);
        v = (cv[tbit0][a] + v0[a]);
        v = (v - v1[a]);
        cv[tbit1][a] = v;
        
        RAND_bytes(temp_cv, 16);
        cv[tbit0][na] = byteArr2Int128(temp_cv);
        v = (cv[tbit0][na] + v0[na]);
        v = (v - v1[na]);
        cv[tbit1][na] = (v - b_i*a);

        memcpy(k0->cw[0][i].cs[0], cs0, 16); memcpy(k0->cw[0][i].cs[1], (unsigned char*) (cs0 + 16), 16);
        k0->cw[0][i].ct[0] = ct0[0]; k0->cw[0][i].ct[1] = ct0[1];
        memcpy(k0->cw[1][i].cs[0], cs1, 16); memcpy(k0->cw[1][i].cs[1], (unsigned char*) (cs1 + 16), 16);
        k0->cw[1][i].ct[0] = ct1[0]; k0->cw[1][i].ct[1] = ct1[1];
        k0->cw[0][i].cv[0] = cv[0][0]; k0->cw[0][i].cv[1] = cv[0][1];
        k0->cw[1][i].cv[0] = cv[1][0]; k0->cw[1][i].cv[1] = cv[1][1];
        memcpy(k1->cw[0][i].cs[0], cs0, 16); memcpy(k1->cw[0][i].cs[1], (unsigned char*) (cs0 + 16), 16);
        k1->cw[0][i].ct[0] = ct0[0]; k1->cw[0][i].ct[1] = ct0[1];
        memcpy(k1->cw[1][i].cs[0], cs1, 16); memcpy(k1->cw[1][i].cs[1], (unsigned char*) (cs1 + 16), 16);
        k1->cw[1][i].ct[0] = ct1[0]; k1->cw[1][i].ct[1] = ct1[1];
        k1->cw[0][i].cv[0] = cv[0][0]; k1->cw[0][i].cv[1] = cv[0][1];
        k1->cw[1][i].cv[0] = cv[1][0]; k1->cw[1][i].cv[1] = cv[1][1];

        unsigned char* cs; unsigned char* ct;
        if (tbit0 == 1) { cs = cs1; ct = ct1; } else { cs = cs0; ct = ct0; }
        for (uint32_t j = 0; j < 16; j++) key0[j] = s0[aStart+j] ^ cs[aStart+j];
        tbit0 = t0[a] ^ ct[a];
        if (tbit1 == 1) { cs = cs1; ct = ct1; } else { cs = cs0; ct = ct0; }
        for (uint32_t j = 0; j < 16; j++) key1[j] = s1[aStart+j] ^ cs[aStart+j];
        tbit1 = t1[a] ^ ct[a];
    }
}

void generateTreeEqMParty(Fss* f, uint64_t a, uint64_t b, MPKey* keys) {}