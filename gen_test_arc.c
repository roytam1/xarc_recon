/*
 * gen_test_arc.c - standalone test archive generator for the XARC C89
 * reconstruction.
 *
 * Builds a valid ARC archive containing deterministic sample members for
 * methods 2, 3, 4, 8, 9, 10 (both squashed and crushed) and 11 (distilled).
 *
 * Usage: gen_test_arc [output.arc]
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned char  u8;
typedef unsigned short u16;
typedef unsigned long  u32;

/* ------------------------------------------------------------------ */
/* CRC-16 and archive generation code (self-contained)                */
/* ------------------------------------------------------------------ */
/* ------------------------------------------------------------------ */
/* CRC-16, ARC polynomial 0xA001 (reflected), initial value 0         */
/* ------------------------------------------------------------------ */

static u16 crc_table[256];
static int crc_ready = 0;

static void init_crc_table(void)
{
    unsigned int i, c, k;
    if (crc_ready) return;
    for (i = 0; i < 256; i++) {
        c = i;
        for (k = 0; k < 8; k++) {
            if (c & 1) c = (c >> 1) ^ 0xA001u;
            else       c >>= 1;
        }
        crc_table[i] = (u16)c;
    }
    crc_ready = 1;
}
#define DG_SIZE 0x3620
static u8 dg[DG_SIZE];

static u16 dg_r16(u16 a)
{
    return (u16)(dg[a] | ((u16)dg[(u16)(a + 1)] << 8));
}

static void dg_w16(u16 a, u16 v)
{
    dg[a] = (u8)(v & 0xFF);
    dg[(u16)(a + 1)] = (u8)(v >> 8);
}

static int s16(u16 v)
{
    return (v & 0x8000) ? ((int)v - 0x10000) : (int)v;
}
static u8 huf1_sym[256];
static u8 huf1_len[256];

static void huf1_init(void)
{
    static const u8 inc_pos[5] = { 1, 4, 12, 24, 48 };
    int sym, l, prev_len, code, shift, cnt, p, base, si, al;
    int lens[64];

    si = 0;
    al = 3;
    for (sym = 0; sym < 64; sym++) {
        if (si < 5 && (int)inc_pos[si] == sym) {
            al++;
            si++;
        }
        lens[sym] = al;
    }

    code = 0;
    prev_len = 0;
    for (sym = 0; sym < 64; sym++) {
        l = lens[sym];
        if (l > prev_len) {
            code <<= (l - prev_len);
            prev_len = l;
        }
        shift = 8 - l;
        base = code << shift;
        cnt = 1 << shift;
        for (p = 0; p < cnt; p++) {
            huf1_sym[base + p] = (u8)sym;
            huf1_len[base + p] = (u8)l;
        }
        code++;
    }
}
static void m10_huf2_init(void)
{
    u16 bx, ax, si, cx, di, dx, bp;

    bx = 0x4E8;
    ax = 0;
    for (;;) {
        dg_w16((u16)(bx + 0x214E), bx);
        dg_w16((u16)(bx + 0x1C64), ax);
        bx = (u16)(bx - 2);
        if (s16(bx) < 0) break;
    }

    si = 0;
    cx = 0x272;
    di = 1;
    dx = 2;
    for (;;) {
        bx = (u16)(cx << 1);
        ax = (u16)(~si);
        dg_w16((u16)(bx + 0x2638), di);
        dg_w16((u16)(bx + 0x0DA6), ax);
        dg_w16((u16)(si + 0x2B22), bx);
        dg_w16((u16)(bx + 0x1C64), dx);
        cx = (u16)(cx - 1);
        si = (u16)(si + 2);
        if (si >= 0x274) break;
    }

    bp = 4;
    bx = 2;
    dx = 0x272;
    dg_w16((u16)(bx + 0x177A), dx);
    for (;;) {
        di = (u16)(dx << 1);
        si = (u16)(cx << 1);
        ax = (u16)(dg_r16((u16)(di + 0x2636)) + dg_r16((u16)(di + 0x2638)));
        dg_w16((u16)(si + 0x2638), ax);
        dg_w16((u16)(si + 0x0DA6), di);
        dg_w16((u16)(di + 0x128E), si);
        dg_w16((u16)(di + 0x1290), si);
        if (ax == dg_r16((u16)(si + 0x263A))) {
            bx = dg_r16((u16)(si + 0x1C66));
            dg_w16((u16)(si + 0x1C64), bx);
            dg_w16((u16)(bx + 0x177A), si);
        } else {
            bx = dg_r16((u16)(bp + 0x214E));
            bp = (u16)(bp + 2);
            dg_w16((u16)(si + 0x1C64), bx);
            dg_w16((u16)(bx + 0x177A), si);
        }
        dx = (u16)(dx - 2);
        cx = (u16)(cx - 1);
        if (s16(cx) < 0) break;
    }
    dg_w16(0x0DA3, bp);
}
static u16 m10_sub1783(u16 bp)
{
    u16 cx, bx, ax, si, di;

    cx = dg_r16((u16)(bp + 0x1C64));
    bx = cx;
    ax = dg_r16((u16)(bx + 0x177A));
    if (ax == bp) {
        if (cx != dg_r16((u16)(bp + 0x1C66))) {
            ax = (u16)(dg_r16((u16)(bp + 0x2638)) + 1);
            dg_w16((u16)(bp + 0x2638), ax);
            if (ax == dg_r16((u16)(bp + 0x2636))) {
                bx = (u16)(dg_r16(0x0DA3) - 2);
                dg_w16(0x0DA3, bx);
                dg_w16((u16)(bx + 0x214E), cx);
                ax = dg_r16((u16)(bp + 0x1C62));
                dg_w16((u16)(bp + 0x1C64), ax);
            }
            return dg_r16((u16)(bp + 0x1290));
        }
        dg_w16((u16)(bx + 0x177A), (u16)(dg_r16((u16)(bx + 0x177A)) + 2));
    } else {
        dg_w16((u16)(bx + 0x177A), (u16)(dg_r16((u16)(bx + 0x177A)) + 2));
        bx = ax;
        si = dg_r16((u16)(bp + 0x0DA6));
        di = dg_r16((u16)(bx + 0x0DA6));
        dg_w16((u16)(bp + 0x0DA6), di);
        dg_w16((u16)(bx + 0x0DA6), si);
        if ((si & 0x8000) == 0) {
            dg_w16((u16)(si + 0x1290), ax);
            dg_w16((u16)(si + 0x128E), ax);
        } else {
            si = (u16)(~si);
            dg_w16((u16)(si + 0x2B22), ax);
        }
        if ((di & 0x8000) == 0) {
            dg_w16((u16)(di + 0x1290), bp);
            dg_w16((u16)(di + 0x128E), bp);
        } else {
            di = (u16)(~di);
            dg_w16((u16)(di + 0x2B22), bp);
        }
        bp = ax;
    }

    ax = (u16)(dg_r16((u16)(bp + 0x2638)) + 1);
    dg_w16((u16)(bp + 0x2638), ax);
    if (ax != dg_r16((u16)(bp + 0x2636))) {
        bx = (u16)(dg_r16(0x0DA3) + 2);
        dg_w16(0x0DA3, bx);
        bx = (u16)(bx - 2);
        si = dg_r16((u16)(bx + 0x214E));
        dg_w16((u16)(bp + 0x1C64), si);
        dg_w16((u16)(si + 0x177A), bp);
    } else {
        ax = dg_r16((u16)(bp + 0x1C62));
        dg_w16((u16)(bp + 0x1C64), ax);
    }
    return dg_r16((u16)(bp + 0x1290));
}
static void m10_sub1839(void)
{
    u16 cx, di, si, dx, ax, bx, bp;

    cx = 0;
    di = 0;
    for (;;) {
        si = cx;
        dx = dg_r16((u16)(si + 0x0DA6));
        if (s16(dx) < 0) {
            ax = (u16)(dg_r16((u16)(si + 0x2638)) + 1);
            ax = (u16)(ax >> 1);
            dg_w16((u16)(di + 0x2638), ax);
            dg_w16((u16)(di + 0x0DA6), dx);
            di = (u16)(di + 2);
        }
        bx = dg_r16((u16)(si + 0x1C64));
        bp = bx;
        if (dg_r16((u16)(bx + 0x177A)) == cx) {
            dg_w16(0x0DA3, (u16)(dg_r16(0x0DA3) - 2));
            bx = dg_r16(0x0DA3);
            dg_w16((u16)(bx + 0x214E), bp);
        }
        cx = (u16)(cx + 2);
        if (cx >= 0x4E6) break;
    }

    di = (u16)(di - 2);
    cx = 0x4E4;
    dx = 0x4E2;
    while (s16(cx) >= 0) {
        if (s16(cx) >= s16(dx)) {
            while (s16(cx) >= s16(dx)) {
                si = cx;
                ax = dg_r16((u16)(di + 0x2638));
                dg_w16((u16)(si + 0x2638), ax);
                ax = dg_r16((u16)(di + 0x0DA6));
                dg_w16((u16)(si + 0x0DA6), ax);
                cx = (u16)(cx - 2);
                di = (u16)(di - 2);
            }
        }
        si = dx;
        bx = dg_r16((u16)(si + 0x2638));
        si = (u16)(si + 2);
        bx = (u16)(bx + dg_r16((u16)(si + 0x2638)));
        bp = bx;
        bx = 0;
        while (bp < dg_r16((u16)(bx + 0x2638))) {
            bx = (u16)(bx + 2);
        }
        while (s16(di) >= s16(bx)) {
            si = cx;
            ax = dg_r16((u16)(di + 0x2638));
            dg_w16((u16)(si + 0x2638), ax);
            ax = dg_r16((u16)(di + 0x0DA6));
            dg_w16((u16)(si + 0x0DA6), ax);
            cx = (u16)(cx - 2);
            di = (u16)(di - 2);
        }
        si = cx;
        dg_w16((u16)(si + 0x2638), bp);
        dx = (u16)(dx + 2);
        dg_w16((u16)(si + 0x0DA6), dx);
        dx = (u16)(dx - 6);
        cx = (u16)(cx - 2);
    }

    ax = 0;
    cx = 0;
    for (;;) {
        si = cx;
        bx = dg_r16((u16)(si + 0x0DA6));
        if (s16(bx) < 0) {
            bx = (u16)(~bx);
            dg_w16((u16)(bx + 0x2B22), cx);
        } else {
            dg_w16((u16)(bx + 0x1290), cx);
            bx = (u16)(bx - 2);
            dg_w16((u16)(bx + 0x1290), cx);
        }
        dx = dg_r16((u16)(si + 0x2638));
        if (dx != ax) {
            bx = dg_r16(0x0DA3);
            dg_w16(0x0DA3, (u16)(bx + 2));
            bx = dg_r16((u16)(bx + 0x214E));
            dg_w16((u16)(si + 0x1C64), bx);
            bp = bx;
            dg_w16((u16)(bx + 0x177A), cx);
            ax = dx;
        } else {
            dg_w16((u16)(si + 0x1C64), bp);
        }
        cx = (u16)(cx + 2);
        if (!(s16(cx) < 0x4E6)) break;
    }
}
static void m10_sub175E(u16 bx)
{
    u16 bp;
    if (dg_r16(0x2638) == 0x8000) m10_sub1839();
    dg_w16(0x2638, (u16)(dg_r16(0x2638) + 1));
    bp = dg_r16((u16)(bx + 0x2B22));
    while (bp != 0) bp = m10_sub1783(bp);
}
typedef struct {
    u8 *data;
    u32 len;
    u32 cap;
    int err;
} ByteBuf;

static void bb_init(ByteBuf *b)
{
    b->data = NULL;
    b->len = 0;
    b->cap = 0;
    b->err = 0;
}

static void bb_free(ByteBuf *b)
{
    if (b->data != NULL) free(b->data);
    b->data = NULL;
    b->len = 0;
    b->cap = 0;
}

static int bb_reserve(ByteBuf *b, u32 extra)
{
    u32 need, newcap;
    u8 *p;
    if (b->err) return 0;
    need = b->len + extra;
    if (need < b->len) { b->err = 1; return 0; }
    if (need <= b->cap) return 1;
    newcap = b->cap ? b->cap : 256;
    while (newcap < need) {
        if (newcap > 0x7FFFFFFFu / 2) { newcap = need; break; }
        newcap *= 2;
    }
    p = (u8 *)realloc(b->data, (size_t)newcap);
    if (p == NULL) { b->err = 1; return 0; }
    b->data = p;
    b->cap = newcap;
    return 1;
}

static void bb_putc(ByteBuf *b, int c)
{
    if (!bb_reserve(b, 1)) return;
    b->data[b->len++] = (u8)c;
}

static u16 crc16_mem(const u8 *data, u32 len)
{
    u16 c = 0;
    u32 i;
    init_crc_table();
    for (i = 0; i < len; i++) {
        c = (u16)((c >> 8) ^ crc_table[(c ^ (u16)data[i]) & 0xFF]);
    }
    return c;
}

static void rle_encode_buf(const u8 *in, u32 len, ByteBuf *out)
{
    u32 i = 0;
    while (i < len) {
        u8 ch = in[i];
        u32 run = 1;
        while (i + run < len && in[i + run] == ch && run < 255) run++;
        if (ch == 0x90) {
            bb_putc(out, 0x90);
            bb_putc(out, 0x00);
            if (run > 1) {
                bb_putc(out, 0x90);
                bb_putc(out, (int)run);
            }
        } else {
            bb_putc(out, ch);
            if (run > 1) {
                bb_putc(out, 0x90);
                bb_putc(out, (int)run);
            }
        }
        i += run;
    }
}

typedef struct {
    ByteBuf *out;
    u32 bitbuf;
    int bitcnt;
} LsbWriter;

static void lsb_w_init(LsbWriter *w, ByteBuf *out)
{
    w->out = out;
    w->bitbuf = 0;
    w->bitcnt = 0;
}

static void lsb_w_put(LsbWriter *w, u32 val, int n)
{
    int i;
    for (i = 0; i < n; i++) {
        w->bitbuf |= ((val >> i) & 1u) << w->bitcnt;
        w->bitcnt++;
        if (w->bitcnt == 8) {
            bb_putc(w->out, (int)(w->bitbuf & 0xFF));
            w->bitbuf = 0;
            w->bitcnt = 0;
        }
    }
}

static void lsb_w_finish(LsbWriter *w)
{
    if (w->bitcnt > 0) {
        bb_putc(w->out, (int)(w->bitbuf & 0xFF));
        w->bitbuf = 0;
        w->bitcnt = 0;
    }
}

/* Encoder for the literal-only subset of the method 8/9 LZW stream. */
static int lzw_encode_literals(const u8 *in, u32 len, int method,
                               int maxbits, ByteBuf *out)
{
    LsbWriter w;
    int width, phase, max_codes, next_code;
    u32 limit, i;

    max_codes = 1 << maxbits;
    if (method == 8) bb_putc(out, maxbits);
    lsb_w_init(&w, out);
    width = 9;
    phase = 0;
    next_code = 0x101;
    limit = (width == maxbits) ? (1u << width) : ((1u << width) - 1u);

    for (i = 0; i < len; i++) {
        if (next_code > (int)limit) {
            if (phase < 8) lsb_w_put(&w, 0, (8 - phase) * width);
            width++;
            phase = 0;
            if (width > maxbits) { bb_free(out); return 0; }
            limit = (width == maxbits) ? (1u << width)
                                       : ((1u << width) - 1u);
        } else {
            if (phase >= 8) phase = 0;
        }
        lsb_w_put(&w, (u32)in[i], width);
        phase++;
        if (i >= 1 && next_code < max_codes) next_code++;
    }
    lsb_w_finish(&w);
    return !out->err;
}

/*
 * Tiny method-4 encoder: a two-record Huffman tree with leaves 'A' (bit 0),
 * 'B' (bits 1,0) and end-of-stream 0x100 (bits 1,1).
 */
static int method4_encode_ab(const u8 *in, u32 len, ByteBuf *out)
{
    LsbWriter w;
    u32 i;

    bb_putc(out, 2); bb_putc(out, 0);             /* n = 2 records */
    bb_putc(out, 0xBE); bb_putc(out, 0xFF);       /* ~'A' = 0xFFBE */
    bb_putc(out, 0x01); bb_putc(out, 0x00);       /* child record 1 */
    bb_putc(out, 0xBD); bb_putc(out, 0xFF);       /* ~'B' = 0xFFBD */
    bb_putc(out, 0xFF); bb_putc(out, 0xFE);       /* ~0x100 = 0xFEFF */

    lsb_w_init(&w, out);
    for (i = 0; i < len; i++) {
        if (in[i] == 'A') {
            lsb_w_put(&w, 0u, 1);
        } else if (in[i] == 'B') {
            lsb_w_put(&w, 1u, 2);
        } else {
            return 0;
        }
    }
    lsb_w_put(&w, 3u, 2); /* end-of-stream symbol 0x100 */
    lsb_w_finish(&w);
    return !out->err;
}

typedef struct {
    ByteBuf *out;
    unsigned cur;
    int nbits;
} MsbWriter;

static void msb_w_init(MsbWriter *w, ByteBuf *out)
{
    w->out = out;
    w->cur = 0;
    w->nbits = 0;
}

static void msb_w_putbit(MsbWriter *w, int bit)
{
    w->cur = (w->cur << 1) | (unsigned)(bit & 1);
    w->nbits++;
    if (w->nbits == 8) {
        bb_putc(w->out, (int)(w->cur & 0xFF));
        w->cur = 0;
        w->nbits = 0;
    }
}

static void msb_w_finish(MsbWriter *w)
{
    if (w->nbits > 0) {
        w->cur <<= (8 - w->nbits);
        bb_putc(w->out, (int)(w->cur & 0xFF));
        w->cur = 0;
        w->nbits = 0;
    }
}

/* Encode one adaptive-Huffman symbol from the current method-10 tree. */
static void m10_encode_symbol(MsbWriter *w, u16 sym)
{
    u16 bits[1024];
    u16 leaf, o, po, ar;
    int nb = 0, i;

    leaf = dg_r16((u16)(0x2B22 + 2 * (u16)sym));
    o = leaf;
    for (;;) {
        po = dg_r16((u16)(o + 0x1290));
        ar = dg_r16((u16)(po + 0x0DA6));
        if (nb < (int)(sizeof(bits) / sizeof(bits[0]))) {
            bits[nb++] = (o == ar) ? 0 : 1;
        }
        if (po == 0) break;
        o = po;
    }
    for (i = nb - 1; i >= 0; i--) msb_w_putbit(w, bits[i]);
    m10_sub175E((u16)(sym << 1));
}

/* Literal-only method-10 encoder (no matches, followed by EOF symbol 256). */
static int method10_encode_literals(const u8 *in, u32 len, ByteBuf *out)
{
    MsbWriter w;
    u32 i;

    memset(dg, 0, sizeof(dg));
    dg[0x0D8D] = 1;
    dg[0x0D8E] = 4;
    dg[0x0D8F] = 0x0C;
    dg[0x0D90] = 0x18;
    dg[0x0D91] = 0x30;
    huf1_init();
    m10_huf2_init();

    msb_w_init(&w, out);
    for (i = 0; i < len; i++) {
        m10_encode_symbol(&w, (u16)in[i]);
    }
    m10_encode_symbol(&w, 0x0100);
    msb_w_finish(&w);
    return !out->err;
}

/* Literal-only method-10 crushed encoder (LSB-first, adaptive dictionary
 * state maintained so the final EOF token uses the current bit width). */
static int method10c_encode_literals(const u8 *in, u32 len, ByteBuf *out)
{
    LsbWriter w;
    u32 i;
    u32 shift = 1;
    u32 limit = 2;
    u32 node_count = 0;
    int have_prev = 0;

    lsb_w_init(&w, out);
    for (i = 0; i < len; i++) {
        u8 b = in[i];
        /* flag remains 1 for a literal-only stream: selector 0 + 8 bits */
        lsb_w_put(&w, 0u, 1);
        lsb_w_put(&w, (u32)b, 8);
        if (have_prev) {
            node_count++;
            if (node_count >= limit) {
                shift++;
                limit = 1u << shift;
            }
        }
        have_prev = 1;
    }
    /* EOF token: selector 1 followed by 'shift' zero bits */
    lsb_w_put(&w, 1u, 1);
    lsb_w_put(&w, 0u, (int)shift);
    lsb_w_finish(&w);
    return !out->err;
}

/* Method-11 (distilled) literal-only encoder using a balanced 257-leaf
 * Huffman tree (symbols 0..255 plus EOF symbol 256). */
#define M11T_LEAVES 257
#define M11T_NODES 513
#define M11T_COUNT 512

static int m11t_left[M11T_NODES];
static int m11t_right[M11T_NODES];
static int m11t_pair[M11T_NODES];
static int m11t_sym[M11T_NODES];
static int m11t_next;
static u8 m11t_len[M11T_LEAVES];
static u16 m11t_bits[M11T_LEAVES];

static int m11t_build(int lo, int hi)
{
    int id = m11t_next++;
    if (hi - lo == 1) {
        m11t_left[id] = -1;
        m11t_right[id] = -1;
        m11t_sym[id] = lo;
        m11t_pair[id] = -1;
    } else {
        int mid = lo + (hi - lo) / 2;
        m11t_sym[id] = -1;
        m11t_left[id] = m11t_build(lo, mid);
        m11t_right[id] = m11t_build(mid, hi);
    }
    return id;
}

static void m11t_codes(int node, u32 code, int len)
{
    if (m11t_sym[node] >= 0) {
        m11t_len[m11t_sym[node]] = (u8)len;
        m11t_bits[m11t_sym[node]] = (u16)code;
        return;
    }
    m11t_codes(m11t_left[node], code, len + 1);
    m11t_codes(m11t_right[node], code | (1u << len), len + 1);
}

static int method11_encode_literals(const u8 *in, u32 len, ByteBuf *out)
{
    LsbWriter w;
    static u16 raw_table[M11T_COUNT];
    int i;
    int internal_used;
    u32 j;

    m11t_next = 0;
    (void)m11t_build(0, M11T_LEAVES);
    if (m11t_next != M11T_NODES) return 0;

    m11t_pair[0] = M11T_COUNT - 2;
    internal_used = 0;
    for (i = 1; i < m11t_next; i++) {
        if (m11t_sym[i] < 0) {
            m11t_pair[i] = internal_used;
            internal_used += 2;
        }
    }
    if (internal_used != M11T_COUNT - 2) return 0;

    for (i = 0; i < M11T_COUNT; i++) raw_table[i] = 0;
    for (i = 0; i < m11t_next; i++) {
        if (m11t_sym[i] < 0) {
            int pair = m11t_pair[i];
            int lc = m11t_left[i];
            int rc = m11t_right[i];
            raw_table[pair] = (m11t_sym[lc] >= 0)
                ? (u16)(M11T_COUNT + m11t_sym[lc])
                : (u16)m11t_pair[lc];
            raw_table[pair + 1] = (m11t_sym[rc] >= 0)
                ? (u16)(M11T_COUNT + m11t_sym[rc])
                : (u16)m11t_pair[rc];
        }
    }

    m11t_codes(0, 0, 0);
    bb_putc(out, M11T_COUNT & 0xFF);
    bb_putc(out, (M11T_COUNT >> 8) & 0xFF);
    bb_putc(out, 10);
    lsb_w_init(&w, out);
    for (i = 0; i < M11T_COUNT; i++) {
        lsb_w_put(&w, (u32)raw_table[i], 10);
    }
    for (j = 0; j < len; j++) {
        u32 sym = (u32)in[j];
        lsb_w_put(&w, (u32)m11t_bits[sym], (int)m11t_len[sym]);
    }
    lsb_w_put(&w, (u32)m11t_bits[256], (int)m11t_len[256]);
    lsb_w_finish(&w);
    return !out->err;
}

static int write_arc_entry(FILE *fp, int method, const char *name,
                           const u8 *orig, u32 origlen,
                           const u8 *comp, u32 complen)
{
    u8 hdr[29];
    size_t nl;

    memset(hdr, 0, sizeof(hdr));
    hdr[0] = 0x1A;
    hdr[1] = (u8)method;
    nl = strlen(name);
    if (nl > 13) nl = 13;
    memcpy(hdr + 2, name, nl);
    hdr[15] = (u8)(complen & 0xFF);
    hdr[16] = (u8)((complen >> 8) & 0xFF);
    hdr[17] = (u8)((complen >> 16) & 0xFF);
    hdr[18] = (u8)((complen >> 24) & 0xFF);
    hdr[19] = 0x30; hdr[20] = 0x16; /* date 0x1630 */
    hdr[21] = 0x80; hdr[22] = 0x99; /* time 0x9980 */
    {
        u16 crc = crc16_mem(orig, origlen);
        hdr[23] = (u8)(crc & 0xFF);
        hdr[24] = (u8)((crc >> 8) & 0xFF);
    }
    hdr[25] = (u8)(origlen & 0xFF);
    hdr[26] = (u8)((origlen >> 8) & 0xFF);
    hdr[27] = (u8)((origlen >> 16) & 0xFF);
    hdr[28] = (u8)((origlen >> 24) & 0xFF);

    if (fwrite(hdr, 1, sizeof(hdr), fp) != sizeof(hdr)) return 0;
    if (complen != 0 && fwrite(comp, 1, (size_t)complen, fp) != (size_t)complen)
        return 0;
    return 1;
}

/* Build deterministic sample data with both runs and literals. */
static u32 build_test_data(int kind, u8 *buf, u32 cap)
{
    u32 i, n = 0;
    if (kind == 2) {
        n = cap > 512 ? 512 : cap;
        for (i = 0; i < n; i++) buf[i] = (u8)((i * 37u + 11u) & 0xFF);
    } else if (kind == 3) {
        for (i = 0; i < 300 && n < cap; i++) buf[n++] = 'A';
        for (i = 0; i < 40 && n < cap; i++) buf[n++] = 0x90;
        for (i = 0; i < 256 && n < cap; i++) buf[n++] = (u8)i;
        for (i = 0; i < 100 && n < cap; i++) buf[n++] = 'Z';
        for (i = 0; i < 200 && n < cap; i++) buf[n++] = (u8)((i * 7u) & 0xFF);
    } else if (kind == 4) {
        n = cap > 600 ? 600 : cap;
        for (i = 0; i < n; i++) {
            buf[i] = ((i % 9) == 0 || (i % 17) == 0) ? (u8)'B' : (u8)'A';
        }
    } else if (kind == 8) {
        unsigned x = 0x12345678u;
        n = cap > 1400 ? 1400 : cap;
        for (i = 0; i < n; i++) {
            if ((i % 97) >= 80) {
                buf[i] = 0x5A; /* runs for RLE layer */
            } else if ((i % 131) >= 120) {
                buf[i] = 0x90;
            } else {
                x = x * 1103515245u + 12345u;
                buf[i] = (u8)((x >> 16) & 0xFF);
            }
        }
    } else if (kind == 9) {
        n = cap > 2400 ? 2400 : cap;
        for (i = 0; i < n; i++) buf[i] = (u8)((i * 13u + 7u) & 0xFF);
    } else if (kind == 11) { /* method 11 distilled */
        unsigned x = 0x0BADF00Du;
        n = cap > 2000 ? 2000 : cap;
        for (i = 0; i < n; i++) {
            if ((i % 61) >= 55) {
                buf[i] = (u8)'M';
            } else {
                x = x * 1103515245u + 12345u;
                buf[i] = (u8)((x >> 16) & 0xFF);
            }
        }
    } else if (kind == 12) { /* method 10 crushed */
        unsigned x = 0x5EED1234u;
        n = cap > 1100 ? 1100 : cap;
        for (i = 0; i < n; i++) {
            if ((i % 97) == 0) {
                buf[i] = 0x90;
            } else if ((i % 47) >= 43) {
                buf[i] = (u8)'c';
            } else {
                x = x * 1103515245u + 12345u;
                buf[i] = (u8)((x >> 16) & 0xFF);
                if (buf[i] == 0x90) buf[i] = 0x91;
            }
        }
    } else { /* method 10 squashed */
        unsigned x = 0xC0FFEE11u;
        n = cap > 1100 ? 1100 : cap;
        for (i = 0; i < n; i++) {
            if ((i % 53) >= 45) buf[i] = (u8)('a' + (i / 53) % 26);
            else if ((i % 71) >= 66) buf[i] = 0x90;
            else {
                x = x * 1103515245u + 12345u;
                buf[i] = (u8)((x >> 16) & 0xFF);
            }
        }
    }
    return n;
}

static int write_archive_header_record(FILE *fp)
{
    static const u8 data[29] = {
        0x1D, 0x00, 0x01,
        'A','R','C',' ','7','.','1','2',' ','b','y',' ','S','E','A',
        ',',' ','I','n','c','.', 0, 0, 0, 0, 0
    };
    u8 hdr[29];
    memset(hdr, 0, sizeof(hdr));
    hdr[0] = 0x1A;
    hdr[1] = 0x14;
    hdr[15] = 29;
    hdr[19] = 0x9B; hdr[20] = 0x5D;
    hdr[21] = 0xCD; hdr[22] = 0x4E;
    hdr[23] = 0xF5; hdr[24] = 0x41;
    if (fwrite(hdr, 1, sizeof(hdr), fp) != sizeof(hdr)) return 0;
    if (fwrite(data, 1, sizeof(data), fp) != sizeof(data)) return 0;
    return 1;
}

/*
 * Public test helper: create a valid ARC archive exercising methods
 * 2, 3, 4, 8, 9, 10 (squashed and crushed) and 11.  Returns 1 on success,
 * 0 on failure.
 */
int create_test_archive(const char *path)
{
    FILE *fp;
    u8 *orig = NULL;
    ByteBuf mid, comp;
    int ok = 0;

    fp = fopen(path, "wb");
    if (fp == NULL) {
        printf("\r\nUnable to create test archive: %s\r\n", path);
        return 0;
    }
    bb_init(&mid);
    bb_init(&comp);
    orig = (u8 *)malloc(4096);
    if (orig == NULL) {
        printf("\r\nNot enough memory\r\n");
        goto done;
    }

    if (!write_archive_header_record(fp)) goto done;

    /* method 2: stored */
    {
        u32 n = build_test_data(2, orig, 4096);
        if (!write_arc_entry(fp, 2, "TEST2.BIN", orig, n, orig, n))
            goto done;
    }

    /* method 3: packed (RLE) */
    {
        u32 n = build_test_data(3, orig, 4096);
        bb_init(&comp);
        rle_encode_buf(orig, n, &comp);
        if (comp.err || !write_arc_entry(fp, 3, "TEST3.BIN", orig, n,
                                          comp.data, comp.len)) {
            bb_free(&comp);
            goto done;
        }
        bb_free(&comp);
    }

    /* method 4: squeezed (static Huffman tree) + RLE post-filter */
    {
        u32 n = build_test_data(4, orig, 4096);
        bb_init(&comp);
        if (!method4_encode_ab(orig, n, &comp) || comp.err ||
            !write_arc_entry(fp, 4, "TEST4.BIN", orig, n,
                             comp.data, comp.len)) {
            bb_free(&comp);
            goto done;
        }
        bb_free(&comp);
    }

    /* method 8: LZW + RLE post-filter */
    {
        u32 n = build_test_data(8, orig, 4096);
        bb_init(&mid); bb_init(&comp);
        rle_encode_buf(orig, n, &mid);
        if (mid.err ||
            !lzw_encode_literals(mid.data, mid.len, 8, 12, &comp) ||
            !write_arc_entry(fp, 8, "TEST8.BIN", orig, n,
                             comp.data, comp.len)) {
            bb_free(&mid); bb_free(&comp);
            goto done;
        }
        bb_free(&mid); bb_free(&comp);
    }

    /* method 9: LZW without post-filter */
    {
        u32 n = build_test_data(9, orig, 4096);
        bb_init(&comp);
        if (!lzw_encode_literals(orig, n, 9, 13, &comp) || comp.err ||
            !write_arc_entry(fp, 9, "TEST9.BIN", orig, n,
                             comp.data, comp.len)) {
            bb_free(&comp);
            goto done;
        }
        bb_free(&comp);
    }

    /* method 10: LZSS/adaptive-Huffman literal stream + RLE post-filter */
    {
        u32 n = build_test_data(10, orig, 4096);
        bb_init(&mid); bb_init(&comp);
        rle_encode_buf(orig, n, &mid);
        if (mid.err ||
            !method10_encode_literals(mid.data, mid.len, &comp) ||
            comp.err ||
            !write_arc_entry(fp, 10, "TEST10.BIN", orig, n,
                             comp.data, comp.len)) {
            bb_free(&mid); bb_free(&comp);
            goto done;
        }
        bb_free(&mid); bb_free(&comp);
    }

    /* method 10 (NoGate PAK crushed): RLE prefilter + literal stream */
    {
        u32 n = build_test_data(12, orig, 4096);
        bb_init(&mid); bb_init(&comp);
        rle_encode_buf(orig, n, &mid);
        if (mid.err ||
            !method10c_encode_literals(mid.data, mid.len, &comp) ||
            comp.err ||
            !write_arc_entry(fp, 10, "TEST10C.BIN", orig, n,
                             comp.data, comp.len)) {
            bb_free(&mid); bb_free(&comp);
            goto done;
        }
        bb_free(&mid); bb_free(&comp);
    }

    /* method 11 (NoGate PAK distilled): literal-only Huffman stream */
    {
        u32 n = build_test_data(11, orig, 4096);
        bb_init(&comp);
        if (!method11_encode_literals(orig, n, &comp) || comp.err ||
            !write_arc_entry(fp, 11, "TEST11.BIN", orig, n,
                             comp.data, comp.len)) {
            bb_free(&comp);
            goto done;
        }
        bb_free(&comp);
    }

    if (fputc(0x1A, fp) == EOF || fputc(0x00, fp) == EOF) goto done;
    ok = 1;

done:
    if (orig != NULL) free(orig);
    bb_free(&mid);
    bb_free(&comp);
    if (fclose(fp) != 0) ok = 0;
    if (ok) {
        printf("Created test archive: %s\r\n", path);
        printf("  TEST2.BIN   method 2  (stored)\r\n");
        printf("  TEST3.BIN   method 3  (packed)\r\n");
        printf("  TEST4.BIN   method 4  (squeezed + packed)\r\n");
        printf("  TEST8.BIN   method 8  (crunched + packed)\r\n");
        printf("  TEST9.BIN   method 9  (crunched)\r\n");
        printf("  TEST10.BIN  method 10 (squashed + packed)\r\n");
        printf("  TEST10C.BIN method 10 (crushed + packed)\r\n");
        printf("  TEST11.BIN  method 11 (distilled)\r\n");
    } else {
        printf("\r\nFailed to create test archive: %s\r\n", path);
    }
    return ok;
}

int main(int argc, char *argv[])
{
    const char *out = (argc > 1) ? argv[1] : "xarc_test.arc";
    return create_test_archive(out) ? 0 : 1;
}
