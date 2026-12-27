/*
 * gen_test_arc.c - standalone test archive generator for the XARC C89
 * reconstruction.
 *
 * With no input files (or a single output filename) it builds the
 * deterministic test archive containing methods 2, 3, 4, 8, 9, 10 (squashed
 * and crushed) and 11 (distilled).  With input files/directories it creates
 * a general ARC/PAK archive with selectable compression methods.
 *
 * Usage: gen_test_arc [options] [output.arc [input ...]]
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <time.h>
#include <sys/stat.h>

#if defined(_WIN32) || defined(_MSC_VER)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

#if !defined(_WIN32) && !defined(_MSC_VER)
#include <dirent.h>
#include <unistd.h>
#endif

#if defined(_MSC_VER)
#define STAT_STRUCT struct _stat
#define STAT_FUNC _stat
#else
#define STAT_STRUCT struct stat
#define STAT_FUNC stat
#endif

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

static int bb_append(ByteBuf *b, const u8 *data, u32 len)
{
    if (!bb_reserve(b, len)) return 0;
    if (len != 0) memcpy(b->data + b->len, data, (size_t)len);
    b->len += len;
    return 1;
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

/* RLE prefilter variant for PAK crushed streams: the PAK 0x90 filter does
 * not update its previous-byte state after a literal 90 00 pair, so runs of
 * 0x90 must be emitted as repeated literal pairs rather than 90 N. */
static void rle_encode_buf_pak(const u8 *in, u32 len, ByteBuf *out)
{
    u32 i = 0;
    while (i < len) {
        u8 ch = in[i];
        u32 run = 1;
        while (i + run < len && in[i + run] == ch && run < 255) run++;
        if (ch == 0x90) {
            u32 k;
            for (k = 0; k < run; k++) {
                bb_putc(out, 0x90);
                bb_putc(out, 0x00);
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

/* General method-4 squeezed encoder: RLE prefilter + static Huffman tree. */
static int method4_encode_static(const u8 *in, u32 len, ByteBuf *out)
{
    ByteBuf mid;
    LsbWriter w;
    static u32 freq[257];
    static u32 hfreq[513];
    static int hleft[513];
    static int hright[513];
    static int hparent[513];
    static int hsym[513];
    static int hrec[513];
    static int recnode[256];
    static int active[513];
    static int leafnode[257];
    int bits[257];
    int node_count, sym_count, active_count, rec_count;
    int root, i, ok;
    u32 sym;

    bb_init(&mid);
    rle_encode_buf(in, len, &mid);
    if (mid.err) {
        bb_free(&mid);
        return 0;
    }

    for (i = 0; i < 257; i++) {
        freq[i] = 0;
        leafnode[i] = -1;
    }
    for (i = 0; i < (int)mid.len; i++) freq[mid.data[i]]++;
    freq[256] = 1; /* end-of-stream marker */

    node_count = 0;
    sym_count = 0;
    for (i = 0; i < 257; i++) {
        if (freq[i] != 0) {
            int nd = node_count++;
            hfreq[nd] = freq[i];
            hleft[nd] = -1;
            hright[nd] = -1;
            hparent[nd] = -1;
            hsym[nd] = i;
            active[nd] = 1;
            leafnode[i] = nd;
            sym_count++;
        }
    }

    if (sym_count == 1) {
        /* Empty prefiltered stream: one record with two EOF leaves. */
        u16 v = (u16)(~0x100u);
        bb_putc(out, 1);
        bb_putc(out, 0);
        bb_putc(out, (int)(v & 0xFF));
        bb_putc(out, (int)((v >> 8) & 0xFF));
        bb_putc(out, (int)(v & 0xFF));
        bb_putc(out, (int)((v >> 8) & 0xFF));
        lsb_w_init(&w, out);
        lsb_w_put(&w, 0u, 1);
        lsb_w_finish(&w);
        bb_free(&mid);
        return !out->err;
    }

    active_count = sym_count;
    while (active_count > 1) {
        int a = -1;
        int b = -1;
        int nd;
        for (i = 0; i < node_count; i++) {
            if (!active[i]) continue;
            if (a < 0 || hfreq[i] < hfreq[a]) {
                if (a >= 0) b = a;
                a = i;
            } else if (b < 0 || hfreq[i] < hfreq[b]) {
                b = i;
            }
        }
        nd = node_count++;
        hfreq[nd] = hfreq[a] + hfreq[b];
        hleft[nd] = a;
        hright[nd] = b;
        hparent[nd] = -1;
        hsym[nd] = -1;
        hparent[a] = nd;
        hparent[b] = nd;
        active[a] = 0;
        active[b] = 0;
        active[nd] = 1;
        active_count--;
    }
    root = node_count - 1;

    rec_count = 0;
    recnode[rec_count] = root;
    hrec[root] = 0;
    rec_count = 1;
    for (i = 0; i < rec_count; i++) {
        int nd = recnode[i];
        int lc = hleft[nd];
        int rc = hright[nd];
        if (lc >= 0 && hsym[lc] < 0) {
            if (rec_count >= 256) {
                bb_free(&mid);
                return 0;
            }
            hrec[lc] = rec_count;
            recnode[rec_count++] = lc;
        }
        if (rc >= 0 && hsym[rc] < 0) {
            if (rec_count >= 256) {
                bb_free(&mid);
                return 0;
            }
            hrec[rc] = rec_count;
            recnode[rec_count++] = rc;
        }
    }
    if (rec_count < 1 || rec_count > 0x100) {
        bb_free(&mid);
        return 0;
    }

    bb_putc(out, rec_count & 0xFF);
    bb_putc(out, (rec_count >> 8) & 0xFF);
    for (i = 0; i < rec_count; i++) {
        int nd = recnode[i];
        int lc = hleft[nd];
        int rc = hright[nd];
        u16 lv = (hsym[lc] >= 0) ? (u16)(~(u16)hsym[lc]) : (u16)hrec[lc];
        u16 rv = (hsym[rc] >= 0) ? (u16)(~(u16)hsym[rc]) : (u16)hrec[rc];
        bb_putc(out, (int)(lv & 0xFF));
        bb_putc(out, (int)((lv >> 8) & 0xFF));
        bb_putc(out, (int)(rv & 0xFF));
        bb_putc(out, (int)((rv >> 8) & 0xFF));
    }

    lsb_w_init(&w, out);
    for (i = 0; i < (int)mid.len + 1; i++) {
        int nd;
        int depth = 0;
        sym = (i < (int)mid.len) ? (u32)mid.data[i] : 256u;
        nd = leafnode[sym];
        if (nd < 0) {
            bb_free(&mid);
            return 0;
        }
        while (hparent[nd] >= 0) {
            int p = hparent[nd];
            bits[depth++] = (hright[p] == nd) ? 1 : 0;
            nd = p;
        }
        while (depth > 0) {
            depth--;
            lsb_w_put(&w, (u32)bits[depth], 1);
        }
    }
    lsb_w_finish(&w);
    bb_free(&mid);
    ok = !out->err;
    return ok;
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
            if (node_count < 0x1EFF) {
                node_count++;
                if (node_count >= limit) {
                    shift++;
                    limit = 1u << shift;
                }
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

static int write_arc_entry_dt(FILE *fp, int method, const char *name,
                              const u8 *orig, u32 origlen,
                              const u8 *comp, u32 complen,
                              u16 dosdate, u16 dostime)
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
    hdr[19] = (u8)(dosdate & 0xFF);
    hdr[20] = (u8)((dosdate >> 8) & 0xFF);
    hdr[21] = (u8)(dostime & 0xFF);
    hdr[22] = (u8)((dostime >> 8) & 0xFF);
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

static int write_arc_entry(FILE *fp, int method, const char *name,
                           const u8 *orig, u32 origlen,
                           const u8 *comp, u32 complen)
{
    return write_arc_entry_dt(fp, method, name, orig, origlen, comp, complen,
                              0x1630, 0x9980);
}

static int write_archive_header_record(FILE *fp);

#define SEL_AUTO 0
#define SEL_M10C 110

#define CREATOR_PATH_MAX 2048

#if defined(_WIN32) || defined(_MSC_VER)
#define CREATOR_FS_SEP '\\'
#else
#define CREATOR_FS_SEP '/'
#endif

static int creator_strieq(const char *a, const char *b)
{
    while (*a && *b) {
        if (toupper((unsigned char)*a) != toupper((unsigned char)*b)) return 0;
        a++;
        b++;
    }
    return (*a == '\0' && *b == '\0');
}

static int creator_parse_method(const char *s, int *sel)
{
    if (creator_strieq(s, "2")) { *sel = 2; return 1; }
    if (creator_strieq(s, "3")) { *sel = 3; return 1; }
    if (creator_strieq(s, "4")) { *sel = 4; return 1; }
    if (creator_strieq(s, "8")) { *sel = 8; return 1; }
    if (creator_strieq(s, "9")) { *sel = 9; return 1; }
    if (creator_strieq(s, "10") || creator_strieq(s, "squashed")) {
        *sel = 10;
        return 1;
    }
    if (creator_strieq(s, "10c") || creator_strieq(s, "c") ||
        creator_strieq(s, "crushed")) {
        *sel = SEL_M10C;
        return 1;
    }
    if (creator_strieq(s, "11") || creator_strieq(s, "distilled")) {
        *sel = 11;
        return 1;
    }
    return 0;
}

static void creator_usage(void)
{
    printf("ARC/PAK archive creator and deterministic test archive generator\r\n");
    printf("Usage:\r\n");
    printf("  gen_test_arc [output.arc]\r\n");
    printf("      Create a deterministic test archive (default: xarc_test.arc).\r\n");
    printf("  gen_test_arc [options] <archive> <input> [<input> ...]\r\n");
    printf("      Create an archive from files and/or directories.\r\n");
    printf("Options (use '-' or '/' as prefix):\r\n");
    printf("  -m2 -m3 -m4 -m8 -m9 -m10 -m10c -m11\r\n");
    printf("      Compression method (-m10 squashed, -m10c PAK crushed);\r\n");
    printf("      default is automatic selection.\r\n");
    printf("  -p, --path       Preserve relative directories for file inputs\r\n");
    printf("  -n, --no-header  Omit the 0x14 archive header record\r\n");
    printf("  -o, --overwrite  Overwrite an existing archive\r\n");
    printf("  -q, --quiet      Suppress per-file messages\r\n");
    printf("  -h, --help       Show this help\r\n");
}

static int creator_path_is_absolute(const char *p)
{
    if (p[0] == '/' || p[0] == '\\') return 1;
    if (isalpha((unsigned char)p[0]) && p[1] == ':') return 1;
    return 0;
}

static void creator_format_component(const char *s, size_t len, char out[14])
{
    size_t i;
    size_t o = 0;
    if (len <= 12) {
        for (i = 0; i < len && o < 13; i++) {
            out[o++] = (char)toupper((unsigned char)s[i]);
        }
    } else {
        size_t dot = len;
        size_t base;
        size_t ext;
        for (i = len; i > 0; i--) {
            if (s[i - 1] == '.') {
                dot = i - 1;
                break;
            }
        }
        if (dot < len) {
            base = dot;
            ext = len - dot - 1;
        } else {
            base = len;
            ext = 0;
        }
        if (base > 8) base = 8;
        for (i = 0; i < base && o < 12; i++) {
            out[o++] = (char)toupper((unsigned char)s[i]);
        }
        if (ext > 0) {
            if (ext > 3) ext = 3;
            if (o < 12) out[o++] = '.';
            for (i = 0; i < ext && o < 12; i++) {
                out[o++] = (char)toupper((unsigned char)s[dot + 1 + i]);
            }
        }
    }
    if (o == 0) out[o++] = '_';
    out[o] = '\0';
}

static int creator_append_component(char *out, size_t outsz, size_t *pos,
                                    const char *comp)
{
    size_t l = strlen(comp);
    if (*pos != 0) {
        if (*pos + 1 >= outsz) return 0;
        out[(*pos)++] = '/';
    }
    if (*pos + l >= outsz) return 0;
    memcpy(out + *pos, comp, l);
    *pos += l;
    out[*pos] = '\0';
    return 1;
}

static int creator_basename_component(const char *path, char out[14])
{
    size_t start = 0;
    size_t end = strlen(path);
    size_t b;
    size_t i;

    while (end > start && (path[end - 1] == '/' || path[end - 1] == '\\')) {
        end--;
    }
    if (end > start + 1 && isalpha((unsigned char)path[start]) &&
        path[start + 1] == ':') {
        start += 2;
    }
    b = start;
    for (i = start; i < end; i++) {
        if (path[i] == '/' || path[i] == '\\') b = i + 1;
    }
    if (b >= end) return 0;
    creator_format_component(path + b, end - b, out);
    return 1;
}

static int creator_build_arc_path(const char *input, int preserve,
                                  char *out, size_t outsz)
{
    size_t pos = 0;
    size_t i = 0;
    out[0] = '\0';

    if (!preserve || creator_path_is_absolute(input)) {
        char comp[14];
        if (!creator_basename_component(input, comp)) return 0;
        return creator_append_component(out, outsz, &pos, comp);
    }

    while (input[i]) {
        size_t start;
        size_t len;
        char comp[14];
        while (input[i] == '/' || input[i] == '\\') i++;
        if (!input[i]) break;
        start = i;
        while (input[i] && input[i] != '/' && input[i] != '\\') i++;
        len = i - start;
        if (len == 1 && input[start] == '.') continue;
        if (len == 2 && input[start] == '.' && input[start + 1] == '.') {
            return 0;
        }
        creator_format_component(input + start, len, comp);
        if (!creator_append_component(out, outsz, &pos, comp)) return 0;
    }
    return pos > 0;
}

static int creator_fs_join(char *out, size_t outsz, const char *dir,
                           const char *name)
{
    size_t dl = strlen(dir);
    size_t nl = strlen(name);
    size_t need = dl + 1 + nl + 1;
    if (need > outsz) return 0;
    memcpy(out, dir, dl);
    if (dl > 0 && dir[dl - 1] != '/' && dir[dl - 1] != '\\') {
        out[dl++] = CREATOR_FS_SEP;
    }
    memcpy(out + dl, name, nl + 1);
    return 1;
}

static int creator_arc_join(char *out, size_t outsz, const char *dir,
                            const char *name)
{
    size_t dl = strlen(dir);
    size_t nl = strlen(name);
    size_t need = dl + 1 + nl + 1;
    if (need > outsz) return 0;
    memcpy(out, dir, dl);
    if (dl > 0) out[dl++] = '/';
    memcpy(out + dl, name, nl + 1);
    return 1;
}

static int creator_path_is_directory(const char *path, int *exists)
{
#if defined(_WIN32) || defined(_MSC_VER)
    DWORD attr = GetFileAttributesA(path);
    if (attr == (DWORD)(-1)) {
        *exists = 0;
        return 0;
    }
    *exists = 1;
    return (attr & FILE_ATTRIBUTE_DIRECTORY) ? 1 : 0;
#else
    STAT_STRUCT st;
    if (STAT_FUNC(path, &st) != 0) {
        *exists = 0;
        return 0;
    }
    *exists = 1;
    return S_ISDIR(st.st_mode) ? 1 : 0;
#endif
}

static void creator_get_timestamp(const char *path, u16 *dosdate, u16 *dostime)
{
    time_t t = time(NULL);
    STAT_STRUCT st;
    struct tm *lt;
    int year;

    if (STAT_FUNC(path, &st) == 0) t = st.st_mtime;
    lt = localtime(&t);
    if (lt == NULL) {
        *dosdate = (u16)((1 << 5) | 1);
        *dostime = 0;
        return;
    }
    year = lt->tm_year + 1900;
    if (year < 1980) year = 1980;
    if (year > 2107) year = 2107;
    *dosdate = (u16)(((year - 1980) << 9) |
                     ((lt->tm_mon + 1) << 5) | lt->tm_mday);
    *dostime = (u16)((lt->tm_hour << 11) |
                     (lt->tm_min << 5) | (lt->tm_sec / 2));
}

static int creator_read_file(const char *path, ByteBuf *out)
{
    FILE *fp;
    u8 tmp[8192];
    size_t n;

    bb_init(out);
    fp = fopen(path, "rb");
    if (fp == NULL) return 0;
    while ((n = fread(tmp, 1, sizeof(tmp), fp)) > 0) {
        if (!bb_append(out, tmp, (u32)n)) {
            fclose(fp);
            bb_free(out);
            return 0;
        }
    }
    if (ferror(fp)) {
        fclose(fp);
        bb_free(out);
        return 0;
    }
    fclose(fp);
    return 1;
}

static int creator_encode_one(const u8 *orig, u32 len, int sel,
                              ByteBuf *out, int *method)
{
    ByteBuf mid;
    int ok = 0;
    int meth = sel;

    bb_init(out);
    if (sel == 2) {
        if (bb_append(out, orig, len)) ok = !out->err;
        meth = 2;
    } else if (sel == 3) {
        rle_encode_buf(orig, len, out);
        ok = !out->err;
        meth = 3;
    } else if (sel == 4) {
        ok = method4_encode_static(orig, len, out);
        meth = 4;
    } else if (sel == 8) {
        bb_init(&mid);
        rle_encode_buf(orig, len, &mid);
        if (!mid.err && lzw_encode_literals(mid.data, mid.len, 8, 12, out)) {
            ok = !out->err;
        }
        meth = 8;
        bb_free(&mid);
    } else if (sel == 9) {
        ok = lzw_encode_literals(orig, len, 9, 13, out);
        meth = 9;
    } else if (sel == 10) {
        bb_init(&mid);
        rle_encode_buf(orig, len, &mid);
        if (!mid.err &&
            method10_encode_literals(mid.data, mid.len, out)) {
            ok = !out->err;
        }
        meth = 10;
        bb_free(&mid);
    } else if (sel == SEL_M10C) {
        bb_init(&mid);
        rle_encode_buf_pak(orig, len, &mid);
        if (!mid.err &&
            method10c_encode_literals(mid.data, mid.len, out)) {
            ok = !out->err;
        }
        meth = 10;
        bb_free(&mid);
    } else if (sel == 11) {
        ok = method11_encode_literals(orig, len, out);
        meth = 11;
    } else {
        return 0;
    }

    if (!ok || out->err) {
        bb_free(out);
        return 0;
    }
    *method = meth;
    return 1;
}

static int creator_encode_auto(const u8 *orig, u32 len, ByteBuf *out,
                               int *method)
{
    static const int candidates[4] = { 2, 3, 4, 10 };
    ByteBuf best;
    ByteBuf tmp;
    int have_best = 0;
    int best_method = 2;
    int i;

    bb_init(&best);
    for (i = 0; i < 4; i++) {
        int m = 0;
        bb_init(&tmp);
        if (creator_encode_one(orig, len, candidates[i], &tmp, &m)) {
            if (!have_best || tmp.len < best.len) {
                if (have_best) bb_free(&best);
                best = tmp;
                bb_init(&tmp);
                best_method = m;
                have_best = 1;
            } else {
                bb_free(&tmp);
            }
        }
    }
    if (!have_best) return 0;
    *out = best;
    *method = best_method;
    return 1;
}

static int creator_write_directory_entry(FILE *fp, const char *name,
                                         u16 dosdate, u16 dostime)
{
    u8 hdr[29];
    size_t nl;

    memset(hdr, 0, sizeof(hdr));
    hdr[0] = 0x1A;
    hdr[1] = 0x1E;
    nl = strlen(name);
    if (nl > 13) nl = 13;
    memcpy(hdr + 2, name, nl);
    hdr[19] = (u8)(dosdate & 0xFF);
    hdr[20] = (u8)((dosdate >> 8) & 0xFF);
    hdr[21] = (u8)(dostime & 0xFF);
    hdr[22] = (u8)((dostime >> 8) & 0xFF);
    return fwrite(hdr, 1, sizeof(hdr), fp) == sizeof(hdr);
}

static int creator_write_dir_pop(FILE *fp)
{
    return fputc(0x1A, fp) != EOF && fputc(0x1F, fp) != EOF;
}

static int creator_emit_dirs(FILE *fp, const char *arc_path, int include_last,
                             u16 dosdate, u16 dostime, int *depth)
{
    size_t len = strlen(arc_path);
    size_t i = 0;
    int ncomp = 0;
    int emit_count;
    int done = 0;

    if (len == 0) return 1;
    ncomp = 1;
    for (i = 0; i < len; i++) {
        if (arc_path[i] == '/') ncomp++;
    }
    emit_count = include_last ? ncomp : (ncomp - 1);
    i = 0;
    while (arc_path[i] && done < emit_count) {
        size_t start = i;
        size_t clen;
        char name[14];
        while (arc_path[i] && arc_path[i] != '/') i++;
        clen = i - start;
        if (clen > 0 && clen < 13) {
            memcpy(name, arc_path + start, clen);
            name[clen] = '\0';
            if (!creator_write_directory_entry(fp, name, dosdate, dostime)) {
                return 0;
            }
            (*depth)++;
            done++;
        }
        if (arc_path[i] == '/') i++;
    }
    return done == emit_count;
}

static int creator_process_file_entry(FILE *fp, const char *fs_path,
                                      const char *member_name,
                                      const char *display_name, int sel,
                                      int quiet, int *count)
{
    ByteBuf orig;
    ByteBuf comp;
    u16 dosdate;
    u16 dostime;
    int method;
    int ok;

    if (!creator_read_file(fs_path, &orig)) {
        printf("\r\nUnable to read input file: %s\r\n", fs_path);
        return 0;
    }
    if (sel == SEL_AUTO) {
        ok = creator_encode_auto(orig.data, orig.len, &comp, &method);
    } else {
        ok = creator_encode_one(orig.data, orig.len, sel, &comp, &method);
    }
    if (!ok) {
        printf("\r\nUnable to encode input file: %s\r\n", fs_path);
        bb_free(&orig);
        return 0;
    }
    creator_get_timestamp(fs_path, &dosdate, &dostime);
    if (!write_arc_entry_dt(fp, method, member_name, orig.data, orig.len,
                            comp.data, comp.len, dosdate, dostime)) {
        bb_free(&orig);
        bb_free(&comp);
        return 0;
    }
    if (!quiet) {
        printf("  %-13s method %2d  %8lu -> %8lu bytes\r\n",
               display_name, method,
               (unsigned long)orig.len, (unsigned long)comp.len);
    }
    (*count)++;
    bb_free(&orig);
    bb_free(&comp);
    return 1;
}

static int creator_recurse_dir(FILE *fp, const char *fs_dir,
                               const char *arc_dir, int sel, int quiet,
                               int *count)
{
#if defined(_WIN32) || defined(_MSC_VER)
    char pattern[CREATOR_PATH_MAX];
    char child_fs[CREATOR_PATH_MAX];
    char display[CREATOR_PATH_MAX];
    char comp[14];
    WIN32_FIND_DATAA fd;
    HANDLE h;
    int ok = 1;

    if (!creator_fs_join(pattern, sizeof(pattern), fs_dir, "*")) return 0;
    h = FindFirstFileA(pattern, &fd);
    if (h == INVALID_HANDLE_VALUE) return 0;
    do {
        if (strcmp(fd.cFileName, ".") == 0 ||
            strcmp(fd.cFileName, "..") == 0) {
            continue;
        }
        creator_format_component(fd.cFileName, strlen(fd.cFileName), comp);
        if (!creator_fs_join(child_fs, sizeof(child_fs), fs_dir,
                             fd.cFileName)) {
            ok = 0;
            break;
        }
        if (!creator_arc_join(display, sizeof(display), arc_dir, comp)) {
            ok = 0;
            break;
        }
        if (fd.dwFileAttributes & FILE_ATTRIBUTE_DIRECTORY) {
            u16 dd;
            u16 dt;
            creator_get_timestamp(child_fs, &dd, &dt);
            if (!creator_write_directory_entry(fp, comp, dd, dt)) {
                ok = 0;
                break;
            }
            if (!creator_recurse_dir(fp, child_fs, display, sel, quiet,
                                     count)) {
                ok = 0;
                break;
            }
            if (!creator_write_dir_pop(fp)) {
                ok = 0;
                break;
            }
        } else {
            if (!creator_process_file_entry(fp, child_fs, comp, display,
                                            sel, quiet, count)) {
                ok = 0;
                break;
            }
        }
    } while (FindNextFileA(h, &fd));
    FindClose(h);
    return ok;
#else
    char child_fs[CREATOR_PATH_MAX];
    char display[CREATOR_PATH_MAX];
    char comp[14];
    DIR *d;
    struct dirent *de;
    int ok = 1;

    d = opendir(fs_dir);
    if (d == NULL) return 0;
    while ((de = readdir(d)) != NULL) {
        STAT_STRUCT st;
        if (strcmp(de->d_name, ".") == 0 ||
            strcmp(de->d_name, "..") == 0) {
            continue;
        }
        if (!creator_fs_join(child_fs, sizeof(child_fs), fs_dir,
                             de->d_name)) {
            ok = 0;
            break;
        }
        if (STAT_FUNC(child_fs, &st) != 0) {
            ok = 0;
            break;
        }
        creator_format_component(de->d_name, strlen(de->d_name), comp);
        if (!creator_arc_join(display, sizeof(display), arc_dir, comp)) {
            ok = 0;
            break;
        }
        if (S_ISDIR(st.st_mode)) {
            u16 dd;
            u16 dt;
            creator_get_timestamp(child_fs, &dd, &dt);
            if (!creator_write_directory_entry(fp, comp, dd, dt)) {
                ok = 0;
                break;
            }
            if (!creator_recurse_dir(fp, child_fs, display, sel, quiet,
                                     count)) {
                ok = 0;
                break;
            }
            if (!creator_write_dir_pop(fp)) {
                ok = 0;
                break;
            }
        } else {
            if (!creator_process_file_entry(fp, child_fs, comp, display,
                                            sel, quiet, count)) {
                ok = 0;
                break;
            }
        }
    }
    closedir(d);
    return ok;
#endif
}

static int creator_process_directory_input(FILE *fp, const char *fs_dir,
                                           int preserve, int sel, int quiet,
                                           int *count)
{
    char arc_path[CREATOR_PATH_MAX];
    char root_comp[14];
    u16 dosdate;
    u16 dostime;
    int depth = 0;

    if (preserve) {
        if (!creator_build_arc_path(fs_dir, 1, arc_path, sizeof(arc_path))) {
            return 0;
        }
    } else {
        if (!creator_basename_component(fs_dir, root_comp)) return 0;
        strcpy(arc_path, root_comp);
    }
    creator_get_timestamp(fs_dir, &dosdate, &dostime);
    if (!creator_emit_dirs(fp, arc_path, 1, dosdate, dostime, &depth)) {
        return 0;
    }
    if (!creator_recurse_dir(fp, fs_dir, arc_path, sel, quiet, count)) {
        return 0;
    }
    while (depth > 0) {
        if (!creator_write_dir_pop(fp)) return 0;
        depth--;
    }
    return 1;
}

static int creator_process_single_input(FILE *fp, const char *fs_path,
                                        int preserve, int sel, int quiet,
                                        int *count)
{
    char arc_path[CREATOR_PATH_MAX];
    char *slash;
    int depth = 0;
    u16 dosdate;
    u16 dostime;

    if (!creator_build_arc_path(fs_path, preserve, arc_path,
                                sizeof(arc_path))) {
        printf("\r\nInvalid input path: %s\r\n", fs_path);
        return 0;
    }
    creator_get_timestamp(fs_path, &dosdate, &dostime);
    if (!creator_emit_dirs(fp, arc_path, 0, dosdate, dostime, &depth)) {
        return 0;
    }
    slash = strrchr(arc_path, '/');
    if (!creator_process_file_entry(fp, fs_path,
                                    slash ? slash + 1 : arc_path,
                                    arc_path, sel, quiet, count)) {
        return 0;
    }
    while (depth > 0) {
        if (!creator_write_dir_pop(fp)) return 0;
        depth--;
    }
    return 1;
}

static int creator_create_archive(const char *archive, char **inputs,
                                  int ninputs, int sel, int preserve,
                                  int header_flag, int overwrite, int quiet)
{
    FILE *fp;
    FILE *test;
    char *tmp;
    size_t alen;
    int ok = 1;
    int count = 0;
    int i;

    test = fopen(archive, "rb");
    if (test != NULL) {
        fclose(test);
        if (!overwrite) {
            printf("\r\nArchive already exists (use /o to overwrite): %s\r\n",
                   archive);
            return 0;
        }
    }

    alen = strlen(archive);
    tmp = (char *)malloc(alen + 5);
    if (tmp == NULL) {
        printf("\r\nNot enough memory\r\n");
        return 0;
    }
    memcpy(tmp, archive, alen);
    memcpy(tmp + alen, ".tmp", 5);
    remove(tmp);
    fp = fopen(tmp, "wb");
    if (fp == NULL) {
        printf("\r\nUnable to create archive: %s\r\n", archive);
        free(tmp);
        return 0;
    }

    if (header_flag && !write_archive_header_record(fp)) ok = 0;

    for (i = 0; i < ninputs && ok; i++) {
        int exists = 0;
        int isdir = creator_path_is_directory(inputs[i], &exists);
        if (!exists) {
            printf("\r\nInput not found: %s\r\n", inputs[i]);
            ok = 0;
            break;
        }
        if (isdir) {
            if (!creator_process_directory_input(fp, inputs[i], preserve,
                                                 sel, quiet, &count)) {
                ok = 0;
                break;
            }
        } else {
            if (!creator_process_single_input(fp, inputs[i], preserve, sel,
                                              quiet, &count)) {
                ok = 0;
                break;
            }
        }
    }

    if (ok) {
        if (fputc(0x1A, fp) == EOF || fputc(0x00, fp) == EOF) ok = 0;
    }
    if (fclose(fp) != 0) ok = 0;
    if (!ok) {
        remove(tmp);
        free(tmp);
        printf("\r\nFailed to create archive: %s\r\n", archive);
        return 0;
    }
    remove(archive);
    if (rename(tmp, archive) != 0) {
        remove(tmp);
        free(tmp);
        printf("\r\nUnable to finalize archive: %s\r\n", archive);
        return 0;
    }
    free(tmp);
    if (!quiet) {
        printf("Created archive: %s (%d file%s)\r\n",
               archive, count, (count == 1) ? "" : "s");
    }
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
        rle_encode_buf_pak(orig, n, &mid);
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
    const char *archive = NULL;
    char **inputs;
    int ninputs = 0;
    int sel = SEL_AUTO;
    int preserve = 0;
    int header_flag = 1;
    int overwrite = 0;
    int quiet = 0;
    int force_test = 0;
    int i;
    int ok;

    inputs = (char **)malloc(sizeof(char *) * (size_t)(argc > 0 ? argc : 1));
    if (inputs == NULL) {
        printf("\r\nNot enough memory\r\n");
        return 1;
    }

    for (i = 1; i < argc; i++) {
        char *a = argv[i];
        if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0 ||
            strcmp(a, "/h") == 0 || strcmp(a, "/?") == 0) {
            creator_usage();
            free(inputs);
            return 0;
        }
        if (strcmp(a, "--test") == 0 || strcmp(a, "-t") == 0 ||
            strcmp(a, "/t") == 0) {
            force_test = 1;
            continue;
        }
        if (strcmp(a, "-p") == 0 || strcmp(a, "--path") == 0 ||
            strcmp(a, "/p") == 0) {
            preserve = 1;
            continue;
        }
        if (strcmp(a, "-f") == 0 || strcmp(a, "--flat") == 0 ||
            strcmp(a, "/f") == 0) {
            preserve = 0;
            continue;
        }
        if (strcmp(a, "-n") == 0 || strcmp(a, "--no-header") == 0 ||
            strcmp(a, "/n") == 0) {
            header_flag = 0;
            continue;
        }
        if (strcmp(a, "-o") == 0 || strcmp(a, "--overwrite") == 0 ||
            strcmp(a, "/o") == 0) {
            overwrite = 1;
            continue;
        }
        if (strcmp(a, "-q") == 0 || strcmp(a, "--quiet") == 0 ||
            strcmp(a, "/q") == 0) {
            quiet = 1;
            continue;
        }
        if ((a[0] == '-' || a[0] == '/') &&
            (a[1] == 'm' || a[1] == 'M')) {
            int ms = 0;
            if (creator_parse_method(a + 2, &ms)) {
                sel = ms;
                continue;
            }
            if (a[0] == '-') {
                printf("Unknown method option: %s\r\n", a);
                free(inputs);
                return 1;
            }
        }
        if (a[0] == '-' && a[1] != '\0') {
            printf("Unknown option: %s\r\n", a);
            free(inputs);
            return 1;
        }
        if (archive == NULL) {
            archive = a;
        } else {
            inputs[ninputs++] = a;
        }
    }

    if (ninputs == 0) {
        if (archive == NULL) archive = "xarc_test.arc";
        ok = create_test_archive(archive);
        free(inputs);
        return ok ? 0 : 1;
    }
    if (force_test) {
        printf("\r\n--test cannot be combined with input files\r\n");
        free(inputs);
        return 1;
    }

    ok = creator_create_archive(archive, inputs, ninputs, sel, preserve,
                                header_flag, overwrite, quiet);
    free(inputs);
    return ok ? 0 : 1;
}
