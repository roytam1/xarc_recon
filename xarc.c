/*
 * xarc.c - portable C89 reconstruction of the XARC 7.12 ARC unpacker.
 *
 * Reconstructed from the IDA disassembly listings:
 *   XARC.EXE.lst      (OS/2 console version)
 *   XARC-DOS.EXE.lst  (DOS version)
 *
 * Supported compression methods:
 *   2  - stored (optionally garbled with a /g password)
 *   3  - packed (RLE escape 0x90)
 *   4  - squeezed (static Huffman tree with packed post-filter)
 *   8  - crunched LZW with packed post-filter
 *   9  - crunched LZW, non-packed
 *   10 - squashed (SEA XARC) or crushed (NoGate PAK), with packed filter
 *   11 - distilled (NoGate PAK: LZHUF-style static Huffman + LZSS)
 * Also understands archive header records (0x14, 0x15, 0x20), directory
 * markers (0x1E, 0x1F) and the end marker (0x00).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <time.h>

#if defined(_WIN32) || defined(_MSC_VER)
#include <direct.h>
#define MAKE_DIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MAKE_DIR(p) mkdir((p), 0777)
#endif

typedef unsigned char  u8;
typedef unsigned short u16;
typedef unsigned long  u32;

/* ------------------------------------------------------------------ */
/* Command line option state                                          */
/* ------------------------------------------------------------------ */

static int quiet_flag = 0;
static int overwrite_flag = 0;
static int test_flag = 0;
static char password_buf[128] = "";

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

/* ------------------------------------------------------------------ */
/* Output sink                                                        */
/* ------------------------------------------------------------------ */

#define OUTBUF_SIZE 40000

typedef struct {
    FILE *fp;
    u16 crc;
    u32 total;
    u32 outlen;
    u8 outbuf[OUTBUF_SIZE];
    int error;
} OutSink;

static void sink_init(OutSink *s, FILE *fp)
{
    s->fp = fp;
    s->crc = 0;
    s->total = 0;
    s->outlen = 0;
    s->error = 0;
}

static int sink_flush(OutSink *s)
{
    if (s->outlen != 0) {
        if (s->fp != NULL) {
            if (fwrite(s->outbuf, 1, (size_t)s->outlen, s->fp) != (size_t)s->outlen) {
                s->error = 1;
                return 0;
            }
        }
        s->outlen = 0;
    }
    return !s->error;
}

static void sink_putc(OutSink *s, int b)
{
    if (s->error) return;
    b &= 0xFF;
    s->crc = (u16)((s->crc >> 8) ^ crc_table[(s->crc ^ (u16)b) & 0xFF]);
    s->total++;
    s->outbuf[s->outlen++] = (u8)b;
    if (s->outlen >= OUTBUF_SIZE) sink_flush(s);
}

/* ------------------------------------------------------------------ */
/* ARC packed (RLE) post-filter, routine 119B                         */
/* ------------------------------------------------------------------ */

typedef struct {
    OutSink *sink;
    u8 prev;       /* byte_2684 */
    u16 pending;   /* word_2687 */
} RleFilter;

static void rle_init(RleFilter *r, OutSink *s)
{
    r->sink = s;
    r->prev = 0;
    r->pending = 0;
}

static void rle_putc(RleFilter *r, u16 b)
{
    b &= 0xFF;
    if (r->pending == 0) {
        if (b == 0x90) {
            r->pending = 1;
        } else {
            sink_putc(r->sink, (int)b);
            r->prev = (u8)b;
        }
    } else {
        r->pending = 0;
        if (b == 0) {
            r->prev = 0x90;
            sink_putc(r->sink, 0x90);
        } else {
            u16 cnt = (u16)(b - 1);
            while (cnt--) sink_putc(r->sink, (int)r->prev);
        }
    }
}

static void rle_feed(RleFilter *r, const u8 *p, u32 n)
{
    u32 i;
    for (i = 0; i < n; i++) rle_putc(r, p[i]);
}

/* ------------------------------------------------------------------ */
/* MSB-first bit reader for method 10                                 */
/* ------------------------------------------------------------------ */

typedef struct {
    const u8 *data;
    u32 len;
    u32 pos;
    u16 bitbuf;   /* word_26D8 */
    u16 bitcnt;   /* byte_26DA */
    int err;
} BitReader;

static void br_init(BitReader *b, const u8 *data, u32 len)
{
    b->data = data;
    b->len = len;
    b->pos = 0;
    b->bitbuf = 0;
    b->bitcnt = 0;
    b->err = 0;
}

static int br_fill(BitReader *b)
{
    u16 v;
    if (b->pos >= b->len) {
        b->err = 1;
        return 0;
    }
    v = (u16)b->data[b->pos++];
    b->bitbuf = (u16)(b->bitbuf | (u16)(v << (8 - b->bitcnt)));
    b->bitcnt = (u16)(b->bitcnt + 8);
    return 1;
}

static int br_getbit(BitReader *b)
{
    int bit;
    if (b->bitcnt == 0) {
        if (!br_fill(b)) return 0;
    }
    b->bitcnt--;
    bit = (b->bitbuf >> 15) & 1;
    b->bitbuf = (u16)(b->bitbuf << 1);
    return bit;
}

static u16 br_peek8(BitReader *b)
{
    if (b->bitcnt < 8) br_fill(b);
    return (u16)((b->bitbuf >> 8) & 0xFF);
}

static u16 br_consume(BitReader *b, int n)
{
    u16 v = 0;
    int i;
    for (i = 0; i < n; i++) {
        v = (u16)((v << 1) | (u16)br_getbit(b));
    }
    return v;
}

/* ------------------------------------------------------------------ */
/* Method 10 - Squashed                                               */
/* ------------------------------------------------------------------ */

#define DG_SIZE 0x3620
static u8 dg[DG_SIZE];
static u8 scratch[0x4000];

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

typedef struct {
    BitReader br;
    RleFilter *rle;
    u16 pos;      /* word_26B9 */
    int err;
} Method10;

static u16 m10_huf1_decode(Method10 *m)
{
    u16 p, si, extra;
    int l;
    p = br_peek8(&m->br);
    l = huf1_len[p];
    si = huf1_sym[p];
    br_consume(&m->br, l);
    while (si >= 0x40) {
        int bit;
        si = (u16)(si << 1);
        bit = br_getbit(&m->br);
        if (bit) si = dg_r16((u16)(si + 0x3098));
        else     si = dg_r16((u16)(si + 0x2E98));
    }
    extra = br_consume(&m->br, 6);
    return (u16)(((si << 6) + extra) & 0x0FFF);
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

static u16 m10_sub1950(Method10 *m)
{
    u16 bx;
    int bit;
    bx = dg_r16(0x0DA6);
    for (;;) {
        bit = br_getbit(&m->br);
        if (bit) bx = (u16)(bx - 2);
        bx = dg_r16((u16)(bx + 0x0DA6));
        if (!(s16(bx) > 0)) break;
    }
    bx = (u16)(~bx);
    m10_sub175E(bx);
    return (u16)(bx >> 1);
}

static int method10_decode(const u8 *comp, u32 complen, OutSink *sink, RleFilter *rle)
{
    Method10 m;
    u16 ax, length, dist, di, si, bx, p;
    u32 i;
    (void)sink;

    memset(dg, 0, sizeof(dg));
    memset(scratch, 0, sizeof(scratch));
    dg[0x0D8D] = 1;
    dg[0x0D8E] = 4;
    dg[0x0D8F] = 0x0C;
    dg[0x0D90] = 0x18;
    dg[0x0D91] = 0x30;
    for (i = 0; i < 0x3A; i++) scratch[0x1FC6 + i] = 0x20;

    br_init(&m.br, comp, complen);
    m.rle = rle;
    m.pos = 0;
    m.err = 0;

    huf1_init();
    m10_huf2_init();

    for (;;) {
        if (m.br.err) { m.err = 1; break; }
        ax = m10_sub1950(&m);
        if (ax >= 256) {
            if (ax == 0x100) break;
            length = (u16)(ax - 0xFE);
            dist = m10_huf1_decode(&m);
            if (m.br.err) { m.err = 1; break; }
            di = m.pos;
            si = (u16)((di - dist - 1) & 0x1FFF);
            if (si > di) bx = 0x1FFF;
            else         bx = 0xFFFF;
            for (p = 0; p < length; p++) {
                scratch[di] = scratch[si];
                di = (u16)(di + 1);
                si = (u16)(si + 1);
                si = (u16)(si & bx);
            }
            if (di >= 0x2000) {
                rle_feed(rle, scratch, 0x2000);
                p = (u16)(di - 0x2000);
                if (p != 0) memmove(scratch, scratch + 0x2000, p);
                di = p;
            }
            m.pos = di;
        } else {
            scratch[m.pos] = (u8)ax;
            m.pos++;
            if (m.pos >= 0x2000) {
                rle_feed(rle, scratch, 0x2000);
                m.pos = 0;
            }
        }
    }
    if (m.pos > 0) rle_feed(rle, scratch, m.pos);
    return !m.err;
}

/* ------------------------------------------------------------------ */
/* Method 10 (PAK \"Crushed\")                                          */
/* ------------------------------------------------------------------ */

#define M10C_MAX 0x1F00

typedef struct {
    const u8 *data;
    u32 len;
    u32 pos;
    int bitpos;
    int err;
} LsbBits;

static void lbr_init(LsbBits *b, const u8 *data, u32 len)
{
    b->data = data;
    b->len = len;
    b->pos = 0;
    b->bitpos = 0;
    b->err = 0;
}

static int lbr_bit(LsbBits *b)
{
    int bit;
    if (b->pos >= b->len) {
        b->err = 1;
        return 0;
    }
    bit = (int)((b->data[b->pos] >> b->bitpos) & 1);
    b->bitpos++;
    if (b->bitpos == 8) {
        b->bitpos = 0;
        b->pos++;
    }
    return bit;
}

static u16 lbr_bits(LsbBits *b, int n)
{
    u16 v = 0;
    int i;
    for (i = 0; i < n; i++) {
        v = (u16)(v | (u16)((u16)lbr_bit(b) << i));
    }
    return v;
}

static u16 m10c_link[M10C_MAX];
static u8  m10c_sym[M10C_MAX];
static u8  m10c_cnt[M10C_MAX];
static u8  m10c_pend[M10C_MAX];
static u8  m10c_hist[0x1F4];

static int method10_crushed_decode(const u8 *comp, u32 complen, OutSink *sink)
{
    LsbBits br;
    u8 shift;
    u16 limit;
    u8 flag;
    u16 node_count;
    u16 prev_value;
    u16 scan_pos;
    u16 hist_count;
    u16 ring_idx;
    int escape_flag;
    u8 last_byte;
    int err;

    memset(m10c_link, 0, sizeof(m10c_link));
    memset(m10c_sym, 0, sizeof(m10c_sym));
    memset(m10c_cnt, 0, sizeof(m10c_cnt));
    memset(m10c_pend, 0, sizeof(m10c_pend));
    memset(m10c_hist, 0, sizeof(m10c_hist));

    lbr_init(&br, comp, complen);
    shift = 1;
    limit = 2;
    flag = 1;
    node_count = 0;
    prev_value = 0;
    scan_pos = 1;
    hist_count = 0;
    ring_idx = 0;
    escape_flag = 0;
    last_byte = 0;
    err = 0;

    while (br.pos < br.len && !br.err && !err) {
        int n;
        int sel;
        u16 raw;
        u16 value;
        int sval;
        u16 si;
        u16 term;
        u8 term_byte;
        u16 pcount;
        int p;

        n = (int)shift;
        sel = 0;
        if (flag != 0) {
            sel = lbr_bit(&br);
            if (sel == 0) n = 8;
        }
        raw = lbr_bits(&br, n);
        if (br.err) {
            err = 1;
            break;
        }

        if (flag == 0) {
            value = (u16)((int)raw - 0x100);
        } else if (sel == 0) {
            value = (u16)(-(int)raw - 1);
        } else {
            value = raw;
        }
        if (value == 0) break;
        sval = s16(value);

        si = value;
        if (!((si <= node_count) || (sval <= 0))) si = 0;
        pcount = 0;
        while (s16(si) > 0) {
            m10c_cnt[si] = 4;
            if (pcount >= M10C_MAX) {
                err = 1;
                break;
            }
            m10c_pend[pcount++] = m10c_sym[si];
            si = m10c_link[si];
        }
        if (err) break;
        term = (u16)(-(int)s16(si) - 1);
        term_byte = (u8)(term & 0xFF);
        if (pcount >= M10C_MAX) {
            err = 1;
            break;
        }
        m10c_pend[pcount++] = term_byte;

        for (p = (int)pcount - 1; p >= 0; p--) {
            u8 b = m10c_pend[p];
            if (escape_flag) {
                if (b == 0) {
                    sink_putc(sink, 0x90);
                } else {
                    u16 cnt = (u16)(b - 1);
                    while (cnt--) sink_putc(sink, (int)last_byte);
                }
                escape_flag = 0;
            } else {
                if (b == 0x90) {
                    escape_flag = 1;
                } else {
                    last_byte = b;
                    sink_putc(sink, (int)b);
                }
            }
            if (sink->error) {
                err = 1;
                break;
            }
        }
        if (err) break;

        if (prev_value != 0) {
            int pred;
            u16 node;

            if (m10c_hist[ring_idx] != 0) hist_count--;
            if (sval > 0) {
                m10c_hist[ring_idx] = 1;
                hist_count++;
            } else {
                m10c_hist[ring_idx] = 0;
            }
            ring_idx++;
            if (ring_idx > 0x1F3) ring_idx = 0;
            pred = (hist_count < 0x177) ? 1 : 0;
            if (pred != (int)flag) {
                flag = (u8)(1 - (int)flag);
                limit = (u16)(1u << shift);
                if (flag == 0) limit = (u16)(limit - 0x100u);
            }

            if (node_count == 0x1EFF) {
                u16 si2 = scan_pos;
                u16 minv = 0x101;
                u16 new_idx = 0;
                for (;;) {
                    u8 c;
                    si2++;
                    if (si2 > 0x1EFF) si2 = 1;
                    c = m10c_cnt[si2];
                    if ((u16)c < minv) {
                        new_idx = si2;
                        minv = (u16)c;
                    }
                    c = (u8)(c - 1);
                    m10c_cnt[si2] = c;
                    if (c == 0 || si2 == scan_pos) break;
                }
                scan_pos = si2;
                node = new_idx;
            } else {
                node_count++;
                node = node_count;
                if (node >= limit) {
                    if (shift < 15) shift++;
                    limit = (u16)(1u << shift);
                    if (flag == 0) limit = (u16)(limit - 0x100u);
                }
            }
            m10c_link[node] = prev_value;
            m10c_sym[node] = term_byte;
            m10c_cnt[node] = 2;
        }
        prev_value = value;
    }

    return (!err && !br.err && !sink->error);
}

/* ------------------------------------------------------------------ */
/* Method 11 (PAK \"Distilled\")                                        */
/* ------------------------------------------------------------------ */

typedef struct {
    const u8 *data;
    u32 len;
    u32 bitpos;
    int err;
} M11Bits;

static void m11b_init(M11Bits *b, const u8 *data, u32 len)
{
    b->data = data;
    b->len = len;
    b->bitpos = 0;
    b->err = 0;
}

static int m11b_bit(M11Bits *b)
{
    u32 bytepos;
    int shift;
    int bit;
    bytepos = b->bitpos >> 3;
    shift = (int)(b->bitpos & 7);
    b->bitpos++;
    if (bytepos >= b->len) {
        b->err = 1;
        return 0;
    }
    bit = (int)((b->data[bytepos] >> shift) & 1);
    return bit;
}

static u16 m11b_bits(M11Bits *b, int n)
{
    u16 v = 0;
    int i;
    for (i = 0; i < n; i++) {
        v = (u16)(v | (u16)((u16)m11b_bit(b) << i));
    }
    return v;
}

static u16 m11b_peek8(M11Bits *b)
{
    u32 p;
    u16 v;
    int i;
    p = b->bitpos;
    v = 0;
    for (i = 0; i < 8; i++) {
        u32 bytepos = p >> 3;
        int shift = (int)(p & 7);
        if (bytepos < b->len) {
            v = (u16)(v | (u16)((u16)((b->data[bytepos] >> shift) & 1) << i));
        }
        p++;
    }
    return v;
}

static void m11b_consume(M11Bits *b, int n)
{
    b->bitpos += (u32)n;
    if (b->bitpos > b->len * 8u) b->err = 1;
}

static const u8 m11_d_len[64] = {
    0x03, 0x04, 0x04, 0x04, 0x05, 0x05, 0x05, 0x05, 0x05, 0x05, 0x05, 0x05, 0x06, 0x06, 0x06, 0x06,
    0x06, 0x06, 0x06, 0x06, 0x06, 0x06, 0x06, 0x06, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07,
    0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07, 0x07,
    0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08, 0x08
};

static const u8 m11_d_code[256] = {
    0x00, 0x04, 0x01, 0x18, 0x02, 0x0C, 0x05, 0x19, 0x00, 0x0D, 0x06, 0x1A, 0x03, 0x0E, 0x07, 0x30,
    0x00, 0x08, 0x01, 0x1B, 0x02, 0x0F, 0x09, 0x1C, 0x00, 0x10, 0x0A, 0x1D, 0x03, 0x11, 0x0B, 0x31,
    0x00, 0x04, 0x01, 0x1E, 0x02, 0x12, 0x05, 0x1F, 0x00, 0x13, 0x06, 0x20, 0x03, 0x14, 0x07, 0x32,
    0x00, 0x08, 0x01, 0x21, 0x02, 0x15, 0x09, 0x22, 0x00, 0x16, 0x0A, 0x23, 0x03, 0x17, 0x0B, 0x33,
    0x00, 0x04, 0x01, 0x24, 0x02, 0x0C, 0x05, 0x25, 0x00, 0x0D, 0x06, 0x26, 0x03, 0x0E, 0x07, 0x34,
    0x00, 0x08, 0x01, 0x27, 0x02, 0x0F, 0x09, 0x28, 0x00, 0x10, 0x0A, 0x29, 0x03, 0x11, 0x0B, 0x35,
    0x00, 0x04, 0x01, 0x2A, 0x02, 0x12, 0x05, 0x2B, 0x00, 0x13, 0x06, 0x2C, 0x03, 0x14, 0x07, 0x36,
    0x00, 0x08, 0x01, 0x2D, 0x02, 0x15, 0x09, 0x2E, 0x00, 0x16, 0x0A, 0x2F, 0x03, 0x17, 0x0B, 0x37,
    0x00, 0x04, 0x01, 0x18, 0x02, 0x0C, 0x05, 0x19, 0x00, 0x0D, 0x06, 0x1A, 0x03, 0x0E, 0x07, 0x38,
    0x00, 0x08, 0x01, 0x1B, 0x02, 0x0F, 0x09, 0x1C, 0x00, 0x10, 0x0A, 0x1D, 0x03, 0x11, 0x0B, 0x39,
    0x00, 0x04, 0x01, 0x1E, 0x02, 0x12, 0x05, 0x1F, 0x00, 0x13, 0x06, 0x20, 0x03, 0x14, 0x07, 0x3A,
    0x00, 0x08, 0x01, 0x21, 0x02, 0x15, 0x09, 0x22, 0x00, 0x16, 0x0A, 0x23, 0x03, 0x17, 0x0B, 0x3B,
    0x00, 0x04, 0x01, 0x24, 0x02, 0x0C, 0x05, 0x25, 0x00, 0x0D, 0x06, 0x26, 0x03, 0x0E, 0x07, 0x3C,
    0x00, 0x08, 0x01, 0x27, 0x02, 0x0F, 0x09, 0x28, 0x00, 0x10, 0x0A, 0x29, 0x03, 0x11, 0x0B, 0x3D,
    0x00, 0x04, 0x01, 0x2A, 0x02, 0x12, 0x05, 0x2B, 0x00, 0x13, 0x06, 0x2C, 0x03, 0x14, 0x07, 0x3E,
    0x00, 0x08, 0x01, 0x2D, 0x02, 0x15, 0x09, 0x2E, 0x00, 0x16, 0x0A, 0x2F, 0x03, 0x17, 0x0B, 0x3F
};

#define M11_RING 0x2000
#define M11_MAXNODES 0x275

static int method11_decode(const u8 *comp, u32 complen, OutSink *sink)
{
    static u16 table[M11_MAXNODES];
    static u8 ring[M11_RING];
    M11Bits br;
    u32 count;
    u32 i;
    int bh;
    int err;
    u32 out_total;
    u32 write_pos;

    if (complen < 3) return 0;
    count = (u32)comp[0] | ((u32)comp[1] << 8);
    if (count < 2 || count > M11_MAXNODES) return 0;
    bh = (int)comp[2];
    if (bh < 1 || bh > 16) return 0;

    m11b_init(&br, comp, complen);
    br.bitpos = 24;
    for (i = 0; i < count; i++) {
        u16 raw = m11b_bits(&br, bh);
        u16 mask = (u16)(0xFFFFu >> (16 - bh));
        u16 a = (u16)(raw & mask);
        if (a >= (u16)count) a = (u16)(a + (u16)(0x8000u - (u16)count));
        table[i] = a;
        if (br.err) return 0;
    }

    memset(ring, 0x20, sizeof(ring));
    out_total = 0;
    write_pos = 0;
    err = 0;

    for (;;) {
        u16 di;
        u16 idx;
        u16 sym;
        int bit;

        di = (u16)(count - 2);
        for (;;) {
            bit = m11b_bit(&br);
            if (br.err) {
                err = 1;
                break;
            }
            idx = (u16)(di + (u16)bit);
            if ((u32)idx >= count) {
                err = 1;
                break;
            }
            di = table[idx];
            if (di & 0x8000) break;
        }
        if (err) break;

        sym = (u16)(di & 0x7FFF);
        if (sym < 256) {
            ring[write_pos] = (u8)sym;
            write_pos = (write_pos + 1) & (M11_RING - 1);
            out_total++;
            sink_putc(sink, (int)sym);
        } else if (sym == 256) {
            break;
        } else {
            u32 length = (u32)sym - 254u;
            u32 hist = out_total + 0x3Cu;
            int dh;
            u16 pk;
            u8 ci;
            int clen;
            u16 extra;
            u32 dist;
            u32 j;

            if (hist > 0xFFFFu) hist = 0xFFFFu;
            if (hist >= 0x2000u) {
                dh = 7;
            } else {
                u32 x = hist >> 5;
                if (x == 0) {
                    dh = 0;
                } else {
                    dh = 0;
                    while ((x >>= 1) != 0) dh++;
                }
            }

            pk = m11b_peek8(&br);
            ci = m11_d_code[pk];
            clen = (int)m11_d_len[ci];
            m11b_consume(&br, clen);
            extra = (dh > 0) ? m11b_bits(&br, dh) : 0;
            if (br.err) {
                err = 1;
                break;
            }
            dist = (((u32)ci << dh) | (u32)extra) + 1u;
            for (j = 0; j < length; j++) {
                u32 src = (write_pos + M11_RING - dist) & (M11_RING - 1);
                u8 b = ring[src];
                ring[write_pos] = b;
                write_pos = (write_pos + 1) & (M11_RING - 1);
                out_total++;
                sink_putc(sink, (int)b);
            }
        }
        if (sink->error) {
            err = 1;
            break;
        }
    }

    return (!err && !sink->error);
}

/* ------------------------------------------------------------------ */
/* Methods 8 and 9 - Crunched LZW                                     */
/* ------------------------------------------------------------------ */

#define LZW_MAX 8192

static u8  lzw_lastchar[LZW_MAX];
static u8  lzw_first[LZW_MAX];
static u16 lzw_parent[LZW_MAX];
static u16 lzw_len[LZW_MAX];
static u8  lzw_tbuf[LZW_MAX];

typedef struct {
    const u8 *data;
    u32 len;
    u32 bytepos;
    u32 bitbuf;
    int bitcnt;
} LsbReader;

static void lsb_init(LsbReader *r, const u8 *data, u32 len, u32 start_pos)
{
    r->data = data;
    r->len = len;
    r->bytepos = start_pos;
    r->bitbuf = 0;
    r->bitcnt = 0;
}

static int lsb_skip(LsbReader *r, u32 n)
{
    while (n > 0) {
        u32 take;
        if (r->bitcnt == 0) {
            if (r->bytepos >= r->len) return 0;
            r->bitbuf = r->data[r->bytepos++];
            r->bitcnt = 8;
        }
        take = n;
        if (take > (u32)r->bitcnt) take = (u32)r->bitcnt;
        r->bitbuf >>= take;
        r->bitcnt -= (int)take;
        n -= take;
    }
    return 1;
}

static int lsb_get(LsbReader *r, int n)
{
    u32 mask;
    if (n <= 0) return 0;
    while (r->bitcnt < n) {
        if (r->bytepos >= r->len) return -1;
        r->bitbuf |= ((u32)r->data[r->bytepos++]) << r->bitcnt;
        r->bitcnt += 8;
    }
    mask = (1u << n) - 1u;
    {
        int v = (int)(r->bitbuf & mask);
        r->bitbuf >>= n;
        r->bitcnt -= n;
        return v;
    }
}

static void lzw_emit(int method, OutSink *sink, RleFilter *rle, int b)
{
    if (method == 8) rle_putc(rle, (u16)b);
    else             sink_putc(sink, b);
}

static void lzw_reset_dict(u16 *next_code, u16 *last_code)
{
    int i;
    for (i = 0; i < 256; i++) {
        lzw_lastchar[i] = (u8)i;
        lzw_first[i] = (u8)i;
        lzw_parent[i] = 0xFFFF;
        lzw_len[i] = 1;
    }
    *next_code = 0x0101;
    *last_code = 0xFFFF;
}

static int method_lzw_decode(const u8 *comp, u32 complen, int method,
                             OutSink *sink, RleFilter *rle)
{
    LsbReader br;
    u16 next_code, last_code;
    u16 max_codes, limit;
    int maxbits, width, phase;
    int pending_clear;
    u32 startpos;

    if (method == 8) {
        if (complen < 1) return 0;
        maxbits = comp[0];
        startpos = 1;
        if (maxbits < 9 || maxbits > 13) return 0;
    } else {
        maxbits = 13;
        startpos = 0;
    }
    max_codes = (u16)(1u << maxbits);
    lsb_init(&br, comp, complen, startpos);
    lzw_reset_dict(&next_code, &last_code);

    width = 9;
    phase = 0;
    limit = (width == maxbits) ? (u16)(1u << width) : (u16)((1u << width) - 1u);
    pending_clear = 0;

    for (;;) {
        int code, i;
        u16 cur_code;

        if (pending_clear) {
            if (phase < 8) {
                if (!lsb_skip(&br, (u32)(8 - phase) * (u32)width)) break;
            }
            width = 9;
            phase = 0;
            pending_clear = 0;
            limit = (width == maxbits) ? (u16)(1u << width)
                                       : (u16)((1u << width) - 1u);
        } else if (next_code > limit) {
            if (phase < 8) {
                if (!lsb_skip(&br, (u32)(8 - phase) * (u32)width)) break;
            }
            width++;
            phase = 0;
            if (width > maxbits) break;
            limit = (width == maxbits) ? (u16)(1u << width)
                                       : (u16)((1u << width) - 1u);
        } else {
            if (phase >= 8) phase = 0;
        }

        code = lsb_get(&br, width);
        if (code < 0) break;
        phase++;

        if (code == 0x0100) {
            lzw_reset_dict(&next_code, &last_code);
            pending_clear = 1;
            continue;
        }

        if (code > next_code) {
            return 0;
        }

        if (code == next_code) {
            /* KwKwK case */
            u16 tmp;
            int n, j;
            if (last_code == 0xFFFF) return 0;
            /* build string(last_code) + first(last_code) into lzw_tbuf */
            n = lzw_len[last_code];
            if (n + 1 > LZW_MAX) return 0;
            tmp = last_code;
            j = n;
            while (tmp >= 256) {
                lzw_tbuf[--j] = lzw_lastchar[tmp];
                tmp = lzw_parent[tmp];
            }
            lzw_tbuf[--j] = (u8)tmp;
            lzw_tbuf[n] = lzw_first[last_code];
            for (i = 0; i <= n; i++) {
                lzw_emit(method, sink, rle, lzw_tbuf[i]);
            }
            cur_code = next_code;
            /* register dictionary entry (the same entry) */
            if (next_code < max_codes) {
                lzw_parent[next_code] = last_code;
                lzw_lastchar[next_code] = lzw_first[last_code];
                lzw_len[next_code] = (u16)(lzw_len[last_code] + 1);
                lzw_first[next_code] = lzw_first[last_code];
                next_code++;
            }
        } else {
            u16 tmp;
            int n, j;
            n = lzw_len[code];
            tmp = (u16)code;
            j = n;
            while (tmp >= 256) {
                lzw_tbuf[--j] = lzw_lastchar[tmp];
                tmp = lzw_parent[tmp];
            }
            lzw_tbuf[--j] = (u8)tmp;
            cur_code = (u16)code;
            for (i = 0; i < n; i++) {
                lzw_emit(method, sink, rle, lzw_tbuf[i]);
            }
            if (last_code != 0xFFFF) {
                if (next_code < max_codes) {
                    lzw_parent[next_code] = last_code;
                    lzw_lastchar[next_code] = lzw_first[cur_code];
                    lzw_len[next_code] = (u16)(lzw_len[last_code] + 1);
                    lzw_first[next_code] = lzw_first[last_code];
                    next_code++;
                }
            }
        }
        last_code = cur_code;
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/* Method 4 - Squeezed (static Huffman tree + packed post-filter)     */
/* ------------------------------------------------------------------ */

/*
 * Method 4 stream format (from PKUNPAK):
 *   word n            number of internal tree records (n <= 256)
 *   n * 4 bytes       records: two little-endian 16-bit child fields each
 *   bit stream        LSB-first Huffman code bits
 *
 * A positive child field is the index of the next record (root is record 0).
 * A negative field (bit 15 set) is a leaf: ~field is the symbol value; values
 * above 0xFF (notably 0x100) terminate the stream.  Decoded bytes pass
 * through the same 0x90 pack/RLE post-filter as methods 3, 8 and 10.
 */
static int method4_decode(const u8 *comp, u32 complen, RleFilter *rle)
{
    u16 n, rec, val, sym;
    u32 header;
    LsbReader br;

    if (complen < 2) return 0;
    n = (u16)(comp[0] | ((u16)comp[1] << 8));
    if (n == 0 || n > 0x100) return 0;
    header = 2u + (u32)n * 4u;
    if (header > complen) return 0;
    lsb_init(&br, comp + header, complen - header, 0);

    for (;;) {
        u32 steps = 0;
        int bit;
        rec = 0;
        for (;;) {
            u32 off;
            bit = lsb_get(&br, 1);
            if (bit < 0) return 0;
            off = 2u + (u32)rec * 4u + (u32)bit * 2u;
            val = (u16)(comp[off] | ((u16)comp[off + 1] << 8));
            if (val & 0x8000) {
                sym = (u16)(~val);
                break;
            }
            rec = val;
            if (rec >= n) return 0;
            if (++steps > (u32)n + 16u) return 0;
        }
        if (sym & 0xFF00) break; /* end-of-stream leaf (usually 0x100) */
        rle_putc(rle, sym);
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/* Archive extraction driver                                          */
/* ------------------------------------------------------------------ */

static int skip_bytes(FILE *fp, u32 n)
{
    u8 tmp[4096];
    while (n > 0) {
        u32 chunk = n > (u32)sizeof(tmp) ? (u32)sizeof(tmp) : n;
        if (fread(tmp, 1, (size_t)chunk, fp) != (size_t)chunk) return 0;
        n -= chunk;
    }
    return 1;
}

static u32 get16(const u8 *p)
{
    return (u32)p[0] | ((u32)p[1] << 8);
}

static u32 get32(const u8 *p)
{
    return (u32)p[0] | ((u32)p[1] << 8) | ((u32)p[2] << 16) | ((u32)p[3] << 24);
}

static int wildcard_match(const char *pat, const char *str)
{
    while (*pat) {
        if (*pat == '*') {
            pat++;
            if (*pat == '\0') return 1;
            while (*str) {
                if (wildcard_match(pat, str)) return 1;
                str++;
            }
            return 0;
        } else if (*pat == '?') {
            if (*str == '\0') return 0;
            pat++;
            str++;
        } else {
            int a = toupper((unsigned char)*pat);
            int b = toupper((unsigned char)*str);
            if (a != b) return 0;
            pat++;
            str++;
        }
    }
    return *str == '\0';
}

static void make_parent_dirs(char *path)
{
    char *p;
    for (p = path + 1; *p; p++) {
        if (*p == '/' || *p == '\\') {
            char save = *p;
            *p = '\0';
            if (path[0] != '\0') {
                MAKE_DIR(path);
            }
            *p = save;
        }
    }
}

static int confirm_overwrite(const char *path)
{
    char buf[128];
    if (overwrite_flag) return 1;
    if (quiet_flag) return 0;
    printf("\r\nFile already exists: %s", path);
    printf("\r\nDo you want to overwrite it (Y or N) ? ");
    fflush(stdout);
    if (fgets(buf, sizeof(buf), stdin) == NULL) return 0;
    if (buf[0] == 'y' || buf[0] == 'Y') return 1;
    return 0;
}

static int decrypt_buffer(u8 *buf, u32 len)
{
    u32 i;
    int k = 0;
    if (password_buf[0] == '\0') return 1;
    for (i = 0; i < len; i++) {
        if (password_buf[k] == '\0') k = 0;
        buf[i] ^= (u8)password_buf[k];
        k++;
    }
    return 1;
}

/*
 * Extract (or, when test_only is set, just CRC-test) one archive member.
 * Returns 1 on success, 0 on error.
 */
static int extract_member(const u8 *comp, u32 csize, int method,
                          const char *outpath, u16 expected_crc,
                          u32 expected_size, int test_only)
{
    FILE *out = NULL;
    OutSink sink;
    RleFilter rle;
    int ok = 1;

    init_crc_table();
    if (!test_only) {
        out = fopen(outpath, "wb");
        if (out == NULL) {
            printf("\r\nUnable to create file: %s\r\n", outpath);
            return 0;
        }
    }
    sink_init(&sink, out);
    rle_init(&rle, &sink);

    if (method == 2) {
        u32 i;
        for (i = 0; i < csize; i++) sink_putc(&sink, comp[i]);
    } else if (method == 3) {
        u32 i;
        for (i = 0; i < csize; i++) rle_putc(&rle, comp[i]);
    } else if (method == 4) {
        ok = method4_decode(comp, csize, &rle);
    } else if (method == 8 || method == 9) {
        ok = method_lzw_decode(comp, csize, method, &sink, &rle);
    } else if (method == 10) {
        OutSink trial;
        RleFilter trle;
        int old_ok;
        sink_init(&trial, NULL);
        rle_init(&trle, &trial);
        old_ok = method10_decode(comp, csize, &trial, &trle);
        if (old_ok && !trial.error && trial.total == expected_size &&
            trial.crc == expected_crc) {
            ok = method10_decode(comp, csize, &sink, &rle);
        } else {
            ok = method10_crushed_decode(comp, csize, &sink);
        }
    } else if (method == 11) {
        ok = method11_decode(comp, csize, &sink);
    } else {
        ok = 0;
    }

    if (!sink_flush(&sink)) {
        if (!test_only) printf("\r\nUnable to write to data file.\r\n");
        ok = 0;
    }
    if (!test_only) {
        if (fclose(out) != 0) ok = 0;
    }
    if (!ok) {
        printf("\r\nThere is a problem with the compressed file\r\n");
        return 0;
    }
    if (sink.crc != expected_crc) {
        printf("\r\n     Error - This file failed CRC check.\r\n");
        return 0;
    }
    return 1;
}

static const char *method_name(int method)
{
    switch (method) {
    case 2:  return "stored";
    case 3:  return "packed";
    case 4:  return "squeezed";
    case 8:  return "crunched (packed)";
    case 9:  return "crunched";
    case 10: return "squashed/crushed (packed)";
    case 11: return "distilled";
    default: return "unknown";
    }
}

static void usage(void)
{
    printf("\r\nXARC - portable ARC archive extractor, Ver 7.12 compatible\r\n");
    printf("Usage:  xarc <archive name> [/o] [/q] [/g<password>] [<path>] [<template>]\r\n");
    printf("Where:\r\n");
    printf("      <archive name> is the name of the compressed archive file\r\n");
    printf("      <path> is the location to put the extracted files\r\n");
    printf("      /o = Overwrite existing files when extracting\r\n");
    printf("      /q = Quiet, do not display messages\r\n");
    printf("      /g<password> = use password on Garbled archive\r\n");
    printf("      /t = Test archive members (verify CRC) without extracting\r\n");
}

int main(int argc, char *argv[])
{
    const char *archive_name = NULL;
    const char *path_opt = NULL;
    const char *template_opt = NULL;
    FILE *fp;
    int argi;
    int status = 0;
    char curdir[2048];
    int dirstack[128];
    int dirsp = 0;

    for (argi = 1; argi < argc; argi++) {
        char *a = argv[argi];
        if (strcmp(a, "--test") == 0) {
            test_flag = 1;
        } else if (a[0] == '/' || a[0] == '-') {
            char opt = (char)toupper((unsigned char)a[1]);
            if (opt == 'Q') {
                quiet_flag = 1;
            } else if (opt == 'O') {
                overwrite_flag = 1;
            } else if (opt == 'T') {
                test_flag = 1;
            } else if (opt == 'K') {
                /* keep going option: ignored */
            } else if (opt == 'G') {
                int j = 0;
                const char *p = a + 2;
                while (*p && j < (int)sizeof(password_buf) - 1) {
                    password_buf[j++] = (char)toupper((unsigned char)*p++);
                }
                password_buf[j] = '\0';
            } else {
                usage();
                return 1;
            }
        } else if (archive_name == NULL) {
            archive_name = a;
        } else if (path_opt == NULL) {
            path_opt = a;
        } else if (template_opt == NULL) {
            template_opt = a;
        }
    }

    if (archive_name == NULL) {
        usage();
        return 1;
    }
    if (test_flag) {
        if (path_opt != NULL && template_opt == NULL) {
            template_opt = path_opt;
            path_opt = NULL;
        } else {
            path_opt = NULL;
        }
    }

    fp = fopen(archive_name, "rb");
    if (fp == NULL) {
        printf("\r\nUnable to open compressed file\r\n");
        return 1;
    }

    curdir[0] = '\0';
    if (path_opt != NULL) {
        strncpy(curdir, path_opt, sizeof(curdir) - 1);
        curdir[sizeof(curdir) - 1] = '\0';
        {
            size_t l = strlen(curdir);
            if (l > 0 && curdir[l - 1] != '/' && curdir[l - 1] != '\\') {
                if (l + 1 < sizeof(curdir)) {
                    curdir[l++] = '/';
                    curdir[l] = '\0';
                }
            }
        }
    }
    dirstack[0] = (int)strlen(curdir);
    dirsp = 0;

    for (;;) {
        int marker, method;
        u8 hdr[27];
        char name[14];
        u32 csize, origsize;
        u16 crc;
        char outpath[4096];
        u8 *comp;
        int match;

        marker = fgetc(fp);
        if (marker == EOF) break;
        if (marker != 0x1A) {
            printf("\r\nThere is a problem with the compressed file\r\n");
            status = 1;
            break;
        }
        method = fgetc(fp);
        if (method == EOF) {
            printf("\r\nThere is a problem with the compressed file\r\n");
            status = 1;
            break;
        }
        if (method == 0) break;          /* normal end of archive */
        if (method == 0x1F) {            /* directory pop marker */
            if (dirsp > 0) {
                dirsp--;
                curdir[dirstack[dirsp]] = '\0';
            }
            continue;
        }
        if (fread(hdr, 1, 27, fp) != 27) {
            printf("\r\nThere is a problem with the compressed file\r\n");
            status = 1;
            break;
        }
        memcpy(name, hdr, 13);
        name[13] = '\0';
        csize = get32(hdr + 13);
        crc = (u16)get16(hdr + 21);
        origsize = get32(hdr + 23);

        if (method == 0x14 || method == 0x15 || method == 0x20) {
            /* archive header / extended info / multi-volume header */
            if (!skip_bytes(fp, csize)) {
                printf("\r\nThere is a problem with the compressed file\r\n");
                status = 1;
                break;
            }
            continue;
        }

        if (method == 0x1E) {            /* directory entry */
            char dpath[4096];
            size_t base;
            if (!test_flag && template_opt == NULL && name[0] != '\0') {
                base = strlen(curdir);
                if (base + strlen(name) + 2 < sizeof(curdir)) {
                    strcpy(dpath, curdir);
                    strcat(dpath, name);
                    make_parent_dirs(dpath);
                    MAKE_DIR(dpath);
                    if (dirsp + 1 < 128) {
                        dirstack[dirsp] = (int)strlen(curdir);
                        dirsp++;
                        strcat(curdir, name);
                        strcat(curdir, "/");
                    }
                }
            }
            if (!skip_bytes(fp, csize)) {
                printf("\r\nThere is a problem with the compressed file\r\n");
                status = 1;
                break;
            }
            continue;
        }

        if (method != 2 && method != 3 && method != 4 && method != 8 &&
            method != 9 && method != 10 && method != 11) {
            if (!quiet_flag)
                printf("\r\nThe compressed file contains unsupported data types.\r\n");
            status = 1;
            if (!skip_bytes(fp, csize)) break;
            continue;
        }

        match = 1;
        if (template_opt != NULL && template_opt[0] != '\0') {
            match = wildcard_match(template_opt, name);
        }
        if (!match) {
            if (!skip_bytes(fp, csize)) {
                printf("\r\nThere is a problem with the compressed file\r\n");
                status = 1;
                break;
            }
            continue;
        }

        outpath[0] = '\0';
        if (test_flag) {
            strncpy(outpath, name, sizeof(outpath) - 1);
            outpath[sizeof(outpath) - 1] = '\0';
        } else if (strlen(curdir) + strlen(name) < sizeof(outpath) - 1) {
            strcpy(outpath, curdir);
            strcat(outpath, name);
        } else {
            outpath[0] = '\0';
        }
        if (outpath[0] == '\0') {
            if (!skip_bytes(fp, csize)) break;
            continue;
        }

        if (!test_flag) {
            FILE *existing;
            existing = fopen(outpath, "rb");
            if (existing != NULL) {
                fclose(existing);
                if (!confirm_overwrite(outpath)) {
                    if (!skip_bytes(fp, csize)) {
                        printf("\r\nThere is a problem with the compressed file\r\n");
                        status = 1;
                        break;
                    }
                    continue;
                }
            }
            if (!quiet_flag) {
                printf("      Extracting file: %s\r\n", outpath);
            }
        } else if (!quiet_flag) {
            printf("      Testing file: %s (method %d: %s)\r\n",
                   outpath, method, method_name(method));
        }

        comp = (u8 *)malloc((size_t)(csize ? csize : 1));
        if (comp == NULL) {
            printf("\r\nNot enough memory\r\n");
            status = 1;
            break;
        }
        if (csize > 0 && fread(comp, 1, (size_t)csize, fp) != (size_t)csize) {
            free(comp);
            printf("\r\nUnable to read compressed file\r\n");
            status = 1;
            break;
        }
        if (!decrypt_buffer(comp, csize)) {
            free(comp);
            status = 1;
            break;
        }

        if (!test_flag) make_parent_dirs(outpath);
        if (!extract_member(comp, csize, method, outpath, crc, origsize,
                            test_flag)) {
            status = 1;
            free(comp);
            if (!test_flag) break;
            continue;
        }
        if (test_flag && !quiet_flag) {
            printf("      CRC OK: %s (%lu bytes)\r\n", outpath, origsize);
        }
        free(comp);
    }

    fclose(fp);
    return status;
}
