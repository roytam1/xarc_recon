# ARC and XARC/PKUNPAK format notes

This document summarizes the on-disk formats reconstructed from the supplied
IDA listings:

- `XARC.EXE.lst` / `XARC-DOS.EXE.lst` — SEA XARC 7.12
- `PKUNPAK.EXE.lst` — PKWARE unpacker (method 4 "squeezed")
- `PAK.EXE.lst` — NoGate Consulting PAK (methods 0x0A "Crushed" and 0x0B
  "Distilled")
- sample archives `ARC.ARC`, `ARCDOS.ARC`, `PKSQUEEZ.ARC`, `GSARC.ARC`,
  `ARC2PAK1.PAK`, and `INTRECHO.PAK`

All multi-byte integer fields are little-endian unless stated otherwise.

## 1. Archive container

An archive is a sequence of records. Each record starts with byte `0x1A`
followed by a method/type byte. The normal archive end marker is `1A 00`.

A normal member header is 29 bytes including the `1A` and method bytes:

| Offset | Size | Field |
|---:|---:|---|
| 0 | 1 | `0x1A` marker |
| 1 | 1 | compression method |
| 2 | 13 | filename, NUL padded |
| 15 | 4 | compressed data length |
| 19 | 2 | DOS date |
| 21 | 2 | DOS time |
| 23 | 2 | CRC-16 of uncompressed data |
| 25 | 4 | uncompressed data length |

The compressed data immediately follows the 29-byte header and has the
length stored at offset 15.

Special record types:

- `1A 14`: archive header/comment record; has a normal header layout with a
  data length and sub-records in the payload. Skipped when extracting.
- `1A 15`: extended file information/comment record. Skipped.
- `1A 20`: multi-volume / extended archive header record. Skipped.
- `1A 1E`: directory entry (normal header, typically zero payload).
- `1A 1F`: directory pop marker; no 29-byte header follows.
- `1A 00`: end of archive.

## 2. CRC-16

ARC uses reflected CRC-16 with polynomial `0xA001`, initial value `0`, no
final XOR. For each byte:

```c
crc ^= byte;
for (i = 0; i < 8; i++)
    crc = (crc & 1) ? (crc >> 1) ^ 0xA001 : (crc >> 1);
```

The CRC is computed over the final uncompressed member bytes and compared with
the 16-bit field at header offset 23.

## 3. Password / garbled archive (`/g`)

The `/g<password>` option supplies a password string (converted to uppercase).
Compressed data bytes of each member are XORed with the repeating password
bytes; when the end of the password is reached, the sequence starts again at
the first byte. Member headers are not encrypted. The password position is
reset for each member.

## 4. Common packed (RLE) post-filter

Methods 3, 4, 8, and 10 pass their decoded/intermediate byte stream through the
same run-length post-filter (routine `119B` in XARC):

- Byte `0x90` introduces an escape.
- `90 00` emits a literal byte `0x90`.
- `90 N` (N != 0) repeats the previously emitted byte `N - 1` additional times
  (so including the already-emitted previous byte, the run length is `N`).
- `0x90` may be split across input chunks; decoder state persists.
- The filter remembers the previous output byte across input buffers.

Method 2 does not use this filter. Method 9 also does not use it.

## 5. Method 2 — stored

Compressed payload is the member data itself. If a password is active, the
payload is XOR-decoded before writing. No RLE or entropy stage.

## 6. Method 3 — packed

Compressed payload is fed directly into the packed/RLE post-filter described
above. The output is the uncompressed member data.

## 7. Method 4 — squeezed (from PKUNPAK)

Method 4 is a static Huffman-coded stream followed by the `0x90` RLE
post-filter.

Payload layout:

1. `u16 n` — number of tree records; valid range `0 <= n <= 0x100`
   (`n == 0` has no usable tree).
2. `n * 4` bytes — `n` records, each containing two 16-bit signed child
   fields.
3. Bit stream — Huffman code bits, packed **LSB-first** (bit 0 of each byte
   is consumed first).

Tree interpretation:

- Record index `0` is the root.
- At a record, read one stream bit `b` (0 or 1) and take that record's child
  field `v` (`field[b]`).
- If `v` has bit 15 clear (`v >= 0`), it is the index of the next record.
- If `v` has bit 15 set (`v < 0`), it is a leaf: `symbol = (~v) & 0xFFFF`.
- If `symbol <= 0xFF`, emit it (through the RLE post-filter).
- If `symbol > 0xFF` (normally `0x100`), end of member stream.

The sample table in `PKSQUEEZ.ARC` has `n = 256`, 256 valid byte leaves
`0..255`, plus one end leaf `0x100`.

## 8. Methods 8 and 9 — crunched LZW

Both methods use an LZW decoder producing bytes; method 8 feeds the result
through the `0x90` RLE post-filter, while method 9 emits the LZW output
directly.

Header difference:

- Method 8: first payload byte is `maxbits` (valid range 9..13). This byte is
  consumed before the LZW bitstream.
- Method 9: no maxbits byte; `maxbits = 13`.

LZW details:

- Bit stream is packed **LSB-first**.
- Initial dictionary: codes `0..255` map to single bytes.
- Code `0x100` is the clear/reset code.
- New dictionary entries start at code `0x101` (code `0x100` remains reserved).
- Initial code width is 9 bits. Width increases when the next dictionary code
  exceeds the current limit:
  - `limit = (1 << width) - 1` while `width < maxbits`
  - `limit = 1 << width` when `width == maxbits`
- Dictionary growth stops at `1 << maxbits` entries.
- When a clear code is encountered, the dictionary resets (`next = 0x101`,
  `last = unused`), the code width returns to 9, and the decoder advances to
  the next 8-code group boundary (if the current 8-code phase is not complete,
  `(8 - phase) * old_width` bits are skipped/padded).
- Normal LZW KwKwK handling (`code == next_code`) decodes the previous string
  plus its first byte and creates the corresponding dictionary entry.
- Width changes always occur on byte-aligned boundaries after a multiple of
  8 codes.

## 9. Method 10 — squashed

Method 10 is an LZSS-style decoder with:

- 8 KiB sliding window in a scratch buffer (`0x2000` bytes). The last 0x3A
  bytes are initially filled with spaces (`0x20`).
- Adaptive Huffman coding for literals, match-length tokens, and EOF.
- Static canonical Huffman coding for match distances.
- The `0x90` packed/RLE post-filter applied to the LZSS output.

Bit stream is packed **MSB-first**.

### Symbol alphabet for adaptive Huffman

There are 314 leaf symbols (`0..313`) in a complete binary tree:

- `0..255`: literal bytes
- `0x100` (256): end of member stream
- `0x101..0x139` (257..313): match length tokens; decoded match length is
  `token - 0xFE` (3..59 bytes)
- Values 314+ are unused

The adaptive tree starts complete with 314 leaves, each weight 1. After each
decoded symbol, node weights and tree structure are updated; when root weight
reaches `0x8000` (`32768`), all weights are halved/compacted and tree links
are rebuilt before continuing.

### Static distance Huffman

When a match token is decoded, a distance value is read:

- A static canonical prefix code selects a 6-bit high symbol `0..63`.
- Code lengths for symbols `0..63` are fixed:
  - symbol 0: length 3
  - symbols 1..3: length 4
  - symbols 4..11: length 5
  - symbols 12..23: length 6
  - symbols 24..47: length 7
  - symbols 48..63: length 8
- After the prefix code, 6 raw MSB-first bits are read.
- Distance value = `(high_symbol << 6) | raw6`, range `0..4095`.
- Copy source starts at `(output_pos - distance - 1) & 0x1FFF`; match length
  is copied forward with 8 KiB modulo wrap. Overlapping copies are allowed.
  Output is flushed in `0x2000`-byte ring chunks.

### Match token handling

For non-literal token `token`:

- If `token == 0x100`: finish.
- Otherwise `length = token - 0xFE`; decode distance; copy `length` bytes from
  the sliding window.

Literal tokens are written directly to the sliding window. The ring output is
flushed through the RLE post-filter when it fills or at end of stream.

### Method 0x0A — crushed (NoGate PAK)

NoGate PAK uses method code `0x0A` for its own "Crushed" format, distinct from
SEA XARC's method-10 "Squashed" stream. Both are supported; the extractor
selects the one whose decoded output matches the member size and CRC-16.

Crushed bitstream details (from PAK.EXE `loc_20AB2`):

- Bits are packed **LSB-first**.
- Decoder state includes a 0x1F00-entry dictionary (`link`, `symbol`, and
  usage `count` arrays), a 500-entry (`0x1F4`) history ring of token kinds,
  and a pending-byte buffer.
- Initially `shift = 1`, `limit = 2`, `flag = 1`, `node_count = 0`,
  `prev_token = 0`, and `history_count = 0`.
- At each token:
  - If `flag != 0`, read a 1-bit selector. Selector `0` reads an 8-bit raw
    literal (`token = -raw - 1`); selector `1` reads `shift` bits as a signed
    16-bit token (`0` is end-of-stream, positive values are dictionary
    references).
  - If `flag == 0`, read `shift` bits and subtract `0x100`; `0x100` is
    end-of-stream, `0x00..0xFF` yield negative literal tokens, and larger
    values are dictionary references.
- A positive reference follows dictionary links, emitting each node's symbol
  and finally a terminator byte derived from the ending non-positive token.
  The resulting byte list is drained in reverse order through the `0x90` RLE
  post-filter.
- After each token except the first, history for the current token is updated
  in the 500-entry ring. When the count of positive tokens in that ring reaches
  `0x177`, the `flag` mode switches; changing `flag` recomputes
  `limit = (1 << shift) - (flag ? 0 : 0x100)`.
- A new dictionary node is created with `link = prev_token`,
  `symbol = terminator`, `count = 2`. Node indices start at 1; when the next
  index reaches `limit`, `shift` increases. At `node_count == 0x1EFF`, a
  cyclic scan finds a replacement node by decrementing `count` values until a
  zero is reached or the scan wraps.

## 10. Method 11 — distilled (NoGate PAK)

Distilled is a static-Huffman plus LZSS format with no `0x90` post-filter.
The compressed payload starts with a small tree description followed by one
continuous LSB-first bitstream:

1. `u16 node_count` (little-endian, valid range `2..0x275`).
2. `u8 bit_width` (values `9` and `10` appear in the samples).
3. `node_count` values of `bit_width` bits each, packed LSB-first. After
   masking to `bit_width` bits, values below `node_count` are internal pair
   indices; values at or above `node_count` become leaf values
   `0x8000 | (value - node_count)`.
4. Huffman-coded symbols in the same bitstream. Decoding starts at root pair
   index `node_count - 2`; each bit chooses `table[pair + bit]`. A sign bit
   set marks a leaf symbol (`table[index] & 0x7FFF`); otherwise the value is
   the next pair index.

Symbol meanings:

- `0..255`: literal byte.
- `256`: end of member.
- `257..`: match token with `length = symbol - 254`.

For a match, the distance code is decoded from the following bits:

- History position is `0x3C + bytes_output_so_far` (saturated at `0xFFFF`).
- Extra-bit count `dh` is `7` when history position is at least `0x2000`;
  otherwise `dh = floor(log2(history_position >> 5))` (`0` when
  `history_position < 0x40`).
- Peek the next 8 bits (LSB-first) and map through the static 256-byte
  `d_code` table to a 6-bit code `c`; consume `d_len[c]` bits (3..8), where
  `d_len` is the 64-byte static table from PAK.EXE.
- Read `dh` extra bits and compute
  `distance = ((c << dh) | extra) + 1`.
- Copy `length` bytes forward from a 0x2000-byte ring history initialized with
  spaces (`0x20`), allowing overlapping copies. The history ring is updated
  with each emitted byte.

## 11. Archive creator / test archive generator

`gen_test_arc.c` is standalone. With no input files it emits a deterministic
test archive containing:

- `TEST2.BIN` — method 2 stored
- `TEST3.BIN` — method 3 packed
- `TEST4.BIN` — method 4 squeezed (small two-record Huffman tree)
- `TEST8.BIN` — method 8 LZW + RLE
- `TEST9.BIN` — method 9 LZW
- `TEST10.BIN` — method 10 squashed literal-only adaptive Huffman stream + RLE
- `TEST10C.BIN` — method 10 crushed literal-only stream + RLE
- `TEST11.BIN` — method 11 distilled literal-only Huffman stream

With input files or directories it creates a general ARC/PAK archive:

- Member headers contain DOS timestamps from the source file and CRC-16 of
  the original bytes.
- Optional `1A 14` archive header record is written by default (`-n` omits).
- Directory input is recursive and encoded with `1A 1E` directory records and
  `1A 1F` pop markers. `-p` preserves relative path components for explicit
  file inputs as well.
- Filenames are uppercased and converted to 8.3 form when longer than 12
  characters.
- Method selection supports 2, 3, 4, 8, 9, 10 squashed (`-m10`), 10 crushed
  (`-m10c`) and 11 (`-m11`). Automatic mode encodes with methods 2, 3, 4 and
  10 squashed and keeps the smallest result.
- Method 3 uses real RLE encoding. Method 4 uses a generated frequency-based
  Huffman tree over the RLE-prefiltered stream (including an EOF leaf for
  empty data), with records laid out as described in section 7.
- Methods 8, 9, 10 and 11 use valid literal-only encoders for now; the streams
  decode correctly and can be round-tripped by `xarc_c.exe` and the format
  decoders, but they do not yet implement full LZ match search.

`xarc_c.exe <archive> /t` verifies all member CRCs by decoding internally
without writing output files, and prints each member's compression method.
