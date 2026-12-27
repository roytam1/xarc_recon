# xarc C89 reconstruction

`xarc.c` is a portable C89 reconstruction of the SEA XARC 7.12 ARC archive
unpacker, derived from the supplied OS/2 (`XARC.EXE.lst`) and DOS
(`XARC-DOS.EXE.lst`) IDA disassembly listings.

`gen_test_arc.c` is a standalone archive creator and deterministic test
archive generator. With no input files it creates a test archive containing
sample members for methods 2, 3, 4, 8, 9, 10 (both squashed and crushed) and
11 (distilled). With input files or directories it builds a general ARC/PAK
archive with selectable compression methods, timestamps, directory records and
optional header record.

Supported compression methods:

- method 2: stored (optionally garbled with `/g<password>`)
- method 3: packed (0x90 RLE escape)
- method 4: squeezed (static Huffman tree with 0x90 packed post-filter)
- method 8: crunched LZW with packed post-filter
- method 9: crunched LZW, non-packed
- method 10: squashed (SEA XARC LZSS with adaptive Huffman literals/lengths
  and static Huffman distances) or crushed (NoGate PAK adaptive
  dictionary/token code), both with packed post-filter
- method 11: distilled (NoGate PAK LZHUF-style static Huffman + LZSS, no packed
  post-filter)

Archive headers (0x14, 0x15, 0x20), directory entries (0x1E/0x1F), CRC-16
checking, `/o`, `/q`, `/g<password>`, `/t` archive integrity testing, path
and filename template arguments are handled.

## Build

With MinGW-w64 GCC (add `C:\msys64\mingw64\bin` to `PATH`):

```sh
mingw32-make
```

or directly:

```sh
gcc -std=c89 -pedantic -Wall -Wextra -O2 -o xarc_c.exe xarc.c
gcc -std=c89 -pedantic -Wall -Wextra -O2 -o gen_test_arc.exe gen_test_arc.c
```

MSVC6 compatibility was also verified:

```bat
call "C:\Program Files (x86)\Microsoft Visual Studio\VC98\Bin\VCVARS32.BAT"
cl /nologo /TC /W3 /c /Foxarc_c_msvc.obj xarc.c
link /nologo xarc_c_msvc.obj /out:xarc_c_msvc.exe
cl /nologo /TC /W3 /c /Fogen_test_arc_msvc.obj gen_test_arc.c
link /nologo gen_test_arc_msvc.obj /out:gen_test_arc_msvc.exe
```

## Usage

```text
xarc_c.exe <archive name> [/o] [/q] [/g<password>] [<path>] [<template>]
```

Options:

- `/o` overwrite existing extracted files without prompting
- `/q` quiet mode
- `/g<password>` decrypt a garbled archive (XOR password stream)
- `/t` test existing archive members: decompress to CRC check only, without
  extracting or creating output files

Examples:

```text
xarc_c.exe ARC.ARC /o outdir
xarc_c.exe ARCDOS.ARC /q /o outdir
xarc_c.exe ARC.ARC /t
xarc_c.exe ARCDOS.ARC /t /q
xarc_c.exe GSARC.ARC /t
xarc_c.exe ARC2PAK1.PAK /t
xarc_c.exe INTRECHO.PAK /t
```

## Archive creator / test archive generator

Deterministic test archive mode (backward compatible):

```text
gen_test_arc.exe [output.arc]
```

Default output is `xarc_test.arc`. The generated archive contains:

- `TEST2.BIN` method 2 stored
- `TEST3.BIN` method 3 packed
- `TEST4.BIN` method 4 squeezed + packed
- `TEST8.BIN` method 8 crunched + packed
- `TEST9.BIN` method 9 crunched
- `TEST10.BIN` method 10 squashed + packed
- `TEST10C.BIN` method 10 crushed + packed
- `TEST11.BIN` method 11 distilled

General archive creation:

```text
gen_test_arc.exe [options] <archive> <input> [<input> ...]
```

Inputs may be files or directories. Directories are added recursively with
ARC directory records (`0x1E`/`0x1F`); their files are stored under the input
directory name. Each member gets its file modification date/time and CRC-16.
Input names are converted to DOS-style uppercase 8.3 names when needed.

Options (`-` or `/` prefix):

- `-m2`, `-m3`, `-m4`, `-m8`, `-m9`, `-m10`, `-m10c`, `-m11`
  select the compression method; `-m10` is SEA squashed and `-m10c` is
  NoGate PAK crushed. The default automatic mode chooses the smallest result
  among methods 2, 3, 4 and 10 (squashed).
- `-p` / `--path` preserve relative directory paths for individual file
  inputs using directory records.
- `-n` / `--no-header` omit the optional `0x14` archive header record.
- `-o` / `--overwrite` overwrite an existing archive.
- `-q` / `--quiet` suppress per-file messages.
- `-h` / `--help` show command help.

The encoder uses real RLE for method 3 and a real static Huffman tree + RLE
for method 4. Methods 8, 9, 10 (squashed/crushed) and 11 currently use valid
literal-only streams compatible with the corresponding decoders; they are
intended for compatibility testing rather than strong LZ compression.

Examples:

```text
gen_test_arc.exe test.arc
xarc_c.exe test.arc /t
xarc_c.exe test.arc /o testout

gen_test_arc.exe -o app.arc src\main.c src\util.c
gen_test_arc.exe -o -m10c app.pak src\mydir
gen_test_arc.exe -o -m11 -n dist.pak release\setup.exe
```
