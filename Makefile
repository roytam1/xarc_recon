CC = gcc
CFLAGS = -std=c89 -pedantic -Wall -Wextra -O2

all: xarc_c.exe gen_test_arc.exe

xarc_c.exe: xarc.c
	$(CC) $(CFLAGS) -o xarc_c.exe xarc.c

gen_test_arc.exe: gen_test_arc.c
	$(CC) $(CFLAGS) -o gen_test_arc.exe gen_test_arc.c
