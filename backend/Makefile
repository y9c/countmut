# Makefile for the countmut C core (links the full htslib vendored as a git
# submodule, for BAM/CRAM support).
#
# Builds `countmut_core`, a binary that does all the counting.  Requires Lua 5.4.
# The full htslib is built from the vendored submodule (../htslib) and linked.
CC ?= cc
UNAME_S := $(shell uname -s)
LUA_PLAT := $(if $(filter Darwin,$(UNAME_S)),macosx,linux)
# Vendored Lua 5.4: the source is bundled at backend/lua/ and compiled into
# liblua.a, statically linked into countmut_core so the wheel is fully
# self-contained (no system liblua dependency on any host).
LUA_DIR ?= lua
LUA_CFLAGS := -I$(LUA_DIR)/src
LUA_LIBS := $(LUA_DIR)/src/liblua.a -lm -ldl
# Full htslib vendored as a git submodule (../htslib).  Override with HTSLIB_DIR,
# or fall back to pkg-config htslib when the submodule has not been populated.
HTSLIB_DIR ?= ../htslib
HAS_VENDOR_HTSLIB := $(wildcard $(HTSLIB_DIR)/Makefile)
ifneq ($(HAS_VENDOR_HTSLIB),)
  HTS_CFLAGS := -I$(HTSLIB_DIR) -I$(HTSLIB_DIR)/htslib
  HTS_LIBS   := $(HTSLIB_DIR)/libhts.a -lpthread -lz -lm -lbz2 -llzma -lcurl -lcrypto -ldeflate
  HTS_DEP    := htslib
else
  HTS_CFLAGS := $(shell pkg-config --cflags htslib 2>/dev/null || echo -I$(HTSLIB_DIR) -I$(HTSLIB_DIR)/htslib)
  HTS_LIBS   := $(shell pkg-config --libs htslib 2>/dev/null || echo $(HTSLIB_DIR)/libhts.a) -lpthread -lz -lm
  HTS_DEP    :=
endif
CFLAGS ?= -O3 -Wall -Wno-unused-result -pthread $(LUA_CFLAGS) $(HTS_CFLAGS)
OBJS	= bedidx.o countmut_expr.o countmut_core.o countmut_core_main.o
LIBS	= $(HTS_LIBS) $(LUA_LIBS)
PROG	= countmut_core

.PHONY: all clean asan htslib lua

all: $(HTS_DEP) lua $(PROG)

htslib:
	$(MAKE) -C $(HTSLIB_DIR)

lua:
	$(MAKE) -C $(LUA_DIR) $(LUA_PLAT) MYCFLAGS='-fPIC'

$(PROG): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $^ $(LIBS)

# AddressSanitizer + UBSan build for leak/UB auditing
asan:
	$(MAKE) clean
	$(MAKE) CFLAGS="-O1 -g -Wall -fsanitize=address,undefined -fno-omit-frame-pointer $(LUA_CFLAGS) $(HTS_CFLAGS)" LIBS="$(HTS_LIBS) -fsanitize=address,undefined $(LUA_LIBS)" $(PROG)

.c.o:
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(PROG) *.o