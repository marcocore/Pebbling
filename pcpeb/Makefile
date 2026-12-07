CC            ?= gcc
TARGET        ?= pcpeb
GFATOOLS_DIR  ?= ../libs/gfatools
GFATOOLS_LIB  := $(GFATOOLS_DIR)/libgfa1.a

CFLAGS        ?= -O2 -Wall -Wextra -std=c99
CPPFLAGS      += -I$(GFATOOLS_DIR)
LDLIBS        += -lz

SOURCES       := main.c pcpeb.c
OBJECTS       := $(SOURCES:.c=.o)
GFATOOLS_HEADERS := $(wildcard $(GFATOOLS_DIR)/*.h)

.PHONY: all clean distclean

all: $(TARGET)

$(GFATOOLS_LIB):
	@test -d "$(GFATOOLS_DIR)" || { \
		echo "Errore: directory gfatools non trovata: $(GFATOOLS_DIR)"; \
		echo "Clona https://github.com/lh3/gfatools oppure imposta GFATOOLS_DIR=/percorso/gfatools"; \
		exit 1; \
	}
	$(MAKE) -C "$(GFATOOLS_DIR)" libgfa1.a

$(TARGET): $(OBJECTS) $(GFATOOLS_LIB)
	$(CC) $(LDFLAGS) -o $@ $(OBJECTS) $(GFATOOLS_LIB) $(LDLIBS)

%.o: %.c $(GFATOOLS_HEADERS)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJECTS) $(TARGET)

distclean: clean
	$(MAKE) -C "$(GFATOOLS_DIR)" clean
