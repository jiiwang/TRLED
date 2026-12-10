TOP      := $(CURDIR)
MAKE_INC ?= $(TOP)/Make.inc
include $(MAKE_INC)

.PHONY: all lib simple trled test clean

all: lib
	$(MAKE) -C TEST TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" all

lib:
	$(MAKE) -C SRC TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" lib

simple: lib
	$(MAKE) -C TEST TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" simple

trled: lib
	$(MAKE) -C TEST TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" trled

test: lib
	$(MAKE) -C TEST TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" test

clean:
	rm -f $(TRLED)
	$(MAKE) -C SRC TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" clean
	$(MAKE) -C TEST TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" clean
