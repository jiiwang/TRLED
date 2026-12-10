TOP ?= ..
MAKE_INC ?= $(TOP)/Make.inc
include $(MAKE_INC)

TEST_OBJS = simple.o matrix_market.o mm_reader.o test_trled.o

.PHONY: all test clean

all: simple trled

$(TRLED):
	$(MAKE) -C $(TOP)/SRC TOP="$(TOP)" MAKE_INC="$(MAKE_INC)" lib

simple: simple.o $(TRLED)
	$(LOADER) $(OPT) $(DEBUG) simple.o $(TRLED) $(LIB) -o $@

trled: matrix_market.o mm_reader.o $(TRLED)
	$(LOADER) $(OPT) $(DEBUG) matrix_market.o mm_reader.o $(TRLED) $(LIB) -o $@

test_trled: test_trled.o $(TRLED)
	$(LOADER) $(OPT) $(DEBUG) test_trled.o $(TRLED) $(LIB) -o $@

%.o: %.c
	$(CC) $(DEFS) $(OPT) $(DEBUG) $(INC) -MMD -MP -c $< -o $@

test: test_trled
	./test_trled

clean:
	rm -rf *.o *.d *.dSYM simple trled test_trled error.txt LOG*

-include $(TEST_OBJS:.o=.d)
