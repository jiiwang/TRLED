TOP ?= ..
MAKE_INC ?= $(TOP)/Make.inc
include $(MAKE_INC)

.PHONY: all lib clean

all: lib

lib: $(TRLED)

$(TRLED): $(OBJ)
	$(AR) $(ARFLAGS) $@ $(OBJ)

trled.o: trled.c
	$(CC) $(DEFS) $(OPT) $(DEBUG) $(INC) -MMD -MP -c $< -o $@

%.o: %.c
	$(CC) $(DEFS) $(OPT) $(INC) -MMD -MP -c $< -o $@

clean:
	rm -rf *.o *.d *.dSYM

-include $(OBJ:.o=.d)
