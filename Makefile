CC ?= cc
CXX ?= c++
AR ?= ar
PYTHON ?= python3
BUILD_DIR ?= build
PREFIX ?= /usr/local
CPPFLAGS += -Iinclude -Ivendor/nutrlan/include -DBLAS -DTRLAN_NO_SSTEP -D__CLK_CLOCK
CFLAGS ?= -O3 -g -std=gnu11
WARNINGS = -Wall -Wextra
ifeq ($(shell uname -s),Darwin)
LDLIBS ?= -framework Accelerate -lm
else
LDLIBS ?= -llapack -lblas -lm
endif

BACKEND = dsort2 dstqrb trlan trlaux trlcore restart trlmap trl_comm_none
BACKEND_OBJECTS = $(addprefix $(BUILD_DIR)/backend/,$(addsuffix .o,$(BACKEND)))
OBJECTS = $(BUILD_DIR)/trled.o $(BACKEND_OBJECTS)

.PHONY: all test sanitize clean install
all: $(BUILD_DIR)/libtrled.a $(BUILD_DIR)/trled $(BUILD_DIR)/trled_example

$(BUILD_DIR)/trled.o: src/trled.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) -MMD -MP -c $< -o $@

$(BUILD_DIR)/backend/%.o: vendor/nutrlan/src/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR)/libtrled.a: $(OBJECTS)
	$(AR) rcs $@ $^

$(BUILD_DIR)/trled: examples/matrix_market.c examples/mm_reader.c examples/mm_reader.h $(BUILD_DIR)/libtrled.a
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) examples/matrix_market.c examples/mm_reader.c $(BUILD_DIR)/libtrled.a $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD_DIR)/trled_example: examples/diagonal.c $(BUILD_DIR)/libtrled.a
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) $< $(BUILD_DIR)/libtrled.a $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD_DIR)/test_trled: tests/test_trled.c $(BUILD_DIR)/libtrled.a
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) $< $(BUILD_DIR)/libtrled.a $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD_DIR)/header_compat: tests/header_compat.cpp $(BUILD_DIR)/libtrled.a
	$(CXX) $(CPPFLAGS) -std=c++17 -Wall -Wextra $< $(BUILD_DIR)/libtrled.a $(LDFLAGS) $(LDLIBS) -o $@

$(BUILD_DIR)/trled-faults.o: src/trled.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) -Dmalloc=trled_test_malloc -Dcalloc=trled_test_calloc -Dfree=trled_test_free -MMD -MP -c $< -o $@

$(BUILD_DIR)/test_allocations: tests/test_allocations.c $(BUILD_DIR)/trled-faults.o $(BACKEND_OBJECTS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARNINGS) $^ $(LDFLAGS) $(LDLIBS) -o $@

test: $(BUILD_DIR)/test_trled $(BUILD_DIR)/trled $(BUILD_DIR)/header_compat $(BUILD_DIR)/test_allocations
	./$(BUILD_DIR)/test_trled
	./$(BUILD_DIR)/header_compat
	./$(BUILD_DIR)/test_allocations
	$(PYTHON) tests/test_cli.py ./$(BUILD_DIR)/trled

sanitize:
	$(MAKE) BUILD_DIR=build-sanitize CFLAGS="-O1 -g -std=gnu11 -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer" LDFLAGS="-fsanitize=address,undefined" test

install: $(BUILD_DIR)/libtrled.a $(BUILD_DIR)/trled
	install -d "$(DESTDIR)$(PREFIX)/include" "$(DESTDIR)$(PREFIX)/lib" "$(DESTDIR)$(PREFIX)/bin" "$(DESTDIR)$(PREFIX)/share/doc/TRLED"
	install -m 644 include/trled.h vendor/nutrlan/include/trlan.h "$(DESTDIR)$(PREFIX)/include/"
	install -m 644 $(BUILD_DIR)/libtrled.a "$(DESTDIR)$(PREFIX)/lib/"
	install -m 755 $(BUILD_DIR)/trled "$(DESTDIR)$(PREFIX)/bin/"
	install -m 644 NOTICE vendor/nutrlan/LICENSE "$(DESTDIR)$(PREFIX)/share/doc/TRLED/"

clean:
	rm -rf build build-sanitize

-include $(OBJECTS:.o=.d)
-include $(BUILD_DIR)/trled-faults.d
