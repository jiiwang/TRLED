#include "trled.h"
#include <cstring>

static_assert(sizeof(((trl_info *)nullptr)->clk_tot) >= 8,
              "library consumers must use the wide timing ABI");

int main()
{
    trl_info info;
    trled_init_info(&info, 10, 0, 1, 0, 0, 0);
    if (info.stat != TRLED_SUCCESS) return 1;
    trled(nullptr, &info, 1, 10, 0, nullptr, nullptr, 10, 0, nullptr);
    return info.stat != TRLED_SUCCESS ||
           std::strcmp(trled_status_string(info.stat), "success");
}
