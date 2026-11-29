#include "rtklib.h"
#include <cassert>
#include <cstdio>
#include <type_traits>

int main()
{
    static nav_t nav{};
    sat_state_t state{};
    gtime_t time{};
    static_assert(std::is_standard_layout<peph_t>::value, "SP3 C layout");
    static_assert(std::is_standard_layout<pclk_t>::value, "CLK C layout");
    assert(peph2pos_state(time, 1, &nav, 0, &state) == SAT_CLOCK_REJECTED);
    assert(satpos_state(time, time, 1, EPHOPT_BRDC, &nav, &state) ==
           SAT_CLOCK_REJECTED);
    satposs_state(time, nullptr, 0, &nav, EPHOPT_PREC, nullptr);
    auto fp = std::fopen("cpp.clk", "w");
    assert(fp);
    std::fprintf(fp, "%-60sRINEX VERSION / TYPE\n%-60sEND OF HEADER\n",
                 "     3.00           C                   G", "");
    std::fprintf(fp, "AS G01  2010 07 01 00 00  0.000000  1   %19.12E\n", 0.0);
    assert(std::fclose(fp) == 0);
    assert(readrnxc_grid("cpp.clk", &nav, 42, 30.0, nullptr, 0) == 1);
    assert(nav.pclk[0].clock_flags[0] == (PRECISE_CLK_KNOWN | PRECISE_CLK_PRESENT));
    assert(nav.pclk[0].clock_series[0] == 42 && nav.pclk[0].clock_interval[0] == 30.0);
    assert(nav.pclk[0].clk[0][0] == 0.0);
    freenav(&nav, 0x10);
    assert(std::remove("cpp.clk") == 0);
    std::printf("PASS C++ clock ABI peph_t=%zu pclk_t=%zu nav_t=%zu\n",
                sizeof(peph_t), sizeof(pclk_t), sizeof(nav_t));
}
