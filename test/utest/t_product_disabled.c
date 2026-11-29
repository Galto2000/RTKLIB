#include <assert.h>
#include "rtklib.h"

/* The same compact mixed file must remain usable when GLONASS is disabled. */
int main(void)
{
    nav_t nav={0};
    assert(!satno(SYS_GLO,1));
    assert(readrnxc("fixtures/mixed-explicit.clk",&nav)==2);
    assert(nav.pclk[0].clock_flags[0]==(PRECISE_CLK_KNOWN|PRECISE_CLK_PRESENT));
    assert(nav.pclk[0].clk[0][0]==0.0);
    assert(!readrnxc("fixtures/disabled-only.clk",&nav)&&nav.nc==2);
    freenav(&nav,0x10);
    puts("PASS compact CLK with a disabled constellation");
    return 0;
}
