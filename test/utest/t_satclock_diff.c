/* Check the native differentiated model's clock sign without changing its
 * covariance. Include the implementation to reach the file-local residual. */
#include "../../src/rtkpos.c"
#include <assert.h>

void test_satclock_diff(void)
{
    static nav_t nav;
    obsd_t obs={0};
    uint8_t valid[2];
    prcopt_t opt=prcopt_default;
    const double rr[3]={6378137,0,0},rs[6]={26560000,0,0};
    double dts[2]={20E-9,1E-8},var=904,y[2],e[3],azel[2],freq[1],initial;
    int health=0;

    obs.sat=1;
    obs.code[0]=CODE_L1C;
    obs.time=gpst2time(2300,100000);
    obs.P[0]=20181869;
    obs.L[0]=obs.P[0]*FREQ1/CLIGHT;
    opt.nf=1;
    opt.ionoopt=IONOOPT_OFF;
    assert(zdres(0,&obs,1,rs,dts,&var,&health,&nav,rr,&opt,0,y,e,azel,freq,valid));
    initial=y[1];
    assert(zdres(1,&obs,1,rs,dts,&var,&health,&nav,rr,&opt,1,y,e,azel,freq,valid));
    assert(fabs(initial-y[1])<1E-5);
    /* Add b_dot*dT at the base epoch. The model residual uses +c*b,
     * so the rover-minus-base difference is -c*b_dot*dT. */
    dts[0]+=1E-8*0.01;
    assert(zdres(1,&obs,1,rs,dts,&var,&health,&nav,rr,&opt,1,y,e,azel,freq,valid));
    assert(fabs((initial-y[1])-(-0.0299792458))<1E-5);
    health=-1;
    assert(zdres(1,&obs,1,rs,dts,&var,&health,&nav,rr,&opt,1,y,e,azel,freq,valid));
    assert(y[0]==0&&y[1]==0);
}
