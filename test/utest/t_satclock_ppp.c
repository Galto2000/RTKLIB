/* Check native PPP code and phase residuals and observation covariance. */
#include "../../src/ppp.c"
#include <assert.h>

void test_satclock_ppp(void)
{
    static nav_t nav;
    static rtk_t rtk;
    obsd_t obs={0};
    const double rs[6]={26560000,0,0},dr[3]={0};
    double dts[2]={0},var=4,v[2],initial[2],R[4],initial_var[2],azel[2],*H;
    int health=0,exc=0,j;

    rtk.opt=prcopt_default;
    rtk.opt.nf=2;
    rtk.opt.ionoopt=IONOOPT_IFLC;
    rtk.opt.tropopt=TROPOPT_SAAS;
    rtk.opt.maxinno=0;
    rtk.nx=NX(&rtk.opt);
    rtk.x=calloc(rtk.nx,sizeof(double));
    H=calloc(2*rtk.nx,sizeof(double));
    assert(rtk.x&&H);
    rtk.x[0]=6378137;
    rtk.x[IB(1,0,&rtk.opt)]=1;
    rtk.ssat[0].vs=1;
    obs.sat=1;
    obs.time=gpst2time(2300,100000);
    obs.code[0]=CODE_L1C;
    obs.code[1]=CODE_L2W;
    obs.P[0]=obs.P[1]=20181869;
    obs.L[0]=obs.P[0]*FREQ1/CLIGHT;
    obs.L[1]=obs.P[1]*FREQ2/CLIGHT;
    assert(ppp_res(0,&obs,1,rs,dts,&var,&health,dr,&exc,&nav,rtk.x,&rtk,
                   v,H,R,azel)==2);
    for (j=0;j<2;j++) {
        initial[j]=v[j];
        initial_var[j]=R[3*j];
    }
    var=904;
    dts[0]=20E-9;
    assert(ppp_res(0,&obs,1,rs,dts,&var,&health,dr,&exc,&nav,rtk.x,&rtk,
                   v,H,R,azel)==2);
    for (j=0;j<2;j++) {
        assert(fabs(v[j]-initial[j]-5.99584916)<1E-5);
        assert(fabs(R[3*j]-initial_var[j]-900)<1E-8);
    }
    health=-1;
    assert(ppp_res(0,&obs,1,rs,dts,&var,&health,dr,&exc,&nav,rtk.x,&rtk,
                   v,H,R,azel)==0&&exc);
    free(rtk.x);
    free(H);
}
