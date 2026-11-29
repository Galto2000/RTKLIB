#include "precise_clock.h"
#include <assert.h>

/* The last G02 precise sample is held at transmission time, so its bias
 * and orbit are usable with no rate. Two receivers observe the same satellite. */
int main(int argc, char **argv)
{
    enum {NOBS=5, NEPOCH=14};
    const double date[]={2024,2,6,3,46,40};
    gtime_t teph=epoch2time(date);
    static nav_t nav;
    static peph_t precise[NEPOCH];
    eph_t broadcast[3]={{0}};
    obsd_t obs[NOBS]={0};
    sat_state_t states[NOBS];
    double rs[NOBS*6],dts[NOBS*2],var[NOBS];
    int i,svh[NOBS];
    sat_rate_status_t rates[NOBS];
    const int sat[]={2,1,2,3,4};

    assert(argc==2);
    nav.eph=broadcast;
    nav.n=3;
    for (i=0;i<nav.n;i++) {
        broadcast[i].sat=i==2?3:2;
        broadcast[i].toe=broadcast[i].toc=teph;
        broadcast[i].A=26560000.;
        broadcast[i].iode=26+i;
        broadcast[i].svh=5;
    }
    broadcast[0].toe=timeadd(teph,-60.0);
    broadcast[0].f0=1E-6;
    nav.peph=precise;
    nav.ne=NEPOCH;
    for (i=0;i<NEPOCH;i++) {
        precise[i].time=timeadd(teph,60.0*(i-(NEPOCH-1))-1.0);
        memset(precise[i].clock_flags,PRECISE_CLK_KNOWN,sizeof(precise[i].clock_flags));
        precise[i].pos[1][2]=26560000.0;
        precise[i].pos[1][3]=20E-9;
        precise[i].std[1][2]=2.0f;
        precise[i].clock_flags[1]|=PRECISE_CLK_PRESENT;
        precise[i].clock_series[1]=73;
    }
    for (i=0;i<NOBS;i++) {
        obs[i].sat=sat[i];
        obs[i].rcv=i==0?2:1;
        obs[i].time=timeadd(teph,0.125);
        if (i!=1) obs[i].P[0]=CLIGHT*0.125;
    }

    traceopen(argv[1]);
    tracelevel(4);
    satposs_arrays(teph,obs,NOBS,&nav,EPHOPT_PREC,rs,dts,var,svh,rates);
    assert(svh[0]==0&&fabs(dts[0]-20E-9)<1E-13&&rates[0]==SAT_RATE_UNAVAILABLE);
    assert(svh[1]==-1&&svh[3]==-1&&svh[4]==-1);
    satposs(teph,obs,NOBS,&nav,EPHOPT_PREC,rs,dts,var,svh);
    assert(svh[0]==-1&&rs[2]==0.0&&dts[0]==0.0);
    satposs_state(teph,obs,NOBS,&nav,EPHOPT_PREC,states);
    assert(states[0].status==SAT_CLOCK_BIAS&&states[0].source==SAT_CLOCK_SP3&&
           states[0].clock_series==73&&states[0].rate==SAT_RATE_UNAVAILABLE);
    assert(states[1].status==SAT_CLOCK_REJECTED&&states[3].status==SAT_CLOCK_REJECTED);
    traceclose();
    return 0;
}
