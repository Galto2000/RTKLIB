/* File-local relative-state and residual regressions, without PPP changes. */
#include "../../src/rtkpos.c"
#include <assert.h>

static rtk_t rtk;
static nav_t nav;

static void near(double x, double expected)
{
    assert(fabs(x-expected)<=64.0*DBL_EPSILON*fmax(1.0,fabs(expected)));
}

static void init_test_rtk(int nf, int iflc, int dynamics)
{
    prcopt_t opt=prcopt_default;
    opt.mode=PMODE_KINEMA;
    opt.modear=ARMODE_CONT;
    opt.nf=nf;
    opt.ionoopt=iflc?IONOOPT_IFLC:IONOOPT_OFF;
    opt.tropopt=TROPOPT_OFF;
    opt.dynamics=dynamics;
    opt.maxout=2;
    opt.minlock=3;
    opt.maxinno=0.0;
    opt.std[0]=2.0;
    opt.prn[0]=0.25;
    opt.prn[3]=opt.prn[4]=0.0;
    opt.thresslip=0.1;
    memset(&rtk,0xA5,sizeof(rtk));
    rtkinit(&rtk,&opt);
    assert(!rtk.amb_initialized[0][0]&&!rtk.gf_valid[0][0]);
}

static void pair(obsd_t *obs, int sat)
{
    const double tag[]={2024,2,6,3,46,40};
    const uint8_t codes[]={CODE_L1C,CODE_L2C,CODE_L5I};
    int i,j;
    memset(obs,0,2*sizeof(*obs));
    for (i=0;i<2;i++) {
        obs[i].time=epoch2time(tag);
        obs[i].sat=(uint8_t)sat;
        obs[i].rcv=(uint8_t)(i+1);
        for (j=0;j<3;j++) {
            obs[i].code[j]=codes[j];
            obs[i].L[j]=100.0;
            obs[i].P[j]=22000000.0;
        }
    }
}

static void derived_and_history(void)
{
    obsd_t obs[2];
    double x=1.0,c1,c2;

    pair(obs,3);
    assert(sdobs(obs,0,1,NFREQ,&x)==MEAS_VALID&&x==0.0);
    assert(sdobs(obs,0,1,0,&x)==MEAS_VALID&&x==0.0);
    obs[0].L[0]=103.0;
    assert(sdobs(obs,0,1,0,&x)==MEAS_VALID&&x==3.0);
    assert(phase_bias(obs,0,1,0,&nav,0,&x)==MEAS_VALID&&x==3.0);

    obs[0].P[0]=0.0;
    assert(phase_bias(obs,0,1,0,&nav,0,&x)==MEAS_MISSING);
    obs[0].P[0]=22000000.0; obs[1].P[0]=0.0;
    assert(sdobs(obs,0,1,NFREQ,&x)==MEAS_MISSING);
    obs[0].P[0]=0.0;
    assert(sdobs(obs,0,1,NFREQ,&x)==MEAS_MISSING);
    obs[0].P[0]=NAN;
    assert(sdobs(obs,0,1,NFREQ,&x)==MEAS_INVALID);
    obs[0].P[0]=DBL_MAX; obs[1].P[0]=-DBL_MAX;
    assert(sdobs(obs,0,1,NFREQ,&x)==MEAS_INVALID);
    pair(obs,3);
    obs[0].L[0]=0.0;
    assert(sdobs(obs,0,1,0,&x)==MEAS_MISSING);
    obs[0].L[0]=100.0; obs[1].L[0]=0.0;
    assert(sdobs(obs,0,1,0,&x)==MEAS_MISSING);
    obs[0].L[0]=INFINITY;
    assert(phase_bias(obs,0,1,0,&nav,0,&x)==MEAS_INVALID);
    pair(obs,3);
    obs[0].code[0]=CODE_NONE;
    assert(phase_bias(obs,0,1,0,&nav,0,&x)==MEAS_INVALID);
    assert(!iflc_coefficients(FREQ1,FREQ1,&c1,&c2));
    assert(!iflc_coefficients(NAN,FREQ2,&c1,&c2));
    assert(!iflc_coefficients(DBL_MAX,FREQ2,&c1,&c2));
    assert(!iflc_coefficients(FREQ1,0.0,&c1,&c2));

    pair(obs,3);
    obs[0].P[0]=CLIGHT+1.0; obs[1].P[0]=1.0;
    obs[0].L[0]=FREQ1+1.0; obs[1].L[0]=1.0;
    assert(phase_bias(obs,0,1,0,&nav,0,&x)==MEAS_VALID&&x==0.0);
    pair(obs,3);
    assert(phase_bias(obs,0,1,0,&nav,1,&x)==MEAS_VALID&&x==0.0);
    obs[0].L[1]+=1.0;
    assert(phase_bias(obs,0,1,0,&nav,1,&x)==MEAS_VALID);
    near(x,-CLIGHT*FREQ2/(FREQ1*FREQ1-FREQ2*FREQ2));
    obs[1].P[1]=0.0;
    assert(phase_bias(obs,0,1,0,&nav,1,&x)==MEAS_MISSING);
    obs[0].code[1]=CODE_L1C;
    assert(phase_bias(obs,0,1,0,&nav,1,&x)==MEAS_INVALID);

    init_test_rtk(3,0,0);
    pair(obs,3);
    assert(gfobs(obs,0,1,1,&nav,&x)==MEAS_VALID&&x==0.0);
    detslp_gf(&rtk,obs,0,1,&nav);
    assert(rtk.gf_valid[2][0]&&rtk.gf_valid[2][1]&&rtk.ssat[2].gf[0]==0.0);
    assert(!rtk.ssat[2].slip[0]);
    obs[0].L[1]=0.0; obs[0].L[2]+=1.0;
    detslp_gf(&rtk,obs,0,1,&nav);
    assert(rtk.ssat[2].gf[0]==0.0&&rtk.gf_valid[2][0]);
    assert(rtk.ssat[2].slip[2]&&!rtk.ssat[2].slip[1]);
    near(rtk.ssat[2].gf[1],-CLIGHT/FREQ5);
    memset(rtk.ssat[2].slip,0,sizeof(rtk.ssat[2].slip));
    obs[0].L[1]=101.0; obs[0].L[2]=NAN;
    detslp_gf(&rtk,obs,0,1,&nav);
    assert(rtk.ssat[2].slip[1]&&!rtk.ssat[2].slip[2]);
    near(rtk.ssat[2].gf[0],-CLIGHT/FREQ2);
    near(rtk.ssat[2].gf[1],-CLIGHT/FREQ5);
    memset(rtk.ssat[2].slip,0,sizeof(rtk.ssat[2].slip));
    pair(obs,3);
    detslp_gf(&rtk,obs,0,1,&nav);
    assert(rtk.ssat[2].slip[1]&&rtk.ssat[2].slip[2]&&rtk.ssat[2].gf[0]==0.0);
    rtkfree(&rtk);
    puts("PASS derived status, SF and IFLC bias, and independent GF history");
}

static void cleared(int sat)
{
    int k,ib=IB(sat,0,&rtk.opt);
    assert(!rtk.amb_initialized[sat-1][0]&&rtk.x[ib]==0.0);
    for (k=0;k<rtk.nx;k++) {
        assert(rtk.P[ib+k*rtk.nx]==0.0&&rtk.P[k+ib*rtk.nx]==0.0);
    }
}

static void lifecycle(void)
{
    const int sat[]={3,4},iu[]={0,2},ir[]={1,3};
    obsd_t obs[4];
    int ib,jb;

    init_test_rtk(1,0,0);
    pair(obs,3); pair(obs+2,4);
    ib=IB(3,0,&rtk.opt); jb=IB(4,0,&rtk.opt);
    obs[0].L[0]+=3.0; obs[2].P[0]=0.0;
    udbias(&rtk,4.0,obs,sat,iu,ir,2,&nav);
    assert(rtk.amb_initialized[2][0]&&rtk.x[ib]==3.0&&rtk.P[ib*(rtk.nx+1)]==4.0);
    cleared(4);
    obs[2].P[0]=NAN;
    udbias(&rtk,4.0,obs,sat,iu,ir,2,&nav);
    cleared(4);
    assert(rtk.P[ib*(rtk.nx+1)]==4.25);
    rtk.ssat[2].outc[0]=0;
    obs[0].P[0]=0.0; obs[2].P[0]=22000000.0;
    udbias(&rtk,4.0,obs,sat,iu,ir,2,&nav);
    assert(rtk.amb_initialized[2][0]&&rtk.x[ib]==3.0);
    assert(rtk.amb_initialized[3][0]&&rtk.x[jb]==0.0&&rtk.P[jb*(rtk.nx+1)]==4.0);

    /* The zero state contributes to a two-satellite gauge correction.
     * An offset of -3 moves G03 to exactly zero without clearing its flag. */
    obs[0].P[0]=22000000.0; obs[0].L[0]=100.0; obs[2].L[0]=97.0;
    rtk.ssat[2].outc[0]=rtk.ssat[3].outc[0]=0;
    udbias(&rtk,0.0,obs,sat,iu,ir,2,&nav);
    assert(rtk.x[ib]==0.0&&rtk.x[jb]==-3.0&&rtk.amb_initialized[2][0]);

    rtk.P[ib+jb*rtk.nx]=rtk.P[jb+ib*rtk.nx]=0.5;
    obs[0].LLI[0]=1; obs[0].P[0]=0.0;
    udbias(&rtk,4.0,obs,sat,iu,ir,1,&nav);
    cleared(3);
    assert(rtk.ssat[2].lock[0]==-rtk.opt.minlock);
    init_ambiguity(&rtk,3,0,0.0,4.0,1);
    rtk.ssat[2].outc[0]=rtk.opt.maxout;
    udbias(&rtk,0.0,obs,sat,iu,ir,0,&nav);
    cleared(3);
    init_ambiguity(&rtk,3,0,0.0,4.0,1);
    rtk.opt.modear=ARMODE_INST;
    udbias(&rtk,0.0,obs,sat,iu,ir,0,&nav);
    cleared(3);
    rtkfree(&rtk);

    init_test_rtk(2,1,0);
    pair(obs,3);
    udbias(&rtk,0.0,obs,sat,iu,ir,1,&nav);
    assert(rtk.amb_initialized[2][0]&&!rtk.amb_initialized[2][1]);
    assert(rtk.x[IB(3,0,&rtk.opt)]==0.0);
    obs[1].LLI[1]=1; obs[1].P[1]=0.0;
    udbias(&rtk,0.0,obs,sat,iu,ir,1,&nav);
    cleared(3);
    rtkfree(&rtk);
    puts("PASS ambiguity initialization, retention, offsets, process noise and resets");
}

static void filters_and_dynamics(void)
{
    const uint8_t mask[]={1,1};
    const double H[]={1.0,1.0},innovation=14.0,R=1.0;
    double x[]={0.0,2.0},P[]={4.0,0.0,0.0,9.0};
    double *hr,step;
    int i,ib,jb,n;

    assert(!filter_mask(x,P,H,&innovation,&R,2,1,mask));
    near(x[0],4.0); near(x[1],11.0);
    near(P[0],20.0/7.0); near(P[1],-18.0/7.0);
    near(P[2],-18.0/7.0); near(P[3],45.0/14.0);
    x[0]=0.0; x[1]=2.0;
    P[0]=4.0; P[1]=P[2]=0.0; P[3]=9.0;
    assert(!filter(x,P,H,&innovation,&R,2,1));
    near(x[0],0.0); near(x[1],14.6);
    near(P[0],4.0); near(P[1],0.0); near(P[2],0.0); near(P[3],0.9);

    init_test_rtk(1,0,1);
    n=rtk.nx; ib=IB(2,0,&rtk.opt); jb=IB(3,0,&rtk.opt);
    hr=zeros(n,1); hr[ib]=hr[jb]=1.0;
    init_ambiguity(&rtk,2,0,0.0,1.0,1);
    /* A positive covariance alone is insufficient to select a state. */
    rtk.P[jb*(n+1)]=2.0;
    step=6.0;
    assert(!filter_relative(&rtk,rtk.x,rtk.P,hr,&step,&R,1));
    assert(rtk.x[ib]==3.0&&rtk.x[jb]==0.0&&rtk.P[jb*(n+1)]==2.0);
    rtk.P[ib*(n+1)]=1.0;
    step=-6.0;
    assert(!filter_relative(&rtk,rtk.x,rtk.P,hr,&step,&R,1));
    assert(rtk.x[ib]==0.0&&rtk.amb_initialized[1][0]);
    assert(!relative_state_active(&rtk,rtk.x,rtk.P,jb));
    rtk.P[ib*(n+1)]=NAN;
    assert(!relative_state_active(&rtk,rtk.x,rtk.P,ib)&&rtk.amb_initialized[1][0]);

    for (i=0;i<9;i++) initx(&rtk,i==0?6378137.0:1.0,1.0,i);
    init_ambiguity(&rtk,2,0,0.0,1.0,1);
    rtk.P[3+ib*n]=NAN;
    assert(filter_relative(&rtk,rtk.x,rtk.P,hr,&step,&R,1)!=0);
    udpos(&rtk,2.0);
    assert(rtk.x[0]==6378137.0&&rtk.x[ib]==0.0&&rtk.amb_initialized[1][0]);
    rtk.P[3+ib*n]=rtk.P[ib+3*n]=0.25;
    udpos(&rtk,2.0);
    assert(rtk.x[0]==6378141.0&&rtk.x[ib]==0.0);
    near(rtk.P[ib*n],0.5); near(rtk.P[ib],0.5);
    assert(rtk.amb_initialized[1][0]);
    /* An omitted acceleration row must not map F into the first bias. */
    initx(&rtk,0.0,1.0,8);
    init_ambiguity(&rtk,2,0,5.0,1.0,1);
    udpos(&rtk,2.0);
    assert(rtk.x[0]==6378141.0&&rtk.x[8]==0.0&&rtk.x[ib]==5.0);
    free(hr);
    rtkfree(&rtk);
    puts("PASS analytical masked Kalman posterior, legacy filter and dynamic selection");
}

static void eligibility_and_hold(void)
{
    const int sat[]={1,2,3},iu[]={0,1,2},ir[]={3,4,5};
    const double y[12]={0.0};
    double los[18]={0.0},azel[]={0,.9,0,.7,0,.5,0,.9,0,.7,0,.5};
    double freq[]={FREQ1,FREQ1,FREQ1,FREQ1,FREQ1,FREQ1};
    double v[8],R[64],*xa;
    uint8_t valid[12];
    int i,n,flags[8],ix[6],ib,jb;

    init_test_rtk(1,0,0);
    rtk.x[0]=rtk.rb[0]=6378137.0;
    for (i=0;i<3;i++) {
        rtk.ssat[i].sys=SYS_GPS;
        rtk.ssat[i].azel[1]=azel[i*2+1];
        rtk.ssat[i].half[0]=1;
        rtk.ssat[i].lock[0]=1;
    }
    init_ambiguity(&rtk,2,0,0.0,4.0,1);
    init_ambiguity(&rtk,3,0,0.0,4.0,1);
    ib=IB(2,0,&rtk.opt); jb=IB(3,0,&rtk.opt);
    memset(valid,MEAS_VALID,sizeof(valid));
    n=ddres(&rtk,&nav,0.0,rtk.x,rtk.P,sat,y,valid,los,azel,freq,iu,ir,3,v,NULL,R,flags);
    assert(n==3&&flags[0]==((2<<16)|(3<<8))&&v[0]==0.0);
    assert((flags[1]>>16)==1&&((flags[1]>>4)&1)==1&&((flags[2]>>16)==1));
    valid[3]=MEAS_MISSING; /* G02 has phase, while rover code is absent. */
    n=ddres(&rtk,&nav,0.0,rtk.x,rtk.P,sat,y,valid,los,azel,freq,iu,ir,3,v,NULL,R,flags);
    assert(n==2&&flags[0]==((2<<16)|(3<<8))&&rtk.amb_initialized[1][0]);
    assert(ddidx(&rtk,ix)==1&&ix[0]==ib&&ix[1]==jb);
    xa=zeros(rtk.nx,1);
    xa[ib]=1.0;
    holdamb(&rtk,xa);
    assert(rtk.ssat[1].fix[0]==3&&rtk.ssat[2].fix[0]==3);
    near(rtk.x[ib],4.0/(8.0+VAR_HOLDAMB));
    near(rtk.x[jb],-4.0/(8.0+VAR_HOLDAMB));
    assert(rtk.amb_initialized[1][0]&&rtk.amb_initialized[2][0]);
    free(xa);
    rtkfree(&rtk);
    puts("PASS zero ambiguity eligibility, phase reference, independent code and holding");
}

static void residuals(void)
{
    const double azel[]={0.0,1.0},dant[NFREQ]={0},r=CLIGHT;
    obsd_t obs[2];
    double y[4]={0.0},freq=0.0,x;
    uint8_t valid[4]={0};
    prcopt_t opt=prcopt_default;

    opt.nf=1;
    opt.ionoopt=IONOOPT_OFF;
    pair(obs,3);
    obs[0].L[0]=obs[1].L[0]=FREQ1;
    obs[0].P[0]=obs[1].P[0]=r;
    zdres_sat(0,r,obs,&nav,azel,dant,&opt,y,&freq,valid);
    zdres_sat(1,r,obs+1,&nav,azel,dant,&opt,y+2,&freq,valid+2);
    assert(y[0]==0.0&&y[1]==0.0&&y[2]==0.0&&y[3]==0.0);
    assert(validobs(0,1,0,1,valid)&&validobs(0,1,1,1,valid));
    obs[0].L[0]=0.0;
    zdres_sat(0,r,obs,&nav,azel,dant,&opt,y,&freq,valid);
    assert(valid[0]==MEAS_MISSING&&valid[1]==MEAS_VALID&&!validobs(0,1,1,1,valid));
    obs[0].L[0]=NAN;
    zdres_sat(0,r,obs,&nav,azel,dant,&opt,y,&freq,valid);
    assert(valid[0]==MEAS_INVALID&&!validobs(0,1,0,1,valid));
    opt.nf=2;
    opt.ionoopt=IONOOPT_IFLC;
    obs[0].L[0]=FREQ1; obs[0].L[1]=FREQ2; obs[0].P[1]=r;
    zdres_sat(0,r,obs,&nav,azel,dant,&opt,y,&freq,valid);
    assert(valid[0]==MEAS_VALID&&valid[1]==MEAS_VALID&&freq==1.0);
    obs[0].code[1]=CODE_L1C;
    zdres_sat(0,r,obs,&nav,azel,dant,&opt,y,&freq,valid);
    assert(valid[0]==MEAS_INVALID&&valid[1]==MEAS_INVALID);
    assert(interpolate_residual(1,-1,2,-2,MEAS_VALID,MEAS_VALID,&x)==MEAS_VALID&&x==0.0);
    assert(interpolate_residual(1,-1,0,2,MEAS_VALID,MEAS_VALID,&x)==MEAS_VALID&&x==1.0);
    assert(interpolate_residual(1,-1,0,0,MEAS_VALID,MEAS_VALID,&x)==MEAS_VALID&&x==0.0);
    assert(interpolate_residual(1,-1,0,0,MEAS_VALID,MEAS_MISSING,&x)==MEAS_MISSING);
    assert(interpolate_residual(1,-1,0,0,MEAS_MISSING,MEAS_INVALID,&x)==MEAS_INVALID);
    assert(interpolate_residual(1,1,0,0,MEAS_VALID,MEAS_VALID,&x)==MEAS_INVALID);
    assert(interpolate_residual(1,-2,DBL_MAX,0,MEAS_VALID,MEAS_VALID,&x)==MEAS_INVALID);
    puts("PASS independent UD and interpolation validity");
}

static void interpolation_path(void)
{
    obsd_t obs[2];
    eph_t eph={0};
    gtime_t target;
    double rs[6],dts[2],var,yb[2],y[2],e[3],azel[2],freq;
    int svh;
    uint8_t vb[2],valid[2];

    init_test_rtk(1,0,0);
    pair(obs,3);
    obs[0].rcv=obs[1].rcv=2;
    target=timeadd(obs[0].time,1.0);
    obs[1].time=timeadd(obs[0].time,2.0);
    rtk.rb[0]=6378137.0;
    rtk.opt.sateph=EPHOPT_BRDC;
    rtk.opt.maxtdiff=2.0;
    eph.sat=3; eph.toe=eph.toc=target; eph.A=26560000.0;
    eph.OMG0=0.0; /* zero toes puts the satellite nearly overhead */
    nav.eph=&eph; nav.n=1;
    satposs_arrays(target,obs,1,&nav,EPHOPT_BRDC,rs,dts,&var,&svh,NULL);
    assert(zdres(1,obs,1,rs,dts,&var,&svh,&nav,rtk.rb,&rtk.opt,1,yb,e,azel,&freq,vb));
    assert(vb[0]==MEAS_VALID&&vb[1]==MEAS_VALID);
    assert(intpres(obs[0].time,obs,1,&nav,&rtk,yb,vb)==0.0); /* seed cache */
    y[0]=-yb[0]; y[1]=-yb[1];
    valid[0]=valid[1]=MEAS_VALID;
    assert(fabs(intpres(target,obs+1,1,&nav,&rtk,y,valid))==1.0);
    assert(valid[0]==MEAS_VALID&&valid[1]==MEAS_VALID&&y[0]==0.0&&y[1]==0.0);

    obs[0].L[0]=0.0; /* Re-seed with an available code and missing phase. */
    assert(intpres(obs[0].time,obs,1,&nav,&rtk,y,valid)==0.0);
    valid[0]=MEAS_VALID; valid[1]=MEAS_INVALID;
    assert(fabs(intpres(target,obs+1,1,&nav,&rtk,y,valid))==1.0);
    assert(valid[0]==MEAS_MISSING&&valid[1]==MEAS_INVALID);
    nav.eph=NULL; nav.n=0;
    rtkfree(&rtk);
    puts("PASS end-to-end base residual interpolation validity");
}

int main(void)
{
    derived_and_history();
    lifecycle();
    filters_and_dynamics();
    eligibility_and_hold();
    residuals();
    interpolation_path();
    return 0;
}
