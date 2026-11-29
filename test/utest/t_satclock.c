/* Satellite clock parser, state, and estimator regression. Expectations are
 * evaluated independently of RTKLIB's clock and positioning routines. */
#include "../../src/pntpos.c"

#define CHECK(x) do { if (!(x)) { \
    fprintf(stderr,"FAIL %s:%d: %s\n",__func__,__LINE__,#x); exit(1); \
} } while (0)
#define NEAR(x,y,tol) CHECK(fabs((x)-(y))<=(tol))
#define PRESENT (PRECISE_CLK_KNOWN|PRECISE_CLK_PRESENT)
#define BIAS_TOL 2E-13           /* <0.060 mm in range */
#define RATE_TOL 5E-13           /* <0.150 mm/s in range rate */
#define REL_RATE_TOL 2E-13       /* see analytic sweep evidence in report 003 */

static nav_t nav;
static peph_t orbit[11];
static pclk_t clocks[3];
static eph_t eph[12];
static geph_t glo;
static seph_t sbas;
static gtime_t epoch;

static void fixtures(void)
{
    int i,k;

    epoch=gpst2time(2300,100000);
    memset(&nav,0,sizeof(nav));
    memset(orbit,0,sizeof(orbit));
    memset(clocks,0,sizeof(clocks));
    memset(eph,0,sizeof(eph));
    memset(&glo,0,sizeof(glo));
    memset(&sbas,0,sizeof(sbas));
    nav.eph=eph;
    nav.n=2;
    for (i=0;i<12;i++) {
        eph[i].A=26560000;
        eph[i].toe=eph[i].toc=epoch;
        eph[i].toes=100000;
        eph[i].i0=0.95;
        eph[i].sat=satno(SYS_GPS,i+1);
    }
    nav.peph=orbit;
    nav.ne=11;
    for (i=0;i<nav.ne;i++) {
        orbit[i].time=timeadd(epoch,60.0*(i-5));
        memset(orbit[i].clock_flags,PRECISE_CLK_KNOWN,sizeof(orbit[i].clock_flags));
        for (k=0;k<12;k++) {
            orbit[i].pos[k][2]=26560000;
            orbit[i].std[k][2]=2;
        }
    }
}

static obsd_t observation(int sat, double offset)
{
    obsd_t obs={0};
    obs.time=timeadd(epoch,0.125+offset);
    obs.sat=(uint8_t)sat;
    obs.P[0]=CLIGHT*0.125;
    obs.code[0]=CODE_L1C;
    obs.rcv=1;
    return obs;
}

static void set_sp3(int i, int k, double bias)
{
    orbit[i].clock_flags[k]=PRESENT;
    orbit[i].clock_series[k]=1;
    orbit[i].pos[k][3]=bias;
}

static void set_clk(int i, int k, double dt, double bias)
{
    clocks[i].time=timeadd(epoch,dt);
    clocks[i].clock_flags[k]=PRESENT;
    clocks[i].clock_series[k]=1;
    clocks[i].clk[k][0]=bias;
}

static void broadcast_zeros(void)
{
    obsd_t obs[2],swap;
    sat_state_t states[2];
    int i;

    fixtures();
    obs[0]=observation(1,0);
    obs[1]=observation(2,0);
    for (i=0;i<4;i++) {
        satposs_state(epoch,obs,2,&nav,EPHOPT_BRDC,states);
        CHECK(states[0].status==SAT_CLOCK_BIAS&&states[1].status==SAT_CLOCK_BIAS);
        CHECK(states[0].rate==SAT_RATE_COMPLETE&&states[1].rate==SAT_RATE_COMPLETE);
        CHECK(states[0].source==SAT_CLOCK_BROADCAST&&states[1].source==SAT_CLOCK_BROADCAST);
        NEAR(states[0].dts[0],eph[obs[0].sat-1].f0,BIAS_TOL);
        NEAR(states[1].dts[0],eph[obs[1].sat-1].f0,BIAS_TOL);
        CHECK(states[0].dts[1]==0&&states[1].dts[1]==0);
        NEAR(states[0].var,5.76,1E-8);
        NEAR(states[1].var,5.76,1E-8);
        if (i==0) eph[0].f0=3316.024E-9;
        if (i==1) {swap=obs[0];obs[0]=obs[1];obs[1]=swap;}
        if (i==2) eph[1].f0=6632.048E-9;
    }
    eph[1].f1=ldexp(1.0,-20);
    eph[1].f0=-0.125*eph[1].f1;
    eph[1].toc=timeadd(epoch,-0.125);
    satposs_state(epoch,obs,2,&nav,EPHOPT_BRDC,states);
    NEAR(states[0].dts[0],0,BIAS_TOL);
    NEAR(states[0].dts[1],ldexp(1.0,-20),RATE_TOL);
    NEAR(states[0].var,5.76,1E-8);
}

static void precise_policy(void)
{
    sat_state_t s;
    obsd_t obs;
    double rs[6],dt[2],var;
    int svh,i;

    fixtures();
    obs=observation(1,0);
    CHECK(satpos_state(epoch,epoch,1,EPHOPT_PREC,&nav,&s)==SAT_CLOCK_ORBIT_ONLY);
    CHECK(s.source==SAT_CLOCK_NONE&&s.rate==SAT_RATE_UNAVAILABLE);
    NEAR(s.var,4.0,1E-8);
    for (i=0;i<11;i++) set_sp3(i,0,(i-5)*1E-9);
    orbit[6].std[0][3]=2E-9f;
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_SP3&&s.rate==SAT_RATE_COMPLETE&&s.clock_series==1);
    NEAR(s.var,4.3963771664547272,1E-6);
    NEAR(s.dts[0],0.5E-9,BIAS_TOL);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BIAS);
    NEAR(s.dts[0],0,BIAS_TOL);
    NEAR(s.dts[1],1E-9/60,RATE_TOL);

    nav.nc=3;
    nav.pclk=clocks;
    set_clk(0,0,-1,-1E-6);
    set_clk(1,0,1,1E-6);
    set_clk(2,0,14,1E-6);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_CLK&&s.rate==SAT_RATE_COMPLETE);
    NEAR(s.dts[0],0,BIAS_TOL);
    NEAR(s.dts[1],1E-6,RATE_TOL);
    NEAR(s.var,4.000001,1E-10);
    CHECK(peph2pos_state(timeadd(epoch,1),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.rate==SAT_RATE_COMPLETE);
    NEAR(s.dts[1],0,RATE_TOL); /* right derivative on irregular grid */
    clocks[2].clock_flags[0]=PRECISE_CLK_KNOWN;
    clocks[2].clock_series[0]=0;
    CHECK(peph2pos_state(timeadd(epoch,1),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    NEAR(s.dts[1],1E-6,RATE_TOL); /* only left derivative */
    clocks[0].clock_flags[0]=PRECISE_CLK_KNOWN;
    clocks[0].clock_series[0]=0;
    CHECK(peph2pos_state(timeadd(epoch,1),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.rate==SAT_RATE_UNAVAILABLE);
    NEAR(s.dts[0],1E-6,BIAS_TOL);
    CHECK(!satpos(timeadd(epoch,1),epoch,1,EPHOPT_PREC,&nav,rs,dt,&var,&svh));
    CHECK(svh==-1&&dt[0]==0&&dt[1]==0&&var==0&&rs[2]==0);
    CHECK(!peph2pos(timeadd(epoch,1),1,&nav,0,rs,dt,&var));
    obs=observation(1,1);
    satposs_state(epoch,&obs,1,&nav,EPHOPT_PREC,&s);
    CHECK(s.status==SAT_CLOCK_BIAS&&s.rate==SAT_RATE_UNAVAILABLE);
    satposs(epoch,&obs,1,&nav,EPHOPT_PREC,rs,dt,&var,&svh);
    CHECK(svh==-1);

    set_clk(2,0,14,1E-6);
    clocks[2].std[0][0]=2E-9f;
    CHECK(peph2pos_state(timeadd(epoch,134),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.rate==SAT_RATE_UNAVAILABLE);
    NEAR(s.var,4.5178024513347271,1E-6);
    CHECK(peph2pos_state(timeadd(epoch,914),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_CLK&&s.rate==SAT_RATE_UNAVAILABLE);
    CHECK(peph2pos_state(timeadd(epoch,914.01),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_SP3);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_REJECTED);
    CHECK(s.svh==-1&&s.rs[2]==0);

    set_clk(0,0,-1,-1E-6);
    clocks[1].clock_flags[0]|=PRECISE_CLK_BREAK_BEFORE;
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_REJECTED);
    clocks[1].clock_flags[0]=0;
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BAD_METADATA);
    CHECK(s.svh==-1);
    clocks[1].clock_flags[0]=PRESENT;
    clocks[1].clock_series[0]=0;
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BAD_METADATA);
    nav.nc=0;
    orbit[5].clock_flags[0]=0;
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BAD_METADATA);
    orbit[5].pos[0][3]=0;
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BAD_METADATA);
}

static void fallback(void)
{
    const double bias=1.9801709377384273E-6;
    const double rate=1.9832179395218563E-10;
    obsd_t obs[2],swap;
    sat_state_t s[2];
    int i;
    prcopt_t opt=prcopt_default;

    fixtures();
    obs[0]=observation(1,0);
    obs[1]=observation(2,bias);
    for (i=0;i<11;i++) set_sp3(i,0,0);
    eph[1].f0=2E-6;
    eph[1].f1=2E-10;
    eph[1].e=0.01;
    eph[1].M0=PI/3.0-0.01*sin(PI/3.0);
    eph[1].tgd[0]=5E-7;
    eph[1].svh=1;
    satposs_state(epoch,obs,2,&nav,EPHOPT_PREC,s);
    CHECK(s[0].source==SAT_CLOCK_SP3&&s[1].source==SAT_CLOCK_BROADCAST);
    CHECK(s[1].status==SAT_CLOCK_BIAS&&s[1].rate==SAT_RATE_COMPLETE&&s[1].svh==1);
    NEAR(timediff(s[1].time,epoch),0,2E-12);
    NEAR(s[1].dts[0],bias,BIAS_TOL);
    NEAR(s[1].dts[1],rate,RATE_TOL);
    NEAR(s[1].rs[2],26560000,1E-5);
    NEAR(s[0].var,4,1E-8);
    NEAR(s[1].var,904,1E-8);
    printf("FALLBACK epoch_delta=%.12g fixed_residual=%.12g bias=%.16g rate=%.16g variance=%.9g health=%d\n",
           timediff(s[1].time,epoch),timediff(timeadd(obs[1].time,-0.125),s[1].time)-s[1].dts[0],
           s[1].dts[0],s[1].dts[1],s[1].var,s[1].svh);
    CHECK(satexclude(2,s[1].var,s[1].svh,NULL));
    opt.exsats[1]=2;
    CHECK(!satexclude(2,s[1].var,s[1].svh,&opt));
    swap=obs[0];obs[0]=obs[1];obs[1]=swap;
    satposs_state(epoch,obs,2,&nav,EPHOPT_PREC,s);
    NEAR(s[0].var,904,1E-8);
    NEAR(s[1].var,4,1E-8);
    nav.n=1;
    satposs_state(epoch,obs,2,&nav,EPHOPT_PREC,s);
    CHECK(s[0].status==SAT_CLOCK_REJECTED);
    nav.n=2;
    nav.ne=10;
    satposs_state(epoch,obs,2,&nav,EPHOPT_PREC,s);
    CHECK(s[0].status==SAT_CLOCK_REJECTED);
    nav.ne=11;
    eph[1].f1=0.8; /* deliberately nonphysical: 4 fixed-point updates are insufficient */
    satposs_state(epoch,obs,2,&nav,EPHOPT_PREC,s);
    CHECK(s[0].status==SAT_CLOCK_REJECTED&&s[0].svh==-1);
}

static void fallback_transition(void)
{
    const double bias=1.9801709377384273E-6;
    obsd_t obs;
    sat_state_t s;
    int i;

    fixtures();
    /* The seed is just left of t=0 with an unavailable left SP3 bracket.
     * Full broadcast relativity moves t to the right; SP3 then takes priority. */
    eph[0].f0=2E-6;
    eph[0].e=0.01;
    eph[0].M0=PI/3.0-0.01*sin(PI/3.0);
    obs=observation(1,1.99E-6);
    for (i=5;i<11;i++) set_sp3(i,0,bias);
    satposs_state(epoch,&obs,1,&nav,EPHOPT_PREC,&s);
    CHECK(s.source==SAT_CLOCK_SP3&&s.status==SAT_CLOCK_BIAS);
    NEAR(timediff(s.time,epoch),1.99E-6-bias,2E-12);
    for (i=5;i<11;i++) set_sp3(i,0,3E-6);
    satposs_state(epoch,&obs,1,&nav,EPHOPT_PREC,&s);
    CHECK(s.status==SAT_CLOCK_REJECTED); /* candidate crosses back into the gap */
}

static void constellation_clocks(void)
{
    const int systems[]={SYS_GPS,SYS_GAL,SYS_QZS,SYS_CMP,SYS_CMP,SYS_IRN,SYS_GLO,SYS_SBS};
    const int prn[]={1,1,193,1,12,1,1,120};
    const double bias[]={1.9801709377384273E-6,1.980170939186058E-6,
        1.9801709377384273E-6,1.980170939186058E-6,1.980170939186058E-6,
        1.9801709377384273E-6,-1.994E-6,1.994E-6};
    sat_state_t s;
    obsd_t obs;
    int i,j,k;
    double rate,dt;

    for (i=0;i<8;i++) {
        fixtures();
        k=satno(systems[i],prn[i]);
        CHECK(k>0);
        eph[0].sat=glo.sat=sbas.sat=k;
        eph[0].code=1<<9; /* Galileo I/NAV valid after toe */
        nav.geph=&glo;
        nav.seph=&sbas;
        nav.ng=nav.ns=1;
        dt=i>=6?20:0;
        glo.toe=sbas.t0=timeadd(epoch,-dt);
        glo.pos[0]=sbas.pos[0]=26560000;
        glo.vel[1]=sbas.vel[1]=2500;
        glo.taun=2E-6;
        glo.gamn=3E-10;
        sbas.af0=2E-6;
        sbas.af1=-3E-10;
        eph[0].f0=2E-6;
        eph[0].f1=2E-10;
        eph[0].e=0.01;
        eph[0].M0=PI/3.0-0.01*sin(PI/3.0);
        rate=i<6?1.9832179395218563E-10:i==6?3E-10:-3E-10;
        CHECK(satpos_state(epoch,timeadd(epoch,1),k,EPHOPT_BRDC,&nav,&s)==SAT_CLOCK_BIAS);
        NEAR(s.dts[0],bias[i],BIAS_TOL);
        NEAR(s.dts[1],rate,RATE_TOL);
        for (j=0;j<11;j++) {
            orbit[j].pos[k-1][2]=26560000;
            orbit[j].std[k-1][2]=2;
        }
        obs=observation(k,bias[i]);
        satposs_state(timeadd(epoch,1),&obs,1,&nav,EPHOPT_PREC,&s);
        CHECK(s.status==SAT_CLOCK_BIAS&&s.source==SAT_CLOCK_BROADCAST);
        NEAR(s.dts[0],bias[i],BIAS_TOL);
        NEAR(s.dts[1],rate,RATE_TOL);
        NEAR(s.var,904,1E-8);
    }
}

static void augmented_clocks(void)
{
    sat_state_t s;
    ssr_t *ssr;
    sbssatp_t *corr;

    fixtures();
    eph[0].f0=20E-9;
    corr=nav.sbssat.sat;
    nav.sbssat.nsat=1;
    corr->sat=1;
    corr->lcorr.t0=corr->fcorr.t0=epoch;
    corr->lcorr.daf0=-20E-9;
    corr->lcorr.daf1=5E-10;
    corr->fcorr.udre=1;
    CHECK(satpos_state(epoch,epoch,1,EPHOPT_SBAS,&nav,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_SBAS&&s.rate==SAT_RATE_AUGMENTED);
    NEAR(s.dts[0],0,BIAS_TOL);
    CHECK(s.dts[1]==0);
    NEAR(s.var,0.052,1E-8);

    ssr=nav.ssr;
    ssr->t0[0]=ssr->t0[1]=epoch;
    /* SSR uses -2·r·v/c² with the inherited forward velocity even for
     * a circular orbit, so test zero cancellation to its finite-step budget. */
    ssr->dclk[0]=-5.99584916;
    ssr->dclk[1]=1E-3;
    CHECK(satpos_state(epoch,epoch,1,EPHOPT_SSRAPC,&nav,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_SSR_APC&&s.rate==SAT_RATE_AUGMENTED);
    NEAR(s.dts[0],0,BIAS_TOL);
    CHECK(s.dts[1]==0);
    NEAR(s.var,0.0225,1E-8);
    CHECK(satpos_state(epoch,epoch,1,EPHOPT_SSRCOM,&nav,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_SSR_COM&&s.rate==SAT_RATE_AUGMENTED);
    ssr->iod[0]=1;
    CHECK(satpos_state(epoch,epoch,1,EPHOPT_SSRCOM,&nav,&s)==SAT_CLOCK_REJECTED);
}

/* Independent elliptical orbit: solve Kepler's equation by bisection,
 * then obtain Rdot from vis-viva and central acceleration. The z-axis
 * fixtures below additionally isolate differentiation and cancellation. */
static double kepler_reference(double t, double *pos)
{
    const double axis=26560000,mu=3.986005E14,e=0.12;
    const double omega=7.2921151467E-5;
    double M=0.8+sqrt(mu/(axis*axis*axis))*t,lo=M-e,hi=M+e,E,x,y;
    int i;

    for (i=0;i<60;i++) {
        E=0.5*(lo+hi);
        if (E-e*sin(E)<M) lo=E; else hi=E;
    }
    E=0.5*(lo+hi);
    x=axis*(cos(E)-e);
    y=axis*sqrt(1-e*e)*sin(E);
    if (pos) {
        pos[0]=x*cos(omega*t)+y*sin(omega*t);
        pos[1]=-x*sin(omega*t)+y*cos(omega*t);
        pos[2]=0;
    }
    return -2*mu*(1/(axis*(1-e*cos(E)))-1/axis)/(CLIGHT*CLIGHT);
}

static void precise_relativity_rate(void)
{
    const double a[]={0.0,0.12,-0.23},vel[]={1500,650,-900};
    const double radius=26560000.0;
    static peph_t edge_orbit[12];
    sat_state_t s;
    double t,v,r,expected;
    int i,j,k;

    for (j=0;j<3;j++) {
        fixtures();
        for (i=0;i<11;i++) {
            t=60.0*(i-5);
            orbit[i].pos[0][2]=radius+vel[j]*t+0.5*a[j]*t*t;
            set_sp3(i,0,2*radius*vel[j]/(CLIGHT*CLIGHT));
        }
        for (k=-2;k<=2;k++) {
            t=k*21.5;
            r=radius+vel[j]*t+0.5*a[j]*t*t;
            v=vel[j]+a[j]*t;
            expected=-2*(v*v+r*a[j])/(CLIGHT*CLIGHT);
            CHECK(peph2pos_state(timeadd(epoch,t),1,&nav,0,&s)==SAT_CLOCK_BIAS);
            CHECK(s.rate==SAT_RATE_COMPLETE);
            NEAR(s.dts[1],expected,REL_RATE_TOL);
            printf("RATE trajectory=%d t=%+.1f expected=%.16g measured=%.16g error=%.6g\n",
                   j,t,expected,s.dts[1],fabs(s.dts[1]-expected));
            if (!k) NEAR(s.dts[0],0,BIAS_TOL);
        }
    }
    fixtures();
    for (i=0;i<11;i++) {
        t=60.0*(i-5);
        (void)kepler_reference(t,orbit[i].pos[0]);
        set_sp3(i,0,0);
    }
    for (k=-5;k<=5;k++) {
        t=k*47.5;
        expected=kepler_reference(t,NULL);
        CHECK(peph2pos_state(timeadd(epoch,t),1,&nav,0,&s)==SAT_CLOCK_BIAS);
        CHECK(s.rate==SAT_RATE_COMPLETE);
        NEAR(s.dts[1],expected,REL_RATE_TOL);
        printf("RATE Kepler t=%+.1f expected=%.16g measured=%.16g error=%.6g\n",
               t,expected,s.dts[1],fabs(s.dts[1]-expected));
    }
    fixtures();
    for (i=0;i<11;i++) {
        t=60.0*(i-5);
        orbit[i].pos[0][2]=radius+1500*t;
        set_sp3(i,0,0);
    }
    memcpy(edge_orbit,orbit,sizeof(orbit));
    edge_orbit[11].time=timeadd(epoch,360);
    nav.peph=edge_orbit;
    nav.ne=12;
    /* At t=60 the forward stencil would first include the invalid
     * twelfth orbit. An affine trajectory has Rdot = -2 v²/c². */
    t=60;
    expected=-2.0*1500*1500/(CLIGHT*CLIGHT);
    CHECK(peph2pos_state(timeadd(epoch,t),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.rate==SAT_RATE_COMPLETE);
    NEAR(s.dts[1],expected,REL_RATE_TOL);
    printf("RATE one-sided expected=%.16g measured=%.16g error=%.6g\n",
           expected,s.dts[1],fabs(s.dts[1]-expected));
}

static void write_clk(const char *file, const double *times, const char **bias, int n)
{
    FILE *fp=fopen(file,"w");
    double ep[6];
    int i;

    CHECK(fp!=NULL);
    fprintf(fp,"%-60sRINEX VERSION / TYPE\n","     3.00           C");
    fprintf(fp,"%-60sEND OF HEADER\n","");
    for (i=0;i<n;i++) {
        time2epoch(timeadd(epoch,times[i]),ep);
        fprintf(fp,"AS G01  %4.0f %02.0f %02.0f %02.0f %02.0f%10.6f%3d%3s%19s %19s\n",
                ep[0],ep[1],ep[2],ep[3],ep[4],ep[5],2,"",bias[i],"2.000000000000D-09");
    }
    CHECK(!fclose(fp));
}

static void write_sp3_record(const char *file, double first, int count, int skip,
                             int event, const char *bias, double z, const char *exponent)
{
    FILE *fp=fopen(file,"w");
    double ep[6];
    int i;

    CHECK(fp!=NULL);
    time2epoch(timeadd(epoch,first),ep);
    fprintf(fp,"#cP%4.0f %02.0f %02.0f %02.0f %02.0f%12.8f %7d\n",
            ep[0],ep[1],ep[2],ep[3],ep[4],ep[5],count-(skip>=0));
    fprintf(fp,"##%22s%14.8f\n","",60.0);
    fputs("+    1   G01\n%c G  cc GPS\n%f  1.2500000  2.000000000\n",fp);
    for (i=0;i<count;i++) {
        if (i==skip) continue;
        time2epoch(timeadd(epoch,first+60*i),ep);
        fprintf(fp,"*  %4.0f %02.0f %02.0f %02.0f %02.0f%12.8f\n",
                ep[0],ep[1],ep[2],ep[3],ep[4],ep[5]);
        fprintf(fp,"PG01%14.6f%14.6f%14.6f%14s%10s%3s %s\n",
                0.,0.,z,bias,"",exponent,event==i?"E":"");
    }
    fputs("EOF\n",fp);
    CHECK(!fclose(fp));
}

static void write_sp3(const char *file, double first, int count, int skip,
                      int event, const char *bias)
{
    write_sp3_record(file,first,count,skip,event,bias,26560.0,"");
}

static void sampling_and_events(void)
{
    const char *a="sampling-a.sp3",*b="sampling-b.sp3",*c="fill.sp3";
    const char *ca="grid-a.clk",*cb="grid-b.clk",*cc="fill.clk";
    const double left[]={-60,0},right[]={120,180},fill[]={60};
    const char *values[]={"0.0","2.0E-09"};
    sat_state_t state;
    precise_clock_break_t event;
    const char *codes[]={"","0","2","999","bad"};
    const double sigmas[]={0.0,1E-12,4E-12,0.0,0.0};
    double expected,tow;
    int i,week;
    FILE *break_file;

    fixtures();
    nav.peph=NULL;
    nav.ne=nav.nemax=0;
    write_sp3(a,-360,7,-1,-1,"0.0");
    write_sp3(b,120,5,-1,-1,"0.0");
    CHECK(readsp3_series("sampling-*.sp3",&nav,0,11)==12);
    CHECK(nav.peph[7].clock_interval[0]==60.0);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_ORBIT_ONLY);
    write_sp3(c,60,1,-1,-1,"0.0");
    CHECK(readsp3_series(c,&nav,0,11)==13);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_BIAS);
    CHECK(state.rate==SAT_RATE_COMPLETE);
    write_sp3_record(c,60,1,-1,0,"999999.999999",0.0,"");
    CHECK(readsp3_series(c,&nav,0,11)==13);
    CHECK(nav.sp3_events.n==1&&nav.peph[7].pos[0][2]==26560000.0);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_ORBIT_ONLY);
    write_sp3(c,60,1,-1,-1,"5.0");
    CHECK(readsp3_series(c,&nav,0,12)==13);
    CHECK(peph2pos_state(timeadd(epoch,60),1,&nav,0,&state)==SAT_CLOCK_BIAS);
    CHECK(state.clock_series==12&&nav.sp3_events.data[0].series==11);
    CHECK(readsp3_series(c,&nav,0,11)==13);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_ORBIT_ONLY);
    CHECK(peph2pos_state(timeadd(epoch,90),1,&nav,0,&state)==SAT_CLOCK_BIAS);

    for (i=0;i<5;i++) {
        write_sp3_record(c,0,1,-1,-1,"0.0",26560.0,codes[i]);
        CHECK(readsp3_series(c,&nav,0,11)==13);
        CHECK(peph2pos_state(epoch,1,&nav,0,&state)==SAT_CLOCK_BIAS);
        expected=CLIGHT*sigmas[i];
        NEAR(state.var,expected*expected,1E-13);
        CHECK(peph2pos_state(timeadd(epoch,-20),1,&nav,0,&state)==SAT_CLOCK_BIAS);
        expected+=0.020;
        NEAR(state.var,expected*expected,1E-11);
    }

    /* A standalone event file can precede the numerical product. */
    freenav(&nav,0x08);
    write_sp3_record(c,60,1,-1,0,"999999.999999",0.0,"");
    CHECK(readsp3_series(c,&nav,0,11)==1);
    CHECK(nav.sp3_events.n==1&&nav.peph[0].clock_flags[0]==PRECISE_CLK_KNOWN);
    CHECK(readsp3_series("sampling-*.sp3",&nav,0,11)==12);
    write_sp3(c,60,1,-1,-1,"0.0");
    CHECK(readsp3_series(c,&nav,0,11)==13);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_ORBIT_ONLY);

    write_clk(ca,left,values,2);
    write_clk(cb,right,values,2);
    CHECK(readrnxc_grid("grid-*.clk",&nav,17,60.0,NULL,0)==4);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_REJECTED);
    write_clk(cc,fill,values,1);
    CHECK(readrnxc_grid(cc,&nav,17,60.0,NULL,0)==5);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_BIAS);
    NEAR(state.dts[0],1E-9,BIAS_TOL);
    event.time=timeadd(epoch,60);
    event.sat=1;
    CHECK(readrnxc_grid(cc,&nav,17,60.0,&event,1)==5);
    CHECK(readrnxc_grid(cc,&nav,18,60.0,NULL,0)==5);
    CHECK(nav.pclk[2].clock_series[0]==18&&nav.clk_events.n==1);
    CHECK(readrnxc_grid(cc,&nav,17,60.0,NULL,0)==5);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_REJECTED);
    CHECK(peph2pos_state(timeadd(epoch,90),1,&nav,0,&state)==SAT_CLOCK_BIAS);
    freenav(&nav,0x10);
    break_file=fopen("breaks.txt","w");
    CHECK(break_file);
    tow=time2gpst(event.time,&week);
    fprintf(break_file,"%d %.6f G01\n",week,tow);
    CHECK(!fclose(break_file));
    CHECK(!setenv("RTKLIB_CLK_CLOCK_SERIES","17",1));
    CHECK(!setenv("RTKLIB_CLK_INTERVAL","60",1));
    CHECK(!setenv("RTKLIB_CLK_BREAKS","breaks.txt",1));
    CHECK(readrnxc("grid-*.clk",&nav)==4);
    CHECK(readrnxc(cc,&nav)==5);
    CHECK(nav.pclk[2].clock_interval[0]==60.0&&nav.clk_events.n==1);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&state)==SAT_CLOCK_REJECTED);
    CHECK(!unsetenv("RTKLIB_CLK_CLOCK_SERIES")&&!unsetenv("RTKLIB_CLK_INTERVAL"));
    CHECK(!unsetenv("RTKLIB_CLK_BREAKS")&&!remove("breaks.txt"));
    freenav(&nav,0x18);
    CHECK(!remove(a)&&!remove(b)&&!remove(c)&&!remove(ca)&&!remove(cb)&&!remove(cc));
    puts("PASS repairable grids, persistent series events and SP3 exponent decoding");
}

static void precise_products(void)
{
    const double times1[]={-12,-4},times2[]={3,14},duplicate[]={-4};
    const char *v1[]={"-2.0D-09","5.0D-09"},*v2[]={"0.0D+00","0.0D+00"};
    const char *zero[]={"-0.0D+00"},*bad[]={"0.0oops"};
    const char *clk_a="t_satclock_a.clk",*clk_b="t_satclock_b.clk";
    const char *clk_duplicate="t_satclock_duplicate.clk";
    const char *sp3_a="t_satclock_a.sp3",*sp3_b="t_satclock_b.sp3";
    sat_state_t s;
    uint32_t first_series;
    int i;

    fixtures();
    nav.peph=NULL;
    nav.ne=nav.nemax=0;
    write_sp3(sp3_a,-300,11,-1,-1,"-0.000000");
    CHECK(readsp3_series(sp3_a,&nav,0,11)==11);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.source==SAT_CLOCK_SP3&&s.rate==SAT_RATE_COMPLETE&&s.clock_series==11);
    NEAR(s.dts[0],0,BIAS_TOL);
    write_sp3(sp3_b,0,1,-1,-1,"5.500000");
    CHECK(readsp3_series(sp3_b,&nav,0,11)==11);
    NEAR(nav.peph[5].pos[0][3],5.5E-6,BIAS_TOL);
    write_sp3(sp3_b,0,1,-1,-1,"0.000000");
    CHECK(readsp3_series(sp3_b,&nav,0,11)==11);
    CHECK(nav.peph[5].pos[0][3]==0&&nav.peph[5].clock_flags[0]==PRESENT);
    write_sp3(sp3_b,0,1,-1,-1,"999999.999999");
    CHECK(readsp3_series(sp3_b,&nav,0,11)==11);
    CHECK(nav.peph[5].pos[0][3]==0&&nav.peph[5].clock_flags[0]==PRESENT);
    freenav(&nav,0x08);
    write_sp3(sp3_a,-300,6,-1,-1,"-0.000000");
    write_sp3(sp3_b,60,5,-1,-1,"0.000000");
    CHECK(readsp3_series(sp3_a,&nav,0,0)==6);
    CHECK(readsp3_series(sp3_b,&nav,0,0)==11);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&s)==SAT_CLOCK_ORBIT_ONLY);
    freenav(&nav,0x08);
    CHECK(!setenv("RTKLIB_SP3_CLOCK_SERIES","11",1));
    readsp3(sp3_a,&nav,0);
    readsp3(sp3_b,&nav,0);
    CHECK(!unsetenv("RTKLIB_SP3_CLOCK_SERIES"));
    CHECK(nav.ne==11);
    CHECK(peph2pos_state(timeadd(epoch,30),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.rate==SAT_RATE_COMPLETE&&s.clock_series==11);
    freenav(&nav,0x08);
    write_sp3(sp3_a,-360,13,6,8,"0.000000");
    CHECK(readsp3_series(sp3_a,&nav,0,11)==12);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_ORBIT_ONLY);
    CHECK(peph2pos_state(timeadd(epoch,90),1,&nav,0,&s)==SAT_CLOCK_ORBIT_ONLY);
    CHECK(peph2pos_state(timeadd(epoch,120),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    CHECK(s.rate==SAT_RATE_COMPLETE);
    freenav(&nav,0x08);
    write_sp3(sp3_a,-300,11,-1,-1,"0.0junk");
    CHECK(readsp3_series(sp3_a,&nav,0,11)==0);
    CHECK(nav.ne==0);
    write_sp3(sp3_a,-300,11,-1,-1,"0.0");
    CHECK(readsp3_series(sp3_a,&nav,0,11)==11);

    write_clk(clk_a,times1,v1,2);
    write_clk(clk_b,times2,v2,2);
    CHECK(readrnxc_series(clk_a,&nav,0)==2);
    first_series=nav.pclk[0].clock_series[0];
    CHECK(first_series!=0);
    CHECK(readrnxc_series(clk_b,&nav,0)==4);
    CHECK(nav.pclk[3].clock_series[0]!=first_series);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_REJECTED);
    freenav(&nav,0x10);
    CHECK(readrnxc_series(clk_a,&nav,17)==2);
    CHECK(readrnxc_series(clk_b,&nav,18)==4);
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_REJECTED);
    freenav(&nav,0x10);
    CHECK(!setenv("RTKLIB_CLK_CLOCK_SERIES","17",1));
    CHECK(readrnxc(clk_a,&nav)==2);
    CHECK(readrnxc(clk_b,&nav)==4);
    CHECK(!unsetenv("RTKLIB_CLK_CLOCK_SERIES"));
    CHECK(peph2pos_state(epoch,1,&nav,0,&s)==SAT_CLOCK_BIAS);
    NEAR(s.dts[0],15E-9/7,BIAS_TOL); /* -4 s at 5 ns to +3 s at 0 */
    NEAR(s.dts[1],-5E-9/7,RATE_TOL);
    CHECK(s.clock_series==17);
    NEAR(s.var,(0.599584916+0.003)*(0.599584916+0.003),1E-6);
    write_clk(clk_duplicate,duplicate,zero,1);
    CHECK(readrnxc_series(clk_duplicate,&nav,17)==4);
    write_clk(clk_duplicate,duplicate,bad,1);
    CHECK(readrnxc_series(clk_duplicate,&nav,17)==0);
    CHECK(peph2pos_state(timeadd(epoch,-4),1,&nav,0,&s)==SAT_CLOCK_BIAS);
    NEAR(s.dts[0],0,BIAS_TOL);
    clocks[0]=nav.pclk[0];
    nav.pclk[0].clock_flags[0]=0;
    CHECK(readrnxc_series(clk_duplicate,&nav,17)==0);
    CHECK(nav.nc==4);
    nav.pclk[0]=clocks[0];
    freenav(&nav,0x18);

    /* Multiple growth operations in the epoch buffers. */
    write_sp3(sp3_a,-300,258,-1,-1,"0.000000");
    CHECK(readsp3_series(sp3_a,&nav,0,11)==258);
    CHECK(nav.peph[257].clock_flags[0]==PRESENT);
    {
        double *epochs=malloc(1026*sizeof(*epochs));
        const char **values=malloc(1026*sizeof(*values));
        CHECK(epochs&&values);
        for (i=0;i<1026;i++) {epochs[i]=1.5*i;values[i]="0.0";}
        write_clk(clk_a,epochs,values,1026);
        free(epochs);
        free(values);
    }
    CHECK(readrnxc_series(clk_a,&nav,17)==1026);
    CHECK(nav.pclk[1025].clock_flags[0]==PRESENT);
    freenav(&nav,0x18);
    CHECK(!remove(clk_a)&&!remove(clk_b)&&!remove(clk_duplicate));
    CHECK(!remove(sp3_a)&&!remove(sp3_b));
}

static void doppler(void)
{
    const double rs[6]={2E7,0,2E7,0,30,0};
    const double dts[2]={0,0};
    const double pos[3]={6378137,0,0},x[4]={0},azel[2]={0,0.6};
    const int vsat[1]={1};
    sat_rate_status_t rate=SAT_RATE_UNAVAILABLE;
    double v[1],H[4];
    obsd_t obs;

    fixtures();
    obs=observation(1,0);
    obs.D[0]=-10;
    CHECK(resdop(&obs,1,rs,dts,&nav,pos,x,azel,vsat,&rate,1,v,H)==0);
    rate=SAT_RATE_COMPLETE;
    CHECK(resdop(&obs,1,rs,dts,&nav,pos,x,azel,vsat,&rate,1,v,H)==1);
    rate=SAT_RATE_AUGMENTED;
    CHECK(resdop(&obs,1,rs,dts,&nav,pos,x,azel,vsat,&rate,1,v,H)==1);
}

static void noisy_standalone(int raim)
{
    const double az[]={0,45,90,135,180,225,270,315},el[]={65,30,28,33,30,34,28,30};
    const double noise[]={0.8,-0.5,0.3,-0.2,0.1,0.6,-0.4,-0.7};
    const double expected[]={-2.782917529,-0.074166837,0.459564498,-1.561018072};
    const double reference=6378137;
    const double omega=7.2921151467E-5;
    double receiver[4]={0},dx,dy,dz;
    obsd_t obs[8],reverse[8];
    ssat_t ssat[MAXSAT];
    sat_state_t state;
    prcopt_t opt=prcopt_default;
    sol_t sol;
    char msg[128];
    int i,j,pass;

    fixtures();
    nav.n=8;
    for (i=0;i<8;i++) {
        dx=21E6*sin(el[i]*D2R);
        dy=21E6*cos(el[i]*D2R)*sin(az[i]*D2R);
        dz=21E6*cos(el[i]*D2R)*cos(az[i]*D2R);
        for (j=0;j<11;j++) {
            orbit[j].pos[i][0]=reference+dx;
            orbit[j].pos[i][1]=dy;
            orbit[j].pos[i][2]=dz;
            if (i!=6&&(i!=3||j==5)) set_sp3(j,i,0);
        }
        obs[i]=observation(i+1,0);
        obs[i].time=timeadd(epoch,0.07);
        obs[i].P[0]=sqrt(dx*dx+dy*dy+dz*dz)-omega/CLIGHT*dy*reference+noise[i];
        if (raim&&i==1) obs[i].P[0]+=300.0;
        if (raim) obs[i].D[0]=-10.0;
        if (i==3) obs[i].time=timeadd(epoch,obs[i].P[0]/CLIGHT);
        reverse[7-i]=obs[i];
    }
    satposs_state(epoch,obs+3,1,&nav,EPHOPT_PREC,&state);
    CHECK(state.status==SAT_CLOCK_BIAS&&state.rate==SAT_RATE_UNAVAILABLE);
    opt.sateph=EPHOPT_PREC;
    opt.ionoopt=IONOOPT_OFF;
    opt.tropopt=TROPOPT_OFF;
    opt.err[0]=opt.err[1]=1;
    opt.err[2]=0;
    opt.posopt[4]=raim;
    for (pass=0;pass<2;pass++) {
        memset(&sol,0,sizeof(sol));
        sol.rr[0]=reference;
        CHECK(pntpos(pass?reverse:obs,8,&nav,&opt,&sol,NULL,ssat,msg));
        CHECK(sol.ns==(raim?7:8));
        if (raim) CHECK(!ssat[1].vs&&ssat[3].vs);
        sol.rr[0]-=reference;
        for (i=0;i<4;i++) {
            double actual=i<3?sol.rr[i]:sol.dtr[0]*CLIGHT;
            if (!raim) NEAR(actual,expected[i],0.002);
            if (pass) NEAR(actual,receiver[i],0.0001);
            receiver[i]=actual;
        }
    }
    if (raim) {puts("PASS RAIM original observation association"); return;}
    printf("WEIGHTED ECEF and clock (m): %.9f %.9f %.9f %.9f\n",
           receiver[0],receiver[1],receiver[2],receiver[3]);
}

static void rinex_trace(void)
{
    const char *rnx="t_satclock_trace.obs",*tracefile="t_satclock_rinex.trace";
    FILE *fp;
    char line[256];
    int pass,found;
    obs_t obs={0};
    gtime_t t={0};

    for (pass=0;pass<2;pass++) {
        fp=fopen(rnx,"w");
        CHECK(fp!=NULL);
        fprintf(fp,"%-20s%-20s%-20sRINEX VERSION / TYPE\n","     3.03","O",pass?"R":"G");
        fprintf(fp,"%-60sEND OF HEADER\n","");
        CHECK(!fclose(fp));
        traceopen(tracefile);
        tracelevel(4);
        (void)readrnxt(rnx,1,t,t,0,"",&obs,NULL,NULL);
        traceclose();
        fp=fopen(tracefile,"r");
        CHECK(fp!=NULL);
        found=0;
        while (fgets(line,sizeof(line),fp)) {
            if (strstr(line,pass?"ver=3.03 tsys=1":"ver=3.03 tsys=0")) found=1;
        }
        CHECK(!fclose(fp)&&found);
    }
    free(obs.data);
    CHECK(!remove(rnx)&&!remove(tracefile));
}

void test_satclock_diff(void);
void test_satclock_ppp(void);

int main(int argc, char **argv)
{
    if (argc==2&&!strcmp(argv[1],"relativity")) {
        precise_relativity_rate();
        return 0;
    }
    broadcast_zeros();
    precise_policy();
    fallback();
    fallback_transition();
    constellation_clocks();
    augmented_clocks();
    precise_relativity_rate();
    precise_products();
    doppler();
    noisy_standalone(0);
    noisy_standalone(1);
    sampling_and_events();
    rinex_trace();
    test_satclock_diff();
    test_satclock_ppp();
    puts("PASS satellite clock and variance regressions");
    return 0;
}
