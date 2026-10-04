/* Focused regression for bootstrap/full-model convergence ordering.
 *
 * Uses the real file-local estpos() loop without adding a production API.
 * Build with the independent t_pntpos/check-pntpos make targets. Run in a fresh
 * directory to retain one trace per case. No ephemeris propagation or stubs.
 *
 * Tolerances below describe this exact synthetic fixture, not experiment
 * acceptance criteria: 0.1 mm position/clock, 1E-8 rad directions, 1E-6 m/m^2
 * model comparisons, and 1 mm post-fit least-squares update.
 */
#include "../../src/pntpos.c"

#define TEST_MAX 9
#define POSITION_TOL 1E-4
#define ANGLE_TOL 1E-8
#define MODEL_TOL 1E-6
#define POSTFIT_TOL 1E-3

static const char *case_name;
#define CHECK(c) do { \
    if (!(c)) { \
        fprintf(stderr,"FAIL %s line %d: %s\n",case_name,__LINE__,#c); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

typedef struct {
    int n;
    obsd_t obs[TEST_MAX];
    nav_t *nav;
    prcopt_t opt;
    double rr[3],pos[3],rs[TEST_MAX*6],dts[TEST_MAX*2],vare[TEST_MAX];
    double directions[TEST_MAX*2];
    int svh[TEST_MAX];
} fixture_t;

typedef struct {
    int status,vsat[TEST_MAX],passes,validations,iono_calls,trop_calls;
    sol_t sol;
    double azel[TEST_MAX*2],resp[TEST_MAX],gdop;
    char msg[128];
} result_t;

static void satellite(fixture_t *f, int i, double az, double el)
{
    double enu[3],e[3];
    int j;
    f->directions[2*i]=az*D2R;
    f->directions[2*i+1]=el*D2R;
    enu[0]=sin(az*D2R)*cos(el*D2R);
    enu[1]=cos(az*D2R)*cos(el*D2R);
    enu[2]=sin(el*D2R);
    enu2ecef(f->pos,enu,e);
    for (j=0;j<3;j++) f->rs[6*i+j]=f->rr[j]+21000000.0*e[j];
    f->obs[i].time=gpst2time(2303,349217.0);
    f->obs[i].sat=(uint8_t)satno(SYS_GPS,i+1);
    f->obs[i].rcv=1;
    f->obs[i].code[0]=CODE_L1C;
    f->obs[i].SNR[0]=(uint16_t)(45.0/SNR_UNIT);
    f->obs[i].P[0]=geodist(f->rs+6*i,f->rr,e);
    f->vare[i]=1.0;
    CHECK(f->obs[i].P[0]>0.0);
}

static void fixture(fixture_t *f)
{
    const double az[8]={0,45,90,135,180,225,270,315};
    const double el[8]={65,30,28,33,30,34,28,30};
    const double ion[8]={0.2E-7,-0.8E-8,-0.5E-7,0.1E-6,
                         0.2E6,0.2E6,-0.1E6,-0.1E7};
    int i;
    memset(f,0,sizeof(*f));
    f->nav=(nav_t *)calloc(1,sizeof(nav_t));
    CHECK(f->nav!=NULL);
    memcpy(f->nav->ion_gps,ion,sizeof(ion));
    f->pos[0]=35.0*D2R; f->pos[1]=45.0*D2R; f->pos[2]=100.0;
    pos2ecef(f->pos,f->rr);
    f->n=8;
    f->opt=prcopt_default;
    f->opt.mode=PMODE_SINGLE;
    f->opt.navsys=SYS_GPS;
    f->opt.sateph=EPHOPT_BRDC;
    f->opt.ionoopt=IONOOPT_OFF;
    f->opt.tropopt=TROPOPT_OFF;
    f->opt.elmin=10.0*D2R;
    f->opt.maxgdop=30.0;
    f->opt.posopt[4]=0;
    memset(&f->opt.snrmask,0,sizeof(f->opt.snrmask));
    for (i=0;i<f->n;i++) satellite(f,i,az[i],el[i]);
}

/* Independent ECEF direction/clock normal matrix, not dops()'s angle path. */
static double geometry(const fixture_t *f)
{
    double normal[16]={0},row[4],e[3],gdop;
    int i,j,k;
    for (i=0;i<f->n;i++) {
        CHECK(geodist(f->rs+6*i,f->rr,e)>0.0);
        for (j=0;j<3;j++) row[j]=-e[j];
        row[3]=1.0;
        for (j=0;j<4;j++) for (k=0;k<4;k++)
            normal[j+k*4]+=row[j]*row[k];
    }
    CHECK(matinv(normal,4)==0);
    gdop=sqrt(normal[0]+normal[5]+normal[10]+normal[15]);
    CHECK(isfinite(gdop)&&gdop>0.0);
    return gdop;
}

static void estimate_fixture(const fixture_t *f, const double *seed, result_t *r)
{
    double angles[TEST_MAX*2],dop[4],error[3];
    char path[128],line[2048];
    FILE *stream;
    int i,n=0;
    memset(r,0,sizeof(*r));
    memcpy(r->sol.rr,seed,3*sizeof(double));
    snprintf(path,sizeof(path),"t_pntpos_%s.trace",case_name);
    traceopen(path); tracelevel(4);
    r->status=estpos(f->obs,f->n,f->rs,f->dts,f->vare,f->svh,f->nav,
                     &f->opt,&r->sol,r->azel,r->vsat,r->resp,r->msg);
    traceclose();
    stream=fopen(path,"r"); CHECK(stream!=NULL);
    while (fgets(line,sizeof(line),stream)) {
        if (strstr(line,"resprng :")) r->passes++;
        if (strstr(line,"valsol  :")) r->validations++;
        if (strstr(line,"ionocorr:")) r->iono_calls++;
        if (strstr(line,"tropcorr:")) r->trop_calls++;
    }
    CHECK(!ferror(stream)); fclose(stream);
    for (i=0;i<f->n;i++) {
        if (!r->vsat[i]) continue;
        angles[2*n]=r->azel[2*i]; angles[2*n+1]=r->azel[2*i+1]; n++;
    }
    dops(n,angles,f->opt.elmin,dop);
    r->gdop=dop[0];
    for (i=0;i<3;i++) error[i]=r->sol.rr[i]-f->rr[i];
    printf("RESULT %s status=%d quality=%d ns=%d used=%d passes=%d "
           "validations=%d gdop=%.9f position_error_m=%.12g clock_m=%.12g "
           "iono_calls=%d trop_calls=%d msg=\"%s\"\n",
           case_name,r->status,r->sol.stat,r->sol.ns,n,r->passes,
           r->validations,r->gdop,norm(error,3),r->sol.dtr[0]*CLIGHT,
           r->iono_calls,r->trop_calls,r->msg);
    for (i=0;i<f->n;i++) printf("SAT %s sat=%d used=%d az=%.12f el=%.12f\n",
        case_name,f->obs[i].sat,r->vsat[i],r->azel[2*i],r->azel[2*i+1]);
    fflush(stdout);
    CHECK(r->passes>=1&&r->passes<=MAXITR);
}

static void success(const fixture_t *f, const result_t *r, int ns,
                    int recover_truth)
{
    double error[3],delta;
    int i,used=0;
    CHECK(r->status==1);
    CHECK(r->sol.stat==SOLQ_SINGLE);
    CHECK(r->sol.ns==ns);
    CHECK(r->passes>=2&&r->validations==1);
    CHECK(isfinite(r->gdop)&&r->gdop>0.0&&r->gdop<=f->opt.maxgdop);
    for (i=0;i<3;i++) {
        CHECK(isfinite(r->sol.rr[i]));
        CHECK(isfinite(r->sol.qr[i])&&r->sol.qr[i]>0.0);
        error[i]=r->sol.rr[i]-f->rr[i];
    }
    CHECK(isfinite(r->sol.dtr[0]));
    if (recover_truth) {
        CHECK(norm(error,3)<POSITION_TOL);
        CHECK(fabs(r->sol.dtr[0]*CLIGHT)<POSITION_TOL);
    }
    for (i=0;i<f->n;i++) {
        if (!r->vsat[i]) continue;
        used++;
        CHECK(isfinite(r->azel[2*i])&&r->azel[2*i]>=0.0&&r->azel[2*i]<2*PI);
        CHECK(isfinite(r->azel[2*i+1])&&r->azel[2*i+1]>0.0);
        CHECK(r->azel[2*i+1]>=f->opt.elmin);
        if (recover_truth) {
            delta=r->azel[2*i]-f->directions[2*i];
            CHECK(fabs(atan2(sin(delta),cos(delta)))<ANGLE_TOL);
            CHECK(fabs(r->azel[2*i+1]-f->directions[2*i+1])<ANGLE_TOL);
        }
    }
    CHECK(used==ns);
}

static void rejection(const result_t *r, const char *reason)
{
    CHECK(r->status==0);
    CHECK(r->sol.stat==SOLQ_NONE);
    CHECK(strncmp(r->msg,reason,strlen(reason))==0);
}

/* Recompute the full model at the final state and require a tiny remaining
 * weighted LSQ update, rather than accepting merely populated angles. */
static void postfit(const fixture_t *f, const result_t *r)
{
    double x[NX]={0},v[TEST_MAX+5],H[NX*(TEST_MAX+5)],var[TEST_MAX+5];
    double azel[TEST_MAX*2]={0},resp[TEST_MAX]={0},dx[NX],Q[NX*NX],sig;
    int vsat[TEST_MAX]={0},ns,nv,i,j;
    for (i=0;i<3;i++) x[i]=r->sol.rr[i];
    for (i=3;i<NX;i++) x[i]=CLIGHT*r->sol.dtr[i-3];
    nv=rescode(1,f->obs,f->n,f->rs,f->dts,f->vare,f->svh,f->nav,x,
               &f->opt,v,H,var,azel,vsat,resp,&ns);
    CHECK(nv>=NX&&ns==f->n);
    for (i=0;i<nv;i++) {
        CHECK(isfinite(var[i])&&var[i]>0.0);
        sig=sqrt(var[i]); v[i]/=sig;
        for (j=0;j<NX;j++) H[j+i*NX]/=sig;
    }
    CHECK(lsq(H,v,NX,nv,dx,Q)==0);
    printf("POSTFIT %s update_norm_m=%.12g\n",case_name,norm(dx,NX));
    CHECK(isfinite(norm(dx,NX))&&norm(dx,NX)<POSTFIT_TOL);
}

static void model_terms(fixture_t *f, int active)
{
    double x[NX]={0},v[2][TEST_MAX+5],H[NX*(TEST_MAX+5)];
    double var[2][TEST_MAX+5],azel[2][TEST_MAX*2]={{0}};
    double resp[2][TEST_MAX]={{0}},ion,vion,trp,vtrp,expected,largest=0.0;
    int vsat[TEST_MAX]={0},ns,nv[2],pass,i;
    if (active) {
        f->opt.ionoopt=IONOOPT_BRDC; f->opt.tropopt=TROPOPT_SAAS;
    }
    memcpy(x,f->rr,3*sizeof(double));
    for (pass=0;pass<2;pass++) {
        nv[pass]=rescode(pass,f->obs,f->n,f->rs,f->dts,f->vare,f->svh,
                        f->nav,x,&f->opt,v[pass],H,var[pass],azel[pass],
                        vsat,resp[pass],&ns);
        CHECK(nv[pass]==f->n+4&&ns==f->n);
    }
    for (i=0;i<f->n;i++) {
        CHECK(vsat[i]==1);
        CHECK(azel[0][2*i]==0.0&&azel[0][2*i+1]==0.0);
        CHECK(resp[0][i]==0.0);
        CHECK(fabs(var[0][i]-(varerr(&f->opt,0.0,SYS_GPS)
                             +f->vare[i]+SQR(ERR_CBIAS)))<MODEL_TOL);
        CHECK(ionocorr(f->obs[i].time,f->nav,f->obs[i].sat,f->pos,
                      azel[1]+2*i,f->opt.ionoopt,&ion,&vion));
        CHECK(tropcorr(f->obs[i].time,f->nav,f->pos,azel[1]+2*i,
                      f->opt.tropopt,&trp,&vtrp));
        expected=-(ion+trp);
        CHECK(fabs((resp[1][i]-resp[0][i])-expected)<MODEL_TOL);
        expected=varerr(&f->opt,azel[1][2*i+1],SYS_GPS)
                 -varerr(&f->opt,0.0,SYS_GPS)+vion+vtrp;
        CHECK(fabs((var[1][i]-var[0][i])-expected)<MODEL_TOL);
        if (active) CHECK(ion>0.0&&trp>0.0&&vion>0.0&&vtrp>0.0);
        else CHECK(ion==0.0&&trp==0.0&&vion==25.0&&vtrp==9.0);
        if (ion+trp>largest) largest=ion+trp;
    }
    printf("MODEL %s largest_delay_m=%.12g rows=%d residual_and_variance_checks=OK\n",
           case_name,largest,f->n);
}

static void run_case(const char *name)
{
    fixture_t f;
    result_t r;
    double seed[3],gdop,ion,vion,trp,vtrp,error[3];
    int i;
    case_name=name;
    fixture(&f);
    memcpy(seed,f.rr,sizeof(seed));
    gdop=geometry(&f); CHECK(gdop<30.0);
    if (!strcmp(name,"atmos-residuals")||!strcmp(name,"atmos-off-weights")) {
        model_terms(&f,!strcmp(name,"atmos-residuals"));
    }
    else if (!strcmp(name,"bootstrap-rejection")) {
        estimate_fixture(&f,seed,&r);
        rejection(&r,"gdop error");
        CHECK(strcmp(r.msg,"gdop error nv=12 gdop=0.0")==0);
        CHECK(r.passes==1&&r.validations==1&&r.sol.ns==8&&r.gdop==0.0);
        CHECK(r.iono_calls==0&&r.trop_calls==0);
        for (i=0;i<f.n;i++) {
            CHECK(r.vsat[i]==1);
            CHECK(r.azel[2*i]==0.0&&r.azel[2*i+1]==0.0);
        }
        printf("REPRODUCTION bootstrap-only zero-angle GDOP rejection confirmed; "
               "actual_geometry_gdop=%.9f\n",gdop);
    }
    else if (!strcmp(name,"poor-geometry")) {
        const double elevations[8]={30,35,31,36,32,37,33,38};
        for (i=0;i<f.n;i++) satellite(&f,i,2.0*i,elevations[i]);
        gdop=geometry(&f); CHECK(gdop>30.0&&gdop<1E6);
        printf("GEOMETRY independent_gdop=%.9f full_rank=1\n",gdop);
        estimate_fixture(&f,seed,&r); rejection(&r,"gdop error");
        CHECK(r.passes>=2&&r.gdop>30.0&&r.sol.ns==8);
        CHECK(fabs(r.gdop-gdop)<gdop*1E-6);
        for (i=0;i<f.n;i++) CHECK(r.vsat[i]&&r.azel[2*i+1]>f.opt.elmin);
    }
    else if (!strcmp(name,"residual-rejection")) {
        f.obs[0].P[0]+=100000.0;
        estimate_fixture(&f,seed,&r); rejection(&r,"chi-square error");
        CHECK(r.passes>=2&&r.validations==1);
    }
    else if (!strcmp(name,"too-few")) {
        for (i=3;i<f.n;i++) f.opt.exsats[f.obs[i].sat-1]=1;
        estimate_fixture(&f,seed,&r); rejection(&r,"lack of valid sats");
        for (i=3;i<f.n;i++) CHECK(r.vsat[i]==0);
    }
    else if (!strcmp(name,"all-snr-excluded")||
             !strcmp(name,"all-elevation-excluded")||
             !strcmp(name,"missing-correction")) {
        if (!strcmp(name,"all-snr-excluded")) {
            f.opt.snrmask.ena[0]=1;
            for (i=0;i<9;i++) f.opt.snrmask.mask[0][i]=50.0;
        }
        else if (!strcmp(name,"all-elevation-excluded")) f.opt.elmin=85.0*D2R;
        else f.opt.ionoopt=IONOOPT_SBAS;
        estimate_fixture(&f,seed,&r); rejection(&r,"lack of valid sats");
        CHECK(r.passes>=2);
        for (i=0;i<f.n;i++) CHECK(r.vsat[i]==0);
        if (!strcmp(name,"missing-correction")) CHECK(r.iono_calls==8);
    }
    else if (!strcmp(name,"active-atmosphere")||
             !strcmp(name,"modeled-atmosphere")) {
        f.opt.ionoopt=IONOOPT_BRDC; f.opt.tropopt=TROPOPT_SAAS;
        if (!strcmp(name,"modeled-atmosphere")) for (i=0;i<f.n;i++) {
            CHECK(ionocorr(f.obs[i].time,f.nav,f.obs[i].sat,f.pos,
                           f.directions+2*i,f.opt.ionoopt,&ion,&vion));
            CHECK(tropcorr(f.obs[i].time,f.nav,f.pos,f.directions+2*i,
                           f.opt.tropopt,&trp,&vtrp));
            f.obs[i].P[0]+=ion+trp;
        }
        estimate_fixture(&f,seed,&r);
        success(&f,&r,8,!strcmp(name,"modeled-atmosphere"));
        CHECK(r.iono_calls>=8&&r.trop_calls>=8);
        postfit(&f,&r);
        if (!strcmp(name,"active-atmosphere")) {
            for (i=0;i<3;i++) error[i]=r.sol.rr[i]-f.rr[i];
            CHECK(norm(error,3)+fabs(r.sol.dtr[0]*CLIGHT)>1E-3);
        }
    }
    else {
        int ns=8,excluded=-1;
        if (!strcmp(name,"unknown-position")) memset(seed,0,sizeof(seed));
        else if (!strcmp(name,"offset-position")) seed[0]+=100.0;
        else if (!strcmp(name,"elevation-exclusion")) {
            f.n=9; satellite(&f,8,10.0,5.0); excluded=8;
        }
        else if (!strcmp(name,"snr-exclusion")) {
            f.opt.snrmask.ena[0]=1;
            for (i=0;i<9;i++) f.opt.snrmask.mask[0][i]=40.0;
            f.obs[7].SNR[0]=(uint16_t)(20.0/SNR_UNIT); ns=7; excluded=7;
        }
        else if (!strcmp(name,"health-exclusion")) {f.svh[7]=1; ns=7; excluded=7;}
        else if (!strcmp(name,"explicit-exclusion")) {
            f.opt.exsats[f.obs[7].sat-1]=1; ns=7; excluded=7;
        }
        else if (!strcmp(name,"missing-range")) {f.obs[7].P[0]=0.0; ns=7; excluded=7;}
        else if (!strcmp(name,"invalid-frequency")) {
            f.obs[7].code[0]=CODE_NONE; ns=7; excluded=7;
        }
        else CHECK(!strcmp(name,"accurate-start"));
        estimate_fixture(&f,seed,&r); success(&f,&r,ns,1);
        if (excluded>=0) CHECK(r.vsat[excluded]==0);
    }
    free(f.nav);
    printf("PASS %s\n",name);
}

int main(int argc, char **argv)
{
    const char *cases[]={
        "accurate-start","unknown-position","offset-position",
        "elevation-exclusion","snr-exclusion","too-few","all-snr-excluded",
        "all-elevation-excluded","health-exclusion","explicit-exclusion",
        "missing-range","invalid-frequency","poor-geometry","residual-rejection",
        "missing-correction","atmos-residuals","atmos-off-weights",
        "active-atmosphere","modeled-atmosphere"
    };
    size_t i;
    if (argc==3&&!strcmp(argv[1],"--case")) {
        if (!strcmp(argv[2],"bootstrap-rejection")) {run_case(argv[2]); return 0;}
        for (i=0;i<sizeof(cases)/sizeof(cases[0]);i++) {
            if (!strcmp(argv[2],cases[i])) {run_case(cases[i]); return 0;}
        }
    }
    if (argc!=1) {
        fprintf(stderr,"usage: %s [--case CASE]\n",argv[0]); return 2;
    }
    for (i=0;i<sizeof(cases)/sizeof(cases[0]);i++) run_case(cases[i]);
    printf("PASS all %zu focused cases\n",sizeof(cases)/sizeof(cases[0]));
    return 0;
}
