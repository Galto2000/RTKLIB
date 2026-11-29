#include "../../src/rtksvr.c"
#include <assert.h>

static nav_t nav;
static rtksvr_t server;
static int pass,fail;
static gtime_t epoch;
static const int sat=1;

static void check(const char *label, int good)
{
    printf("%s %s\n",good ? "PASS" : "FAIL",label);
    if (good) pass++;
    else fail++;
}

static void reset(void) {freenav(&nav,0x18);}
static int sp3(const char *path, int series) {return readsp3_series(path,&nav,0,series);}
static int clk(const char *path, int series, double interval)
{
    return readrnxc_grid(path,&nav,series,interval,NULL,0);
}
static sat_state_t at(gtime_t origin, double offset)
{
    sat_state_t state;
    sat_clock_status_t status=peph2pos_state(timeadd(origin,offset),sat,&nav,0,&state);
    assert(status==state.status);
    printf("  t=%g status=%d source=%d rate=%d series=%u bias=%.16g var=%.16g\n",
           offset,state.status,state.source,state.rate,state.clock_series,state.dts[0],state.var);
    return state;
}
static void load_orbit(void) {assert(sp3("fixtures/all.sp3",11)==14);}
static void server_load(int format, const char *name)
{
    unsigned char line[1024];
    server.format[0]=format;
    server.nb[0]=snprintf((char *)line,sizeof(line),"%s\r\n",name);
    assert(server.nb[0]>0&&server.nb[0]<sizeof(line));
    server.buff[0]=line;
    decodefile(&server,0);
    server.buff[0]=NULL;
}
static void provenance(void)
{
    sat_state_t s;
    assert(sp3("fixtures/evt-*.sp3",11)>0);
    check("B1 wildcard retains both event-only records by original series",
          nav.sp3_events.n==2&&nav.sp3_events.data[0].series==11);
    check("B1 event at 60 blocks bracket 0 to 60",at(epoch,30).status==SAT_CLOCK_ORBIT_ONLY);
    check("B1 event at 60 leaves later bracket usable",at(epoch,90).status==SAT_CLOCK_BIAS);
    assert(sp3("fixtures/evt-duplicate-bias.sp3",22)>0);
    s=at(epoch,60);
    check("B1 B-series winner has no borrowed A event",s.clock_series==22&&
          !(nav.peph[7].clock_flags[0]&PRECISE_CLK_BREAK_BEFORE));
    assert(sp3("fixtures/evt-duplicate-bias.sp3",11)>0);
    check("B1 A/B/A restores numerical A and retains A break",at(epoch,30).status==SAT_CLOCK_ORBIT_ONLY);
    check("B1 tail event stops endpoint hold across discontinuity",at(epoch,450).status==SAT_CLOCK_ORBIT_ONLY);
    reset();

    assert(sp3("fixtures/evt-a.sp3",22)>0);
    load_orbit();
    check("B1 unrelated event never blocks A bracket",at(epoch,30).status==SAT_CLOCK_BIAS);
    assert(sp3("fixtures/evt2.sp3",11)>0);
    check("B1 same series event for other satellite never blocks A/G01",at(epoch,30).status==SAT_CLOCK_BIAS);
    reset();
}

static void uncertainty(void)
{
    const char *files[]={"blank","zero","positive","reserved","garbage","decimal","scientific"};
    double sigmas[]={0.,1e-12,pow(1.025,219.)*1e-12,0.,0.,0.,0.};
    int i;
    char file[80],label[100];
    double exact,interpolated;
    sat_state_t s;
    load_orbit();
    for (i=0;i<7;i++) {
        snprintf(file,sizeof(file),"fixtures/unc_%s.sp3",files[i]);
        assert(sp3(file,11)==14);
        /* The approved record stores sigma in binary32. */
        exact=299792458.0*(float)sigmas[i];
        interpolated=exact+0.020;
        s=at(epoch,0);
        snprintf(label,sizeof(label),"B2 %s I3 field exact expected %.16g m2",files[i],exact*exact);
        check(label,s.status==SAT_CLOCK_BIAS&&fabs(s.var-exact*exact)<1e-9*fmax(1e-6,exact*exact)+1e-12);
        s=at(epoch,-20);
        snprintf(label,sizeof(label),"B2 %s I3 field interpolated expected %.16g m2",files[i],interpolated*interpolated);
        check(label,s.status==SAT_CLOCK_BIAS&&fabs(s.var-interpolated*interpolated)<1e-9);
    }
    reset();
}
static void gaps(void)
{
    const double utc0[]={2017,1,1,0,0,0};
    const gtime_t midnight=utc2gpst(epoch2time(utc0));
    assert(sp3("fixtures/a.sp3",11)>0&&sp3("fixtures/adjacent.sp3",11)>0);
    check("B3 adjoining GPS products share a valid bracket",at(epoch,30).status==SAT_CLOCK_BIAS);
    reset();
    assert(sp3("fixtures/b.sp3",11)>0&&sp3("fixtures/a.sp3",11)>0);
    check("B3 reversed append order still blocks known SP3 gap",at(epoch,60).status==SAT_CLOCK_ORBIT_ONLY);
    assert(!sp3("fixtures/offgrid.sp3",11));
    check("B3 off-grid SP3 sample cannot repair known 60 second epoch",at(epoch,60).status==SAT_CLOCK_ORBIT_ONLY);
    assert(sp3("fixtures/fix.sp3",11)>0);
    check("B3 aligned sample repairs exact SP3 epoch",at(epoch,60).status==SAT_CLOCK_BIAS);
    reset();
    assert(sp3("fixtures/a.sp3",11)>0&&sp3("fixtures/cadence_30.sp3",12)>0);
    check("B3 separately configured SP3 cadence supplies its own valid brackets",
          at(epoch,135).status==SAT_CLOCK_BIAS);
    reset();
    assert(sp3("fixtures/fractional_a.sp3",11)>0&&sp3("fixtures/fractional_b.sp3",11)>0);
    check("B3 shared fractional SP3 phase still identifies missing interval",at(epoch,60.123456).status==SAT_CLOCK_ORBIT_ONLY);
    reset();

    assert(sp3("fixtures/utc.sp3",11)>0);
    check("B4 UTC SP3 epoch normalized to GPST exactly with 18 second offset",
          timediff(nav.peph[6].time,epoch2time(utc0))==18.);
    check("B3 valid UTC leap-second join remains usable",at(midnight,-30).status==SAT_CLOCK_BIAS);
    reset();
    assert(sp3("fixtures/utc_gap.sp3",11)>0);
    printf("  UTC seam in GPST spans %.9g s for declared 60 s grid\n",
           timediff(nav.peph[6].time,nav.peph[5].time));
    check("B3 missing UTC midnight sample is blocked across GPS-UTC offset change",at(midnight,0).status==SAT_CLOCK_ORBIT_ONLY);
    assert(sp3("fixtures/utc_mend.sp3",11)>0);
    check("B3 subsequent UTC midnight sample repairs gap",at(midnight,0).status==SAT_CLOCK_BIAS);
    reset();

    load_orbit();
    assert(clk("fixtures/clock-a.clk",17,60.)>0&&clk("fixtures/clk-adjacent.clk",17,60.)>0);
    check("B3 adjoining CLK products share a valid bracket",at(epoch,30).source==SAT_CLOCK_CLK);
    freenav(&nav,0x10);
    assert(clk("fixtures/clock-b.clk",17,60.)>0&&clk("fixtures/clock-a.clk",17,60.)>0);
    check("B3 reversed CLK load blocks known gap",at(epoch,60).status==SAT_CLOCK_REJECTED);
    assert(!clk("fixtures/clock-skew.clk",17,60.));
    check("B3 off-grid CLK sample cannot repair known 60 second epoch",at(epoch,60).status==SAT_CLOCK_REJECTED);
    assert(clk("fixtures/clock-fix.clk",17,60.)>0);
    check("B3 aligned CLK sample repairs exact epoch",at(epoch,60).source==SAT_CLOCK_CLK);
    freenav(&nav,0x10);
    assert(clk("fixtures/clock-round-a.clk",17,60.)>0&&clk("fixtures/clock-round-b.clk",17,60.)>0);
    check("B3 microsecond CLK time-tag phase retains known gap",at(epoch,60).status==SAT_CLOCK_REJECTED);
    freenav(&nav,0x10);
    assert(clk("fixtures/clock-irregular.clk",17,0.)>0);
    check("B3 irregular CLK retains interpolation absent authoritative cadence",at(epoch,51).source==SAT_CLOCK_CLK);
    reset();
}
static void declarations(void)
{
    const char *sp3_good[]={"legacy-a","legacy-b","velocity","outage"};
    const char *sp3_bad[]={"bad-time","bad-date","zero_interval","unsup_sat","empty_numeric"};
    const char *clk_good[]={"legacy-2","gps-302","qzss-302","gps-explicit","mixed-explicit","continuation"};
    const char *clk_bad[]={"bad-qzss","glo-default","bad-mixed","utc-300","unsupported-304","short-continuation","invalid_sat"};
    int i,n;
    char path[100],label[100];

    for (i=0;i<sizeof(sp3_good)/sizeof(*sp3_good);i++) {
        snprintf(path,sizeof(path),"fixtures/%s.sp3",sp3_good[i]);
        snprintf(label,sizeof(label),"B4 supported SP3 loads %s",sp3_good[i]);
        check(label,sp3(path,11)==2&&nav.peph[0].clock_flags[0]==3&&
              (i!=3||nav.peph[0].clock_flags[1]==PRECISE_CLK_KNOWN));
        reset();
    }
    for (i=0;i<sizeof(sp3_bad)/sizeof(*sp3_bad);i++) {
        snprintf(path,sizeof(path),"fixtures/%s.sp3",sp3_bad[i]);
        snprintf(label,sizeof(label),"B4/B5 invalid SP3 rejected %s",sp3_bad[i]);
        n=sp3(path,11);
        printf("  loader returned %d\n",n);
        check(label,n==0&&!nav.peph&&!nav.sp3_events.data);
        reset();
    }
    for (i=0;i<sizeof(clk_good)/sizeof(*clk_good);i++) {
        snprintf(path,sizeof(path),"fixtures/%s.clk",clk_good[i]);
        snprintf(label,sizeof(label),"B4 supported CLK loads %s",clk_good[i]);
        n=readrnxc(path,&nav);
        printf("  loader returned %d\n",n);
        if (i==5) check(label,n==2&&fabs(nav.pclk[0].clk[0][0]-1e-9)<1e-18);
        else check(label,n==2&&nav.pclk[0].clock_flags[i==2?satno(SYS_QZS,193)-1:0]==3);
        reset();
    }
    for (i=0;i<sizeof(clk_bad)/sizeof(*clk_bad);i++) {
        snprintf(path,sizeof(path),"fixtures/%s.clk",clk_bad[i]);
        snprintf(label,sizeof(label),"B4 invalid/unsupported CLK rejected %s",clk_bad[i]);
        n=readrnxc(path,&nav);
        printf("  loader returned %d\n",n);
        check(label,n==0&&!nav.pclk&&!nav.clk_events.data);
        reset();
    }
}
static void transactions(void)
{
    peph_t *p;
    pclk_t *c;
    precise_clock_event_t *events;
    gtime_t timestamp,first,last;
    initlock(&server.lock);
    server_load(STRFMT_SP3,"fixtures/evt-*.sp3");
    assert(server.nav.ne==14&&server.nav.sp3_events.n==2);
    check("B1 server replacement keeps sorted series-scoped event ownership",
          peph2pos_state(timeadd(epoch,30),sat,&server.nav,0,&(sat_state_t){0})==SAT_CLOCK_ORBIT_ONLY);
    p=server.nav.peph;
    events=server.nav.sp3_events.data;
    timestamp=server.ftime[0];
    first=p[0].time; last=p[server.nav.ne-1].time;
    server_load(STRFMT_SP3,"fixtures/bad-date.sp3");
    check("B5 malformed SP3 preserves values, events, coverage and timestamp",
          p==server.nav.peph&&events==server.nav.sp3_events.data&&
          !timediff(first,server.nav.peph[0].time)&&
          !timediff(last,server.nav.peph[server.nav.ne-1].time)&&
          !timediff(timestamp,server.ftime[0])&&!strcmp(server.files[0],"fixtures/evt-*.sp3"));
    server_load(STRFMT_SP3,"fixtures/evt-a.sp3");
    printf("  server after event-only file: name=%s epochs=%d events=%d\n",
           server.files[0],server.nav.ne,server.nav.sp3_events.n);
    check("B5 event-only file cannot replace numerical live orbit",
          p==server.nav.peph&&events==server.nav.sp3_events.data&&
          !strcmp(server.files[0],"fixtures/evt-*.sp3"));
    server_load(STRFMT_SP3,"fixtures/all.sp3");
    check("B5 valid SP3 retry replaces records and preserves applicable same-series events",
          server.nav.ne==14&&server.nav.sp3_events.n==2&&!strcmp(server.files[0],"fixtures/all.sp3")&&
          peph2pos_state(timeadd(epoch,30),sat,&server.nav,0,&(sat_state_t){0})==SAT_CLOCK_ORBIT_ONLY);

    server_load(STRFMT_RNXCLK,"fixtures/clock-*.clk");
    assert(server.nav.nc>1);
    c=server.nav.pclk;
    first=c[0].time; last=c[server.nav.nc-1].time;
    timestamp=server.ftime[0];
    server_load(STRFMT_RNXCLK,"fixtures/short-continuation.clk");
    check("B5 truncated CLK preserves active filename, buffer, time and coverage",
          c==server.nav.pclk&&!timediff(timestamp,server.ftime[0])&&
          !timediff(first,c[0].time)&&!timediff(last,c[server.nav.nc-1].time)&&
          !strcmp(server.files[0],"fixtures/clock-*.clk"));
    server_load(STRFMT_RNXCLK,"fixtures/invalid_sat.clk");
    printf("  server after G00-only CLK: name=%s epochs=%d flags G01=%u\n",
           server.files[0],server.nav.nc,server.nav.pclk[0].clock_flags[0]);
    check("B5 invalid G00 CLK cannot displace active product",
          c==server.nav.pclk&&!strcmp(server.files[0],"fixtures/clock-*.clk"));
    server_load(STRFMT_RNXCLK,"fixtures/gps-explicit.clk");
    check("B5 valid CLK retry installs zero bias",server.nav.nc==2&&
          server.nav.pclk[0].clock_flags[0]==3&&server.nav.pclk[0].clk[0][0]==0.0);
    freenav(&server.nav,0x18);
}
static void invariants(void)
{
    const double utc0[]={2017,1,1,0,0,0};
    const gtime_t midnight=utc2gpst(epoch2time(utc0));
    peph_t *p;
    pclk_t *c;
    precise_clock_events_t events;
    precise_clock_break_t edge[2];
    sat_state_t state;
    gtime_t stamp;
    int capacity;

    load_orbit();
    assert(sp3("fixtures/event-leading.sp3",11)>0);
    check("SP3 backward hold cannot cross an event",at(epoch,-390).status==SAT_CLOCK_ORBIT_ONLY);
    check("SP3 backward hold may start at the event",at(epoch,-380).status==SAT_CLOCK_BIAS);
    assert(sp3("fixtures/event-first.sp3",11)>0);
    check("SP3 backward hold cannot cross an event at first sample",at(epoch,-361).status==SAT_CLOCK_ORBIT_ONLY);
    state=at(epoch,-360);
    check("SP3 exact sample at first event retains right derivative",
          state.status==SAT_CLOCK_BIAS&&state.rate==SAT_RATE_COMPLETE);
    check("SP3 ordinary forward hold remains within the coverage allowance",
          at(epoch,450).status==SAT_CLOCK_BIAS);
    check("SP3 metadata-only input with empty rows preserves numerical coverage",
          sp3("fixtures/event-plus-empty.sp3",11)==14&&nav.ne==14&&
          !timediff(nav.peph[13].time,timeadd(epoch,420.)));

    edge[0].sat=edge[1].sat=1;
    edge[0].time=timeadd(epoch,-65.);
    edge[1].time=timeadd(epoch,5.);
    assert(readrnxc_grid("fixtures/clock-a.clk",&nav,17,60.0,edge,2)>0);
    check("CLK backward hold cannot cross explicit event",at(epoch,-70).status==SAT_CLOCK_REJECTED);
    check("CLK backward hold may start at explicit event",at(epoch,-65).source==SAT_CLOCK_CLK);
    check("CLK forward hold cannot reach explicit event",at(epoch,5).status==SAT_CLOCK_REJECTED);
    check("CLK forward hold works before event",at(epoch,4).source==SAT_CLOCK_CLK);
    reset();

    assert(sp3("fixtures/a.sp3",11)>0&&sp3("fixtures/b.sp3",11)>0);
    p=nav.peph;
    events=nav.sp3_events;
    capacity=nav.nemax;
    check("SP3 different interval fails transactionally",
          !sp3("fixtures/cadence_30.sp3",11)&&nav.peph==p&&nav.nemax==capacity&&
          nav.sp3_events.data==events.data&&nav.sp3_events.n==events.n);
    check("SP3 same interval with conflicting phase fails transactionally",
          !sp3("fixtures/offgrid.sp3",11)&&nav.peph==p&&nav.sp3_events.data==events.data);
    check("SP3 original gap remains after conflicts",at(epoch,60).status==SAT_CLOCK_ORBIT_ONLY);
    load_orbit(); /* Supplies the missing slot for 11. */
    assert(sp3("fixtures/all.sp3",12)==14); /* Replaces every selected 11 clock. */
    check("SP3 series declaration survives complete numerical overlap",
          !sp3("fixtures/offgrid.sp3",11)&&nav.peph[0].clock_series[0]==12);
    check("SP3 former series accepts aligned later sample after overlap",
          sp3("fixtures/fix.sp3",11)==14);
    reset();
    assert(sp3("fixtures/all.sp3",0)==14);
    assert(sp3("fixtures/all.sp3",11)==14);
    check("Automatic SP3 ID remains distinct after complete overlap",
          sp3("fixtures/offgrid.sp3",0)==15);
    reset();
    assert(sp3("fixtures/offgrid.sp3",11)==1);
    p=nav.peph;
    check("SP3 earlier phase fails with reverse loading order",
          !sp3("fixtures/a.sp3",11)&&nav.peph==p);
    reset();
    check("SP3 rejects malformed decimal cadence",!sp3("fixtures/exponent_interval.sp3",11));
    check("SP3 rejects cadence past the declared field precision",
          !sp3("fixtures/overprecision_interval.sp3",11));
    check("SP3-b accepts its legacy A1,I2 satellite identifier",
          sp3("fixtures/legacy-b-integer.sp3",11)==2&&nav.peph[0].clock_flags[0]==3);
    reset();
    check("SP3 accepts clock-only append",sp3("fixtures/clock_only.sp3",11)==2&&!precise_has_orbit(&nav));
    reset();
    check("SP3 accepts mixed product with valid disabled LEO identifier",
          sp3("fixtures/disabled-system.sp3",11)==2&&nav.peph[0].clock_flags[0]==3);
    reset();

    load_orbit();
    assert(clk("fixtures/clock-a.clk",17,60.)==2);
    c=nav.pclk;
    events=nav.clk_events;
    capacity=nav.ncmax;
    check("CLK cannot switch fixed series to irregular without a distinct ID",
          !clk("fixtures/clock-b.clk",17,0.)&&nav.pclk==c&&nav.ncmax==capacity&&
          nav.clk_events.data==events.data);
    check("CLK conflicting cadence rejected transactionally",
          !clk("fixtures/clock-b.clk",17,30.)&&nav.pclk==c);
    check("CLK accepts explicitly different cadence and series",
          clk("fixtures/clock-30.clk",18,30.)==5&&at(epoch,135).clock_series==18);
    assert(clk("fixtures/clock-a.clk",19,60.)==5);
    check("CLK series declaration survives replacement of all its samples",
          !clk("fixtures/clock-skew.clk",17,60.)&&nav.pclk[0].clock_series[0]==19);
    check("CLK same irregular ID accepts a compatible variable cadence",
          clk("fixtures/clock-irregular.clk",20,0.)>0&&at(epoch,20).source==SAT_CLOCK_CLK);
    check("CLK rejects malformed required continuation value",
          !clk("fixtures/malformed-continuation.clk",21,0.));
    check("CLK rejects a negative declared continuation standard deviation",
          !clk("fixtures/negative-continuation.clk",21,0.));
    freenav(&nav,0x10);
    assert(clk("fixtures/clock-round-wide.clk",17,60.)==3);
    check("CLK common origin identifies gap with opposite one-quantum tag errors",
          at(epoch,120).status==SAT_CLOCK_REJECTED);
    reset();

    assert(sp3("fixtures/utc.sp3",11)==14);
    p=nav.peph;
    check("SP3 rejects a different grid time system for the same series",
          !sp3("fixtures/all.sp3",11)&&nav.peph==p);
    check("SP3 actual UTC second 60 has its own physical GPST epoch",
          sp3("fixtures/utc_leap_label.sp3",11)==15&&
          timediff(nav.peph[6].time,midnight)==-1.0);
    check("SP3 rejects a second 60 outside a real UTC leap minute",
          !sp3("fixtures/invalid_leap_label.sp3",11));
    reset();

    server_load(STRFMT_SP3,"fixtures/all.sp3");
    p=server.nav.peph;
    stamp=server.ftime[0];
    events=server.nav.sp3_events;
    server_load(STRFMT_SP3,"fixtures/offgrid.sp3");
    check("Live SP3 same-series phase conflict retains active product and metadata",
          p==server.nav.peph&&events.data==server.nav.sp3_events.data&&
          !timediff(stamp,server.ftime[0])&&!strcmp(server.files[0],"fixtures/all.sp3"));
    server_load(STRFMT_SP3,"fixtures/clock_only.sp3");
    check("Clock-only SP3 cannot publish as live orbit",p==server.nav.peph);
    check("Wholly empty SP3 cannot publish as live orbit",!sp3("fixtures/empty_numeric.sp3",11));
    check("Valid all-outage SP3 with real orbits remains eligible",
          sp3("fixtures/orbit_only.sp3",11)>0&&precise_has_orbit(&nav));
    reset();

    assert(!setenv("RTKLIB_CLK_CLOCK_SERIES","31",1)&&!setenv("RTKLIB_CLK_INTERVAL","60",1));
    server_load(STRFMT_RNXCLK,"fixtures/clock-a.clk");
    c=server.nav.pclk;
    stamp=server.ftime[0];
    events=server.nav.clk_events;
    server_load(STRFMT_RNXCLK,"fixtures/clock-skew.clk");
    check("Live CLK same-series phase conflict retains active product and metadata",
          c&&c==server.nav.pclk&&events.data==server.nav.clk_events.data&&
          !timediff(stamp,server.ftime[0])&&!strcmp(server.files[0],"fixtures/clock-a.clk"));
    assert(!unsetenv("RTKLIB_CLK_CLOCK_SERIES")&&!unsetenv("RTKLIB_CLK_INTERVAL"));
    freenav(&server.nav,0x18);
}

static sat_state_t live_at(int satellite, double offset)
{
    sat_state_t state;
    sat_clock_status_t status=peph2pos_state(timeadd(epoch,offset),satellite,&server.nav,0,&state);
    assert(status==state.status);
    return state;
}

static int live_clock(sat_state_t state, sat_clock_source_t source, uint32_t series,
                      double bias, double rate)
{
    return state.status==SAT_CLOCK_BIAS&&state.source==source&&state.clock_series==series&&
           state.rate==SAT_RATE_COMPLETE&&fabs(state.dts[0]-bias)<1E-13&&
           fabs(state.dts[1]-rate)<2E-13;
}

/* G01 jumps by 100 ns at +60 s. G02 is continuous. Run the same ownership
 * and numerical assertions on each product through the actual server. */
static void live_events(int use_clk)
{
    const int format=use_clk?STRFMT_RNXCLK:STRFMT_SP3;
    const sat_clock_source_t source=use_clk?SAT_CLOCK_CLK:SAT_CLOCK_SP3;
    const sat_clock_status_t gap=use_clk?SAT_CLOCK_REJECTED:SAT_CLOCK_ORBIT_ONLY;
    const char *series_env=use_clk?"RTKLIB_CLK_CLOCK_SERIES":"RTKLIB_SP3_CLOCK_SERIES";
    const char *initial=use_clk?"fixtures/live-clock-active.clk":"fixtures/live-orbit-*.sp3";
    const char *candidate=use_clk?"fixtures/live-clock-replacement.clk":"fixtures/live-orbit-numerical.sp3";
    const char *bad=use_clk?"fixtures/clock-skew.clk":"fixtures/offgrid.sp3";
    const double lower=use_clk?-80.0:-380.0,upper=use_clk?125.0:440.0;
    const double slope=1E-9/60.0;
    const precise_clock_events_t *events=use_clk?&server.nav.clk_events:&server.nav.sp3_events;
    precise_clock_events_t old;
    const void *rows;
    gtime_t stamp;
    sat_state_t held;
    uint32_t series=use_clk?31:11;

    printf("Live %s replacement checks\n",use_clk?"CLK":"SP3");
    if (use_clk) {
        assert(!setenv(series_env,"31",1)&&!setenv("RTKLIB_CLK_INTERVAL","60",1));
        assert(!setenv("RTKLIB_CLK_BREAKS","fixtures/live-clk-breaks.txt",1));
    }
    server_load(format,initial);
    check("Live before replacement blocks the jump and uses the left derivative",
          events->n==4&&live_at(1,30).status==gap&&
          live_clock(live_at(1,0),source,series,5E-9,slope));
    if (use_clk) assert(!unsetenv("RTKLIB_CLK_BREAKS"));
    server_load(format,candidate);
    check("Live same-series replacement retains only applicable old events",
          !strcmp(server.files[0],candidate)&&events->n==3&&events->data[0].series==series&&
          events->data[0].sat==1&&!timediff(events->data[0].time,timeadd(epoch,lower))&&
          !timediff(events->data[1].time,timeadd(epoch,60))&&
          !timediff(events->data[2].time,timeadd(epoch,upper)));
    check("Live retained break gates interpolation and preserves both one-sided derivatives",
          live_at(1,30).status==gap&&live_clock(live_at(1,0),source,series,5E-9,slope)&&
          live_clock(live_at(1,60),source,series,106E-9,slope));
    held=live_at(1,lower);
    check("Live retained breaks gate both endpoint holds",
          live_at(1,lower-1).status==gap&&held.source==source&&held.rate==SAT_RATE_UNAVAILABLE&&
          live_at(1,upper-1).source==source&&live_at(1,upper).status==gap);
    check("Live break leaves the matching bracket for G02 unaffected",
          live_clock(live_at(2,30),source,series,4.5E-9,0.0));
    if (use_clk) assert(!setenv("RTKLIB_CLK_BREAKS","fixtures/live-clk-breaks.txt",1));
    server_load(format,initial);
    check("Live repeated events merge without duplicates",events->n==4);
    if (use_clk) assert(!unsetenv("RTKLIB_CLK_BREAKS"));
    old=*events;
    rows=use_clk?(const void *)server.nav.pclk:(const void *)server.nav.peph;
    stamp=server.ftime[0];
    server_load(format,bad);
    check("Live failed replacement keeps active records, events and eligibility",
          (use_clk?(const void *)server.nav.pclk:(const void *)server.nav.peph)==rows&&
          events->data==old.data&&events->n==old.n&&!timediff(stamp,server.ftime[0])&&
          !strcmp(server.files[0],initial)&&live_at(1,30).status==gap);
    assert(!setenv(series_env,use_clk?"32":"12",1));
    server_load(format,candidate);
    check("Live distinct series does not inherit the break",
          !events->n&&live_clock(live_at(1,30),source,series+1,55.5E-9,101*slope));
    if (use_clk) {
        assert(!unsetenv(series_env)&&!unsetenv("RTKLIB_CLK_INTERVAL"));
    }
    else assert(!setenv(series_env,"11",1));
}

int main(void)
{
    const double origin[]={2024,2,6,3,46,40};
    epoch=epoch2time(origin);
    setvbuf(stdout,NULL,_IOLBF,0);
    traceopen("independent-products.trace");
    tracelevel(2);
    assert(!setenv("RTKLIB_SP3_CLOCK_SERIES","11",1));
    provenance();
    uncertainty();
    gaps();
    declarations();
    transactions();
    printf("MATRIX passed=%d failed=%d\n",pass,fail);
    assert(pass+fail==67);
    {
        int matrix_fail=fail,additional_fail;
        pass=fail=0;
        invariants();
        printf("ADDITIONAL passed=%d failed=%d\n",pass,fail);
        assert(pass+fail==38);
        additional_fail=fail;
        pass=fail=0;
        live_events(0);
        live_events(1);
        freenav(&server.nav,0x18);
        printf("LIVE passed=%d failed=%d\n",pass,fail);
        assert(pass+fail==16);
        traceclose();
        return matrix_fail||additional_fail||fail;
    }
}
