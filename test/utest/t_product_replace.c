/* Exercise the actual file-stream replacement handler without starting a server. */
#include "../../src/rtksvr.c"
#include <assert.h>
#include <errno.h>

static size_t fail_size;
static int failures;

void *__real_realloc(void *ptr, size_t size);
void *__wrap_realloc(void *ptr, size_t size)
{
    if (size==fail_size) {
        failures++;
        errno=ENOMEM;
        return NULL;
    }
    return __real_realloc(ptr,size);
}

static void sp3(const char *path, int declared, int rows, int event)
{
    FILE *fp=fopen(path,"w");
    int i;
    assert(fp);
    fprintf(fp,"#cP2010 07 01 00 00  0.00000000 %7d\n",declared);
    fprintf(fp,"##%22s%14.8f\n+    1   G01\n%%c G  cc GPS\n","",60.0);
    for (i=0;i<rows;i++) {
        fprintf(fp,"*  2010 07 01 %02d %02d  0.00000000\n",i/60,i%60);
        fprintf(fp,"PG01%14.6f%14.6f%14.6f%14.6f%14s%s\n",
                0.0,0.0,26560.0,0.0,"",i==event?"E":"");
    }
    if (declared==rows) fputs("EOF\n",fp);
    assert(!fclose(fp));
}

static void clk(const char *path, const char *version, int wide, const char *scale,
                const char *bias, int count)
{
    FILE *fp=fopen(path,"w");
    int i;
    assert(fp);
    fprintf(fp,"%9s%*sC%*sG%*sRINEX VERSION / TYPE\n",version,
            wide==1?12:11,"",19,"",wide==1?23:19,"");
    if (scale) fprintf(fp,"   %-57sTIME SYSTEM ID\n",scale);
    fprintf(fp,"%-*sEND OF HEADER\n",wide==1?65:60,"");
    for (i=0;i<count;i++) {
        fprintf(fp,"AS G01%s2010 07 01 %02d %02d%10.6f  1   %19s\n",
                wide?"       ":"  ",i/3600,i/60%60,(double)(i%60),bias);
    }
    assert(!fclose(fp));
}

static void replace(rtksvr_t *svr, int format, const char *path)
{
    unsigned char line[128];
    svr->format[0]=format;
    svr->nb[0]=snprintf((char *)line,sizeof(line),"%s\r\n",path);
    svr->buff[0]=line;
    decodefile(svr,0);
    svr->buff[0]=NULL;
}

int main(void)
{
    static rtksvr_t svr;
    peph_t *old_sp3;
    pclk_t *old_clk;
    char saved[1024];
    gtime_t saved_time;

    sp3("good.sp3",12,12,4);
    sp3("partial.sp3",12,10,-1);
    sp3("large.sp3",259,259,-1);
    clk("good.clk","3.00",0,"GPS","0.0",2);
    clk("legacy.clk","2.00",0,NULL,"1.0E-9",2);
    clk("malformed.clk","3.00",0,"GPS","bad",2);
    clk("unsupported.clk","3.04",1,NULL,"1.0E-9",2);
    clk("compact-unsupported.clk","3.04",0,NULL,"1.0E-9",2);
    clk("bad-header.clk","bad",0,"GPS","1.0E-9",2);
    clk("inconsistent.clk","3.00",2,NULL,"1.0E-9",2);
    clk("utc.clk","3.00",0,"UTC","1.0E-9",2);
    clk("large.clk","3.00",0,NULL,"1.0E-9",1027);
    clk("mixed-a.clk","3.00",0,NULL,"1.0E-9",2);
    clk("mixed-b.clk","3.00",0,"UTC","1.0E-9",2);

    initlock(&svr.lock);
    replace(&svr,STRFMT_SP3,"good.sp3");
    assert(svr.nav.ne==12&&svr.nav.sp3_events.n==1);
    old_sp3=svr.nav.peph;
    saved_time=svr.ftime[0];
    replace(&svr,STRFMT_SP3,"partial.sp3");
    assert(svr.nav.peph==old_sp3&&svr.nav.sp3_events.n==1);
    assert(!strcmp(svr.files[0],"good.sp3")&&!timediff(svr.ftime[0],saved_time));
    fail_size=(12+2*256)*sizeof(peph_t);
    assert(!readsp3_series("large.sp3",&svr.nav,0,11)&&failures==1);
    assert(svr.nav.peph==old_sp3&&svr.nav.ne==12&&svr.nav.nemax==12);
    fail_size=0;
    replace(&svr,STRFMT_SP3,"large.sp3");
    assert(svr.nav.ne==259&&!strcmp(svr.files[0],"large.sp3"));

    replace(&svr,STRFMT_RNXCLK,"good.clk");
    assert(svr.nav.nc==2&&svr.nav.pclk[0].clk[0][0]==0.0);
    assert(svr.nav.pclk[0].clock_flags[1]==PRECISE_CLK_KNOWN);
    old_clk=svr.nav.pclk;
    strcpy(saved,svr.files[0]);
    saved_time=svr.ftime[0];
    replace(&svr,STRFMT_RNXCLK,"malformed.clk");
    replace(&svr,STRFMT_RNXCLK,"unsupported.clk");
    replace(&svr,STRFMT_RNXCLK,"compact-unsupported.clk");
    replace(&svr,STRFMT_RNXCLK,"bad-header.clk");
    replace(&svr,STRFMT_RNXCLK,"inconsistent.clk");
    replace(&svr,STRFMT_RNXCLK,"utc.clk");
    assert(svr.nav.pclk==old_clk&&svr.nav.nc==2);
    assert(!strcmp(svr.files[0],saved)&&!timediff(svr.ftime[0],saved_time));
    assert(!readrnxc_series("mixed-*.clk",&svr.nav,17)&&svr.nav.pclk==old_clk);
    fail_size=(2+2*1024)*sizeof(pclk_t);
    assert(!readrnxc_series("large.clk",&svr.nav,17)&&failures==2);
    assert(svr.nav.pclk==old_clk&&svr.nav.nc==2&&svr.nav.ncmax==2);
    fail_size=0;
    replace(&svr,STRFMT_RNXCLK,"legacy.clk");
    assert(svr.nav.nc==2&&!strcmp(svr.files[0],"legacy.clk"));
    assert(fabs(svr.nav.pclk[0].clk[0][0]-1E-9)<1E-15);
    assert(readrnxc_series("large.clk",&svr.nav,17)==1027);
    freenav(&svr.nav,0x18);
    puts("PASS live precise replacement, declarations, and allocation rollback");
    return 0;
}
