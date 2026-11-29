/*------------------------------------------------------------------------------
* preceph.c : precise ephemeris and clock functions
*
*          Copyright (C) 2007-2020 by T.TAKASU, All rights reserved.
*
* references :
*     [1] S.Hilla, The Extended Standard Product 3 Orbit Format (SP3-c),
*         12 February, 2007
*     [2] J.Ray, W.Gurtner, RINEX Extensions to Handle Clock Information,
*         27 August, 1998
*     [3] D.D.McCarthy, IERS Technical Note 21, IERS Conventions 1996, July 1996
*     [4] D.A.Vallado, Fundamentals of Astrodynamics and Applications 2nd ed,
*         Space Technology Library, 2004
*     [5] S.Hilla, The Extended Standard Product 3 Orbit Format (SP3-d),
*         February 21, 2016
*
* version : $Revision: 1.1 $ $Date: 2008/07/17 21:48:06 $
* history : 2009/01/18 1.0  new
*           2009/01/31 1.1  fix bug on numerical error to read sp3a ephemeris
*           2009/05/15 1.2  support glonass,galileo,qzs
*           2009/12/11 1.3  support wild-card expansion of file path
*           2010/07/21 1.4  added api:
*                               eci2ecef(),sunmoonpos(),peph2pos(),satantoff(),
*                               readdcb()
*                           changed api:
*                               readsp3()
*                           deleted api:
*                               eph2posp()
*           2010/09/09 1.5  fix problem when precise clock outage
*           2011/01/23 1.6  support qzss satellite code
*           2011/09/12 1.7  fix problem on precise clock outage
*                           move sunmmonpos() to rtkcmn.c
*           2011/12/01 1.8  modify api readsp3()
*                           precede later ephemeris if ephemeris is NULL
*                           move eci2ecef() to rtkcmn.c
*           2013/05/08 1.9  fix bug on computing std-dev of precise clocks
*           2013/11/20 1.10 modify option for api readsp3()
*           2014/04/03 1.11 accept extenstion including sp3,eph,SP3,EPH
*           2014/05/23 1.12 add function to read sp3 velocity records
*                           change api: satantoff()
*           2014/08/31 1.13 add member cov and vco in peph_t sturct
*           2014/10/13 1.14 fix bug on clock error variance in peph2pos()
*           2015/05/10 1.15 add api readfcb()
*                           modify api readdcb()
*           2017/04/11 1.16 fix bug on antenna offset correction in peph2pos()
*           2020/11/30 1.17 support SP3-d [5] to accept more than 85 satellites
*                           support NavIC/IRNSS in API peph2pos()
*                           LC defined GPS/QZS L1-L2, GLO G1-G2, GAL E1-E5b,
*                            BDS B1I-B2I and IRN L5-S for API satantoff()
*                           fix bug on reading SP3 file extension
*-----------------------------------------------------------------------------*/
#include "precise_clock.h"
#include <limits.h>
#include <float.h>

#define SQR(x)      ((x)*(x))

#define NMAX        10              /* order of polynomial interpolation */
#define EXTERR_CLK  1E-3            /* extrapolation error for clock (m/s) */
#define EXTERR_EPH  5E-7            /* extrapolation error for ephem (m/s^2) */

/* satellite code to satellite system ----------------------------------------*/
static int code2sys(char code)
{
    if (code=='G'||code==' ') return SYS_GPS;
    if (code=='R') return SYS_GLO;
    if (code=='E') return SYS_GAL; /* SP3-d */
    if (code=='J') return SYS_QZS; /* SP3-d */
    if (code=='C') return SYS_CMP; /* SP3-d */
    if (code=='I') return SYS_IRN; /* SP3-d */
    if (code=='L') return SYS_LEO; /* SP3-d */
    return SYS_NONE;
}
/* SP3 declares a positive F14.8 interval below 100000 s. An
 * exponent expression is outside the decimal field syntax. */
static int sp3_interval(const char *line, double *interval)
{
    const char *field=line+24,*end,*point;
    if (strlen(line)<38||strcspn(field,"DdEe")<14) return 0;
    end=field+14;
    while (end>field&&end[-1]==' ') end--;
    point=(const char *)memchr(field,'.',14);
    if (point&&end-point>9) return 0;
    return clock_field(line,24,14,interval)&&*interval>0.0&&*interval<1E5;
}

/* The original SP3-a also used a right-aligned numeric GPS ID. */
static int sp3_satellite_id(const char *id, char version)
{
    int prn;
    if ((version=='a'||version=='b')&&precise_integer_field(id,0,3,&prn)) {
        return prn>0&&prn<100;
    }
    if (version=='b'&&id[0]>='A'&&id[0]<='Z'&&id[1]==' ') {
        return precise_integer_field(id,1,2,&prn)&&prn>0;
    }
    return precise_satellite_id(id,1);
}

/* read SP3 header -----------------------------------------------------------*/
static int readsp3h(FILE *fp, gtime_t *time, char *type, char sats[][4],
                    double *bfact, char *tsys, double *interval, int *epochs, const char **why)
{
    int i,j,k=0,ns=0,leap;
    char version=' ';
    double count;
    int grid=0,have_time_system=0;
    char buff[1024];
    
    trace(3,"readsp3h:\n");
    
    for (i=0;;i++) {
        if (!fgets(buff,sizeof(buff),fp)) break;
        
        if (i==0) {
            if (strlen(buff)<39||buff[0]!='#'||!strchr("abcd",buff[1])||
                (buff[2]!='P'&&buff[2]!='V')||!precise_epoch(buff,3,28,time,&leap)||
                !clock_field(buff,32,7,&count)||count<1||count>INT_MAX||
                count!=(int)count) return 0;
            version=buff[1];
            *type=buff[2];
            *epochs=(int)count;
        }
        else if (!strncmp(buff,"##",2)) {
            if (grid||!sp3_interval(buff,interval)) {
                *why="invalid SP3 sampling interval declaration";
                return 0;
            }
            grid=1;
        }
        else if (!strncmp(buff,"+ ",2)) { /* satellite id */
            if (ns==0) {
                if (!clock_field(buff,3,3,&count)||count<1||count>999||
                    count!=(int)count) return 0;
                ns=(int)count;
            }
            for (j=0;j<17&&k<ns;j++,k++) {
                if (strlen(buff)<(size_t)(12+3*j)) return 0;
                memcpy(sats[k],buff+9+3*j,3);
                sats[k][3]='\0';
                if (!sp3_satellite_id(sats[k],version)) {
                    *why="invalid SP3 satellite identifier";
                    trace(1,"%s: %.3s\n",*why,sats[k]);
                    return 0;
                }
            }
        }
        else if (!strncmp(buff,"++",2)) { /* orbit accuracy */
            continue;
        }
        else if (!strncmp(buff,"%c",2)) { /* time system */
            if (have_time_system) continue;
            if (strlen(buff)<12) return 0;
            memcpy(tsys,buff+9,3); tsys[3]='\0';
            have_time_system=1;
        }
        else if (!strncmp(buff,"%f",2)&&bfact[0]==0.0) { /* fp base number */
            bfact[0]=str2num(buff, 3,10);
            bfact[1]=str2num(buff,14,12);
        }
        else if (!strncmp(buff,"%i",2)) {
            continue;
        }
        else if (!strncmp(buff,"/*",2)) { /* comment */
            continue;
        }
        else if (!strncmp(buff,"* ",2)) { /* first record */
            /* roll back file pointer */
            if (fseek(fp,-(long)strlen(buff),SEEK_CUR)) return 0;
            if (!grid||ns<=0||ns!=k) return 0;
            if (version=='c'||version=='d') {
                if (!have_time_system||(strcmp(tsys,"GPS")&&strcmp(tsys,"UTC"))) {
                    *why="unsupported or missing SP3 time system";
                    trace(1,"SP3 unsupported or missing time system: %.3s\n",tsys);
                    return 0;
                }
            }
            else if (have_time_system&&strcmp(tsys,"GPS")&&strcmp(tsys,"UTC")) return 0;
            return precise_epoch_gpst(time,!strcmp(tsys,"UTC"),leap)?ns:0;
        }
    }
    return 0;
}
/* add precise ephemeris -----------------------------------------------------*/
static int addpeph(nav_t *nav, peph_t *peph)
{
    peph_t *nav_peph;
    
    if (nav->ne>=nav->nemax) {
        int capacity;
        if (nav->nemax>INT_MAX-256) return 0;
        capacity=nav->nemax+256;
        if ((size_t)capacity>SIZE_MAX/sizeof(peph_t)||
            !(nav_peph=(peph_t *)realloc(nav->peph,sizeof(peph_t)*capacity))) {
            trace(1,"readsp3b malloc error n=%d\n",capacity);
            return 0;
        }
        nav->nemax=capacity;
        nav->peph=nav_peph;
    }
    nav->peph[nav->ne++]=*peph;
    return 1;
}
/* read SP3 body -------------------------------------------------------------*/
static int readsp3b(FILE *fp, char type, int ns, const double *bfact,
                    const char *tsys, int *index, int opt, nav_t *nav,
                    uint32_t series, double interval, int epochs, char sats[][4], gtime_t start,
                    const char **why)
{
    peph_t peph;
    gtime_t time,tag,previous={0};
    double val,std,base;
    int i,j,sat,sys,prn,exponent,leap,usable,event_start,n=ns*(type=='P'?1:2);
    int pred_o,pred_c,seen=0,eof=0,have_data=0,utc=!strcmp(tsys,"UTC");
    int first_event=nav->sp3_events.n,first_epoch=nav->ne,first_index=*index;
    char buff[1024];
    
    trace(3,"readsp3b: type=%c ns=%d index=%d opt=%d\n",type,ns,*index,opt);
    
    while (fgets(buff,sizeof(buff),fp)) {
        
        if (!strncmp(buff,"EOF",3)) {eof=1; break;}
        if (!strncmp(buff,"EP",2)||!strncmp(buff,"EV",2)) continue;
        
        if (buff[0]!='*'||!precise_epoch(buff,3,28,&tag,&leap)) {
            trace(2,"sp3 invalid epoch %31.31s\n",buff);
            return 0;
        }
        time=tag;
        if (!precise_epoch_gpst(&time,utc,leap)||(!seen&&fabs(timediff(time,start))>1E-8)) return 0;
        if (seen>0&&timediff(time,previous)<=0.0) return 0;
        if (++seen>epochs) return 0;
        previous=time;
        memset(&peph,0,sizeof(peph));
        peph.time=time;
        memset(peph.clock_flags,PRECISE_CLK_KNOWN,sizeof(peph.clock_flags));
        event_start=nav->sp3_events.n;
        for (i=pred_o=pred_c=usable=0;i<n;) {
            if (!fgets(buff,sizeof(buff),fp)) return 0;
            if (!strncmp(buff,"EP",2)||!strncmp(buff,"EV",2)) continue;
            if (strlen(buff)<52||buff[0]!=(type=='P'||i%2==0?'P':'V')||
                memcmp(buff+1,sats[type=='P'?i:i/2],3)) return 0;
            i++;
            for (j=0;j<3;j++) {
                if (!clock_field(buff,4+j*14,14,&val)) return 0;
            }
            /* The decimal part of the 999999 missing-clock sentinel
             * may be omitted. Strip only the line ending. */
            j=(int)strcspn(buff,"\r\n");
            if (!clock_field(buff,46,j<60?j-46:14,&val)||
                (j<60&&val!=999999.0)) return 0;
            
            sys=buff[1]==' '||buff[1]=='0'?SYS_GPS:code2sys(buff[1]);
            prn=(int)str2num(buff,2,2);
            if      (sys==SYS_SBS) prn+=100;
            else if (sys==SYS_QZS) prn+=192; /* extension to sp3-c */
            
            if (!(sat=satno(sys,prn))) continue;
            
            if (buff[0]=='P') {
                pred_c=strlen(buff)>=76&&buff[75]=='P';
                pred_o=strlen(buff)>=80&&buff[79]=='P';
            }
            /* A present P-record clock is independent of the orbit tuple.
             * Missing clocks use the SP3 all-nines integer field on disk. */
            if (buff[0]=='P'&&strlen(buff)>74&&buff[74]=='E') {
                if (!precise_event_add(&nav->sp3_events,time,sat,series)) return 0;
            }
            if (buff[0]=='P'&&!((opt&1)&&pred_c)&&!((opt&2)&&!pred_c)&&
                !(val>=999999.0&&val<1000000.0)) {
                peph.pos[sat-1][3]=val*1E-6;
                peph.clock_series[sat-1]=series;
                peph.clock_interval[sat-1]=interval;
                peph.clock_flags[sat-1]|=PRECISE_CLK_PRESENT|(utc?PRECISE_CLK_GRID_UTC:0);
                usable=1;
                /* SP3-c/d encode clock uncertainty as an integer power
                 * in picoseconds. Blank and the 999 overflow code are absent. */
                if (bfact[1]>0.0&&precise_integer_field(buff,70,3,&exponent)&&exponent<999) {
                    base=pow(bfact[1],exponent)*1E-12;
                    if (base<=FLT_MAX) peph.std[sat-1][3]=(float)base;
                }
            }
            for (j=0;j<4;j++) {
                
                /* read option for predicted value */
                if (j< 3&&(opt&1)&& pred_o) continue;
                if (j< 3&&(opt&2)&&!pred_o) continue;
                if (j==3&&(opt&1)&& pred_c) continue;
                if (j==3&&(opt&2)&&!pred_c) continue;
                
                if (j==3&&buff[0]=='P') continue;
                val=str2num(buff, 4+j*14,14);
                std=str2num(buff,61+j* 3,j<3?2:3);
                
                if (buff[0]=='P') { /* position */
                    if (val!=0.0&&fabs(val-999999.999999)>=1E-6) {
                        peph.pos[sat-1][j]=val*(j<3?1000.0:1E-6);
                        usable=1;
                    }
                    if ((base=bfact[j<3?0:1])>0.0&&std>0.0) {
                        peph.std[sat-1][j]=(float)(pow(base,std)*(j<3?1E-3:1E-12));
                    }
                }
                else { /* velocity */
                    if (val!=0.0&&fabs(val-999999.999999)>=1E-6) {
                        peph.vel[sat-1][j]=val*(j<3?0.1:1E-10);
                    }
                    if ((base=bfact[j<3?0:1])>0.0&&std>0.0) {
                        peph.vst[sat-1][j]=(float)(pow(base,std)*(j<3?1E-7:1E-16));
                    }
                }
            }
        }
        if (usable) {
            if (!precise_grid_declare(&nav->sp3_events,tag,utc,interval,series,1E-8,why)) return 0;
            have_data=1;
        }
        /* An event-only timestamp contributes a break without introducing
         * an unavailable row into the numerical orbit interpolator. */
        if (!usable&&nav->sp3_events.n>event_start) continue;
        if (*index==INT_MAX) return 0;
        peph.index=++*index;
        if (!addpeph(nav,&peph)) return 0;
    }
    if (ferror(fp)||!eof||seen!=epochs) return 0;
    if (!have_data) {
        if (nav->sp3_events.n==first_event) {
            *why="SP3 product has no usable orbit, clock or clock event";
            return 0;
        }
        /* A metadata append must not change numerical coverage. The
         * standalone placeholder carries the successful-load return count. */
        nav->ne=first_epoch;
        *index=first_index;
        if (first_epoch) return 1;
        memset(&peph,0,sizeof(peph));
        peph.time=nav->sp3_events.data[first_event].time;
        memset(peph.clock_flags,PRECISE_CLK_KNOWN,sizeof(peph.clock_flags));
        return addpeph(nav,&peph);
    }
    if (first_epoch==1&&first_event>0&&nav->peph[0].index==0) {
        const peph_t *first=nav->peph;
        for (j=0;j<MAXSAT;j++) {
            if (first->clock_flags[j]!=PRECISE_CLK_KNOWN||norm(first->pos[j],3)>0.0) break;
        }
        if (j==MAXSAT) {
            --nav->ne;
            memmove(nav->peph,nav->peph+1,(size_t)nav->ne*sizeof(peph_t));
        }
    }
    return 1;
}
/* compare precise ephemeris -------------------------------------------------*/
static int cmppeph(const void *p1, const void *p2)
{
    peph_t *q1=(peph_t *)p1,*q2=(peph_t *)p2;
    double tt=timediff(q1->time,q2->time);
    return tt<0.0?-1:tt>0.0?1:(q1->index>q2->index)-(q1->index<q2->index);
}
/* combine precise ephemeris -------------------------------------------------*/
static void combpeph(nav_t *nav, int opt)
{
    peph_t *out,*in;
    int i,j,k;

    qsort(nav->peph,nav->ne,sizeof(peph_t),cmppeph);
    if (opt&4) return;

    for (i=0,j=1;j<nav->ne;j++) {
        out=nav->peph+i;
        in=nav->peph+j;
        if (fabs(timediff(out->time,in->time))>=1E-9) {
            if (++i<j) nav->peph[i]=*in;
            continue;
        }
        for (k=0;k<MAXSAT;k++) {
            if (norm(in->pos[k],3)>0.0) {
                memcpy(out->pos[k],in->pos[k],3*sizeof(double));
                memcpy(out->vel[k],in->vel[k],3*sizeof(double));
                memcpy(out->std[k],in->std[k],3*sizeof(float));
                memcpy(out->vst[k],in->vst[k],3*sizeof(float));
            }
            if (in->clock_flags[k]&PRECISE_CLK_PRESENT) {
                out->pos[k][3]=in->pos[k][3];
                out->std[k][3]=in->std[k][3];
                out->vel[k][3]=in->vel[k][3];
                out->vst[k][3]=in->vst[k][3];
                out->clock_flags[k]=in->clock_flags[k];
                out->clock_series[k]=in->clock_series[k];
                out->clock_interval[k]=in->clock_interval[k];
            }
        }
        if (in->index>out->index) out->index=in->index;
    }
    nav->ne=i+1;
    
    trace(4,"combpeph: ne=%d\n",nav->ne);
}
/* Append validated SP3 data in staging storage. The public wrapper keeps
 * its historic void signature. See rtklib.h for the status-bearing APIs. */
static int read_sp3_series(const char *file, nav_t *nav, int opt, uint32_t series,
                           const char **why)
{
    nav_t *work;
    FILE *fp;
    gtime_t time={0};
    double bfact[2],interval;
    int i,j,k,n,ns,epochs=0,compressed,index=0,ok=1,loaded=0,result=0;
    char sats[999][4],tmpfile[1024];
    uint32_t automatic;
    char *efiles[MAXEXFILE],type=' ',tsys[4];
    void *copy;

    *why="cannot allocate SP3 staging storage or invalid loader input";
    if (!file||strlen(file)>=1022||!nav||series>=CLOCK_AUTO_ID||!(work=(nav_t *)calloc(1,sizeof(*work)))) return 0;
    if (!precise_buffer_copy(&copy,nav->peph,nav->ne,sizeof(*work->peph))) goto done;
    work->peph=(peph_t *)copy;
    work->ne=work->nemax=nav->ne;
    if (!precise_metadata_copy(&work->sp3_events,&nav->sp3_events)) goto done;
    automatic=precise_metadata_max_series(&work->sp3_events);
    for (i=0;i<work->ne;i++) {
        const peph_t *record=work->peph+i;
        if (record->index>index) index=record->index;
        for (k=0;k<MAXSAT;k++) {
            if (clock_metadata(record->clock_flags[k],record->clock_series[k],
                               record->pos[k][3],record->std[k][3])<0) goto done;
            if (!nav->sp3_events.data&&(record->clock_flags[k]&PRECISE_CLK_PRESENT)&&
                record->clock_series[k]<CLOCK_AUTO_ID) {
                int utc=(record->clock_flags[k]&PRECISE_CLK_GRID_UTC)!=0;
                gtime_t origin=utc?gpst2utc(record->time):record->time;
                if (!precise_grid_declare(&work->sp3_events,origin,utc,record->clock_interval[k],
                                          record->clock_series[k],1E-8,why)) goto done;
            }
            if (record->clock_series[k]>automatic) automatic=record->clock_series[k];
            if (record->clock_flags[k]&PRECISE_CLK_BREAK_BEFORE) {
                if (!precise_event_add(&work->sp3_events,record->time,k+1,
                                       record->clock_series[k])) goto done;
            }
        }
    }
    for (i=0;i<MAXEXFILE;i++) {
        if (!(efiles[i]=(char *)malloc(1024))) break;
    }
    if (i==MAXEXFILE) {
        n=expath(file,efiles,MAXEXFILE);
        *why="no matching SP3 product";
        if (n==MAXEXFILE) {n=0; *why="too many wildcard matches for SP3";}
        for (j=0;j<n&&ok;j++) {
            if (precise_product_type(efiles[j])!=1) continue;
            compressed=rtk_uncompress(efiles[j],tmpfile);
            if (compressed<0||!(fp=fopen(compressed?tmpfile:efiles[j],"r"))) {
                if (compressed>0) remove(tmpfile);
                *why="cannot open or decompress SP3 product";
                trace(1,"cannot open SP3 product: %s\n",efiles[j]);
                ok=0;
                break;
            }
            bfact[0]=bfact[1]=interval=0.0;
            tsys[0]='\0';
            *why="unsupported or malformed SP3 header";
            ns=readsp3h(fp,&time,&type,sats,bfact,tsys,&interval,&epochs,why);
            if (ns>0) *why="incomplete or malformed SP3 body or allocation failure";
            ok=ns>0&&(series||automatic<UINT32_MAX)&&
               readsp3b(fp,type,ns,bfact,tsys,&index,opt,work,
                        series?series:++automatic,interval,epochs,sats,time,why);
            fclose(fp);
            if (compressed) remove(tmpfile);
            if (!ok) trace(1,"invalid or incomplete SP3 product: %s (%s)\n",efiles[j],*why);
            loaded=1;
        }
        if (ok&&loaded&&work->ne>0) {
            combpeph(work,opt);
            precise_event_sort(&work->sp3_events);
            freenav(nav,0x08);
            nav->peph=work->peph; work->peph=NULL;
            nav->ne=work->ne; nav->nemax=work->nemax;
            nav->sp3_events=work->sp3_events;
            work->sp3_events.data=NULL;
            result=nav->ne;
        }
    }
    while (i>0) free(efiles[--i]);
done:
    freenav(work,0x08);
    free(work);
    return result;
}

extern int readsp3_series(const char *file, nav_t *nav, int opt, uint32_t series)
{
    const char *why;
    return read_sp3_series(file,nav,opt,series,&why);
}

/* A live SP3 publication needs some supported orbit data. Clock-only
 * records and event-only inputs remain useful when appended to an orbit. */
int precise_has_orbit(const nav_t *nav)
{
    int i,k;
    for (i=0;i<nav->ne;i++) for (k=0;k<MAXSAT;k++) {
        if (norm(nav->peph[i].pos[k],3)>0.0) return 1;
    }
    return 0;
}

int precise_load_sp3(const char *file, nav_t *nav, int opt, uint32_t *loaded_series,
                     const char **why)
{
    uint32_t series;
    *why="invalid RTKLIB_SP3_CLOCK_SERIES";
    if (!clock_series_config("RTKLIB_SP3_CLOCK_SERIES",&series)) return 0;
    if (loaded_series) *loaded_series=series;
    return read_sp3_series(file,nav,opt,series,why);
}

extern void readsp3(const char *file, nav_t *nav, int opt)
{
    const char *why;
    (void)precise_load_sp3(file,nav,opt,NULL,&why);
}
/* read satellite antenna parameters -------------------------------------------
* read satellite antenna parameters
* args   : char   *file       I   antenna parameter file
*          gtime_t time       I   time
*          nav_t  *nav        IO  navigation data
* return : status (1:ok,0:error)
* notes  : only support antex format for the antenna parameter file
*-----------------------------------------------------------------------------*/
extern int readsap(const char *file, gtime_t time, nav_t *nav)
{
    pcvs_t pcvs={0};
    pcv_t pcv0={0},*pcv;
    int i;
    
    trace(3,"readsap : file=%s time=%s\n",file,time_str(time,0));
    
    if (!readpcv(file,&pcvs)) return 0;
    
    for (i=0;i<MAXSAT;i++) {
        pcv=searchpcv(i+1,"",time,&pcvs);
        nav->pcvs[i]=pcv?*pcv:pcv0;
    }
    free(pcvs.pcv);
    return 1;
}
/* read DCB parameters file --------------------------------------------------*/
static int readdcbf(const char *file, nav_t *nav, const sta_t *sta)
{
    FILE *fp;
    double cbias;
    char buff[256],str1[32],str2[32]="";
    int i,j,sat,type=0;
    
    trace(3,"readdcbf: file=%s\n",file);
    
    if (!(fp=fopen(file,"r"))) {
        trace(2,"dcb parameters file open error: %s\n",file);
        return 0;
    }
    while (fgets(buff,sizeof(buff),fp)) {
        
        if      (strstr(buff,"DIFFERENTIAL (P1-P2) CODE BIASES")) type=1;
        else if (strstr(buff,"DIFFERENTIAL (P1-C1) CODE BIASES")) type=2;
        else if (strstr(buff,"DIFFERENTIAL (P2-C2) CODE BIASES")) type=3;
        
        if (!type||sscanf(buff,"%s %s",str1,str2)<1) continue;
        
        if ((cbias=str2num(buff,26,9))==0.0) continue;
        
        if (sta&&(!strcmp(str1,"G")||!strcmp(str1,"R"))) { /* receiver DCB */
            for (i=0;i<MAXRCV;i++) {
                if (!strcmp(sta[i].name,str2)) break;
            }
            if (i<MAXRCV) {
                j=!strcmp(str1,"G")?0:1;
                nav->rbias[i][j][type-1]=cbias*1E-9*CLIGHT; /* ns -> m */
            }
        }
        else if ((sat=satid2no(str1))) { /* satellite dcb */
            nav->cbias[sat-1][type-1]=cbias*1E-9*CLIGHT; /* ns -> m */
        }
    }
    fclose(fp);
    
    return 1;
}
/* read DCB parameters ---------------------------------------------------------
* read differential code bias (DCB) parameters
* args   : char   *file       I   DCB parameters file (wild-card * expanded)
*          nav_t  *nav        IO  navigation data
*          sta_t  *sta        I   station info data to inport receiver DCB
*                                 (NULL: no use)
* return : status (1:ok,0:error)
* notes  : currently only support P1-P2, P1-C1, P2-C2, bias in DCB file
*-----------------------------------------------------------------------------*/
extern int readdcb(const char *file, nav_t *nav, const sta_t *sta)
{
    int i,j,n;
    char *efiles[MAXEXFILE]={0};
    
    trace(3,"readdcb : file=%s\n",file);
    
    for (i=0;i<MAXSAT;i++) for (j=0;j<3;j++) {
        nav->cbias[i][j]=0.0;
    }
    for (i=0;i<MAXEXFILE;i++) {
        if (!(efiles[i]=(char *)malloc(1024))) {
            for (i--;i>=0;i--) free(efiles[i]);
            return 0;
        }
    }
    n=expath(file,efiles,MAXEXFILE);
    
    for (i=0;i<n;i++) {
        readdcbf(efiles[i],nav,sta);
    }
    for (i=0;i<MAXEXFILE;i++) free(efiles[i]);
    
    return 1;
}
/* polynomial interpolation by Neville's algorithm ---------------------------*/
static double interppol(const double *x, double *y, int n)
{
    int i,j;
    
    for (j=1;j<n;j++) {
        for (i=0;i<n-j;i++) {
            y[i]=(x[i+j]*y[i]-x[i]*y[i+1])/(x[i+j]-x[i]);
        }
    }
    return y[0];
}
/* satellite position by precise ephemeris -----------------------------------*/
static int pephpos(gtime_t time, int sat, const nav_t *nav, double *rs,
                   double *vare)
{
    double t[NMAX+1],p[3][NMAX+1],*pos,std,s[3],sinl,cosl;
    int i,j,k,index;
    
    trace(4,"pephpos : time=%s sat=%2d\n",time_str(time,3),sat);
    
    if (nav->ne<NMAX+1||!nav->peph||
        timediff(time,nav->peph[0].time)<-PRECISE_MAXDTE||
        timediff(time,nav->peph[nav->ne-1].time)>PRECISE_MAXDTE) {
        trace(3,"no prec ephem %s sat=%2d\n",time_str(time,0),sat);
        return 0;
    }
    /* binary search */
    for (i=0,j=nav->ne-1;i<j;) {
        k=(i+j)/2;
        if (timediff(nav->peph[k].time,time)<0.0) i=k+1; else j=k;
    }
    index=i<=0?0:i-1;
    
    /* polynomial interpolation for orbit */
    i=index-(NMAX+1)/2;
    if (i<0) i=0; else if (i+NMAX>=nav->ne) i=nav->ne-NMAX-1;
    
    for (j=0;j<=NMAX;j++) {
        t[j]=timediff(nav->peph[i+j].time,time);
        if ((j>0&&t[j]<=t[j-1])||norm(nav->peph[i+j].pos[sat-1],3)<=0.0) {
            trace(3,"prec ephem outage %s sat=%2d\n",time_str(time,0),sat);
            return 0;
        }
    }
    for (j=0;j<=NMAX;j++) {
        pos=nav->peph[i+j].pos[sat-1];
        /* correciton for earh rotation ver.2.4.0 */
        sinl=sin(OMGE*t[j]);
        cosl=cos(OMGE*t[j]);
        p[0][j]=cosl*pos[0]-sinl*pos[1];
        p[1][j]=sinl*pos[0]+cosl*pos[1];
        p[2][j]=pos[2];
    }
    for (i=0;i<3;i++) {
        rs[i]=interppol(t,p[i],NMAX+1);
    }
    if (vare) {
        for (i=0;i<3;i++) s[i]=nav->peph[index].std[sat-1][i];
        std=norm(s,3);
        
        /* extrapolation error for orbit */
        if      (t[0   ]>0.0) std+=EXTERR_EPH*SQR(t[0   ])/2.0;
        else if (t[NMAX]<0.0) std+=EXTERR_EPH*SQR(t[NMAX])/2.0;
        *vare=SQR(std);
    }
    return 1;
}

typedef struct {
    gtime_t time;
    double bias,sigma,interval;    /* seconds */
    uint32_t series;
    uint8_t flags;
} clock_sample_t;

typedef struct {
    const nav_t *nav;
    int sat,n,use_clk;
} clock_grid_t;

static clock_sample_t clock_sample(const clock_grid_t *grid, int index)
{
    clock_sample_t sample;
    int k=grid->sat-1;

    if (grid->use_clk) {
        const pclk_t *record=grid->nav->pclk+index;
        sample.time=record->time;
        sample.bias=record->clk[k][0];
        sample.sigma=record->std[k][0];
        sample.interval=record->clock_interval[k];
        sample.series=record->clock_series[k];
        sample.flags=record->clock_flags[k];
    }
    else {
        const peph_t *record=grid->nav->peph+index;
        sample.time=record->time;
        sample.bias=record->pos[k][3];
        sample.sigma=record->std[k][3];
        sample.interval=record->clock_interval[k];
        sample.series=record->clock_series[k];
        sample.flags=record->clock_flags[k];
    }
    return sample;
}

static int sample_status(const clock_sample_t *sample)
{
    if (!CLOCK_FINITE(sample->interval)||sample->interval<0.0) return -1;
    return clock_metadata(sample->flags,sample->series,sample->bias,sample->sigma);
}

/* An event splits the series into before and after segments. In either
 * travel direction an event at the earlier epoch belongs to its new
 * segment, while an event at the later epoch prevents crossing. */
static int clock_path_continuous(const clock_grid_t *grid, gtime_t left,
                                 gtime_t right, uint32_t series)
{
    const precise_clock_events_t *events=grid->use_clk?&grid->nav->clk_events:
                                                          &grid->nav->sp3_events;
    return !precise_event_between(events,left,right,grid->sat,series);
}

/* A bracket needs two known, present samples from a continuous series.
 * Count grid slots in the declared scale, while interpolation below
 * uses elapsed GPST seconds. Across a UTC leap second these differences
 * need not agree. An optional rate neighbor cannot invalidate exact bias. */
static int same_clock_interval(const clock_grid_t *grid, const clock_sample_t *left,
                               const clock_sample_t *right)
{
    const precise_clock_events_t *events=grid->use_clk?&grid->nav->clk_events:
                                                          &grid->nav->sp3_events;
    gtime_t a=left->time,b=right->time;
    int status,utc=(left->flags&PRECISE_CLK_GRID_UTC)!=0;
    double resolution=grid->use_clk?1E-6:1E-8,steps;

    if (left->series!=right->series||(right->flags&PRECISE_CLK_BREAK_BEFORE)||
        timediff(b,a)<=0.0||!clock_path_continuous(grid,a,b,left->series)) return 0;
    if (left->interval>0.0&&right->interval>0.0) {
        if (left->interval!=right->interval||utc!=((right->flags&PRECISE_CLK_GRID_UTC)!=0)) return 0;
        if (utc) {
            a=gpst2utc(a);
            b=gpst2utc(b);
        }
        status=precise_grid_span(events,left->series,a,b,left->interval,resolution,&steps);
        if (status<0||(status>0&&steps>=2.0)) return 0;
    }
    return 1;
}

static int clock_exact_rate(const clock_grid_t *grid, int i,
                            const clock_sample_t *sample, double *rate)
{
    clock_sample_t neighbor;

    if (i+1<grid->n) {
        neighbor=clock_sample(grid,i+1);
        if (sample_status(&neighbor)==1&&same_clock_interval(grid,sample,&neighbor)) {
            *rate=(neighbor.bias-sample->bias)/timediff(neighbor.time,sample->time);
            return CLOCK_FINITE(*rate);
        }
    }
    if (i>0) {
        neighbor=clock_sample(grid,i-1);
        if (sample_status(&neighbor)==1&&same_clock_interval(grid,&neighbor,sample)) {
            *rate=(sample->bias-neighbor.bias)/timediff(sample->time,neighbor.time);
            return CLOCK_FINITE(*rate);
        }
    }
    return 0;
}

/* Use the applicable CLK grid in preference to SP3. The caller distinguishes
 * an outage on a covered CLK grid from missing SP3 clock with usable orbit. */
static int clock_interpolate(gtime_t time, const clock_grid_t *grid,
                             sat_state_t *state, double *var)
{
    clock_sample_t sample,left,right;
    int lo=0,hi=grid->n,mid,i,ql,qr,status;
    double dt,delta,span,distance,sigma;

    /* Use 0.5 ns equality to accommodate arithmetic on fractional seconds,
     * below the time resolution of the supported product fields. */
    while (lo<hi) {
        mid=lo+(hi-lo)/2;
        sample=clock_sample(grid,mid);
        if (timediff(sample.time,time)<-PRECISE_CLOCK_TIME_TOL) lo=mid+1; else hi=mid;
    }
    i=lo<grid->n?lo:grid->n-1;
    sample=clock_sample(grid,i);
    if ((i>0&&timediff(sample.time,clock_sample(grid,i-1).time)<=0.0)||
        (i+1<grid->n&&timediff(clock_sample(grid,i+1).time,sample.time)<=0.0)) {
        return -1;
    }
    dt=timediff(time,sample.time);
    if (fabs(dt)<=PRECISE_CLOCK_TIME_TOL||lo==0||lo==grid->n) {
        if ((status=sample_status(&sample))!=1) return status;
        if (dt>PRECISE_CLOCK_TIME_TOL&&!clock_path_continuous(grid,sample.time,time,sample.series)) return 0;
        if (dt<-PRECISE_CLOCK_TIME_TOL&&((sample.flags&PRECISE_CLK_BREAK_BEFORE)||
            !clock_path_continuous(grid,time,sample.time,sample.series))) return 0;
        state->dts[0]=sample.bias;
        state->clock_series=sample.series;
        if (fabs(dt)<=PRECISE_CLOCK_TIME_TOL&&clock_exact_rate(grid,i,&sample,state->dts+1)) {
            state->rate=SAT_RATE_COMPLETE;
        }
        distance=fabs(dt)<=PRECISE_CLOCK_TIME_TOL?0.0:fabs(dt);
        sigma=sample.sigma;
    }
    else {
        left=clock_sample(grid,lo-1);
        right=sample;
        ql=sample_status(&left);
        qr=sample_status(&right);
        if (ql<0||qr<0) return -1;
        if (!ql||!qr||!same_clock_interval(grid,&left,&right)) return 0;
        state->clock_series=left.series;
        delta=timediff(time,left.time);
        span=timediff(right.time,left.time);
        /* Bias is affine on this interval. Either endpoint, or the
         * interpolated result, may legitimately equal zero seconds. */
        state->dts[0]=(left.bias*(-dt)+right.bias*delta)/span;
        state->dts[1]=(right.bias-left.bias)/span;
        if (CLOCK_FINITE(state->dts[1])) state->rate=SAT_RATE_COMPLETE;
        distance=delta<-dt?delta:-dt;
        sigma=delta<-dt?left.sigma:right.sigma;
    }
    /* Convert the product standard deviation from seconds to metres
     * before adding the inherited range-domain time penalty (m/s). */
    *var=SQR(CLIGHT*sigma+EXTERR_CLK*distance);
    return CLOCK_FINITE(state->dts[0])&&CLOCK_FINITE(*var)?1:-1;
}
/* satellite antenna phase center offset ---------------------------------------
* compute satellite antenna phase center offset in ecef
* args   : gtime_t time       I   time (gpst)
*          double *rs         I   satellite position and velocity (ecef)
*                                 {x,y,z,vx,vy,vz} (m|m/s)
*          int    sat         I   satellite number
*          nav_t  *nav        I   navigation data
*          double *dant       I   satellite antenna phase center offset (ecef)
*                                 {dx,dy,dz} (m) (iono-free LC value)
* return : none
* notes  : iono-free LC frequencies defined as follows:
*            GPS/QZSS : L1-L2
*            GLONASS  : G1-G2
*            Galileo  : E1-E5b
*            BDS      : B1I-B2I
*            NavIC    : L5-S
*-----------------------------------------------------------------------------*/
extern void satantoff(gtime_t time, const double *rs, int sat, const nav_t *nav,
                      double *dant)
{
    const pcv_t *pcv=nav->pcvs+sat-1;
    double ex[3],ey[3],ez[3],es[3],r[3],rsun[3],gmst,erpv[5]={0},freq[2];
    double C1,C2,dant1,dant2;
    int i,sys;
    
    trace(4,"satantoff: time=%s sat=%2d\n",time_str(time,3),sat);
    
    dant[0]=dant[1]=dant[2]=0.0;
    
    /* sun position in ecef */
    sunmoonpos(gpst2utc(time),erpv,rsun,NULL,&gmst);
    
    /* unit vectors of satellite fixed coordinates */
    for (i=0;i<3;i++) r[i]=-rs[i];
    if (!normv3(r,ez)) return;
    for (i=0;i<3;i++) r[i]=rsun[i]-rs[i];
    if (!normv3(r,es)) return;
    cross3(ez,es,r);
    if (!normv3(r,ey)) return;
    cross3(ey,ez,ex);
    
    /* iono-free LC coefficients */
    sys=satsys(sat,NULL);
    if (sys==SYS_GPS||sys==SYS_QZS) { /* L1-L2 */
        freq[0]=FREQ1;
        freq[1]=FREQ2;
    }
    else if (sys==SYS_GLO) { /* G1-G2 */
        freq[0]=sat2freq(sat,CODE_L1C,nav);
        freq[1]=sat2freq(sat,CODE_L2C,nav);
    }
    else if (sys==SYS_GAL) { /* E1-E5b */
        freq[0]=FREQ1;
        freq[1]=FREQ7;
    }
    else if (sys==SYS_CMP) { /* B1I-B2I */
        freq[0]=FREQ1_CMP;
        freq[1]=FREQ2_CMP;
    }
    else if (sys==SYS_IRN) { /* B1I-B2I */
        freq[0]=FREQ5;
        freq[1]=FREQ9;
    }
    else return;
    
    C1= SQR(freq[0])/(SQR(freq[0])-SQR(freq[1]));
    C2=-SQR(freq[1])/(SQR(freq[0])-SQR(freq[1]));
    
    /* iono-free LC */
    for (i=0;i<3;i++) {
        dant1=pcv->off[0][0]*ex[i]+pcv->off[0][1]*ey[i]+pcv->off[0][2]*ez[i];
        dant2=pcv->off[1][0]*ex[i]+pcv->off[1][1]*ey[i]+pcv->off[1][2]*ez[i];
        dant[i]=C1*dant1+C2*dant2;
    }
}
/* satellite position/clock by precise ephemeris/clock -------------------------
* compute satellite position/clock with precise ephemeris/clock
* args   : gtime_t time       I   time (gpst)
*          int    sat         I   satellite number
*          nav_t  *nav        I   navigation data
*          int    opt         I   sat postion option
*                                 (0: center of mass, 1: antenna phase center)
*          double *rs         O   sat position and velocity (ecef)
*                                 {x,y,z,vx,vy,vz} (m|m/s)
*          double *dts        O   sat clock {bias,drift} (s|s/s)
*          double *var        O   sat position and clock error variance (m^2)
*                                 (NULL: no output)
* return : status (1:ok,0:error or data outage)
* notes  : clock includes relativistic correction but does not contain code bias
*          load sorted unique epochs with readsp3() and optionally readrnxc(),
*          or provide caller-owned arrays with initialized clock metadata
*          if precise clocks are not set, clocks in sp3 are used instead
*-----------------------------------------------------------------------------*/
/* Preserve the existing SP3 orbit and 1 ms velocity estimate. At the
 * coverage limit use the available side of the same orbit model. */
static int precise_orbit(gtime_t time, int sat, const nav_t *nav, int opt,
                         double *rs, double *var)
{
    double p[3],offset[3]={0},step=1E-3;
    int i;

    if (!pephpos(time,sat,nav,rs,var)) return 0;
    if (!pephpos(timeadd(time,step),sat,nav,p,NULL)) {
        step=-step;
        if (!pephpos(timeadd(time,step),sat,nav,p,NULL)) return 0;
    }
    if (opt) satantoff(time,rs,sat,nav,offset);
    for (i=0;i<3;i++) {
        rs[i+3]=(p[i]-rs[i])/step;
        rs[i]+=offset[i];
        if (!CLOCK_FINITE(rs[i])||!CLOCK_FINITE(rs[i+3])) return 0;
    }
    return 1;
}

static double precise_relativity(const double *rs)
{
    return -2.0*dot(rs,rs+3,3)/SQR(CLIGHT);
}

/* Differentiate the same relativistic bias used at the nominal state,
 * separately from the raw clock bracket. No clock sample is taken at the
 * differentiation epochs. Central and one-sided formulas have O(h^2)
 * truncation error; the latter is used only with usable orbit support. */
static int precise_relative_rate(gtime_t t, int sat, const nav_t *nav, int opt,
                                 double nominal, double *rate)
{
    /* The 2 s sweep reduced subtraction noise from the inherited 1 ms
     * velocity difference while remaining local on the tested orbits. */
    const double h=2.0;
    double after[6],before[6],far[6],sign;
    int have_after=precise_orbit(timeadd(t,h),sat,nav,opt,after,NULL);
    int have_before=precise_orbit(timeadd(t,-h),sat,nav,opt,before,NULL);

    if (have_before&&have_after) {
        *rate=(precise_relativity(after)-precise_relativity(before))/(2.0*h);
        return CLOCK_FINITE(*rate);
    }
    if (!have_after&&!have_before) return 0;
    sign=have_after?1.0:-1.0;
    if (!precise_orbit(timeadd(t,2.0*sign*h),sat,nav,opt,far,NULL)) return 0;
    *rate=sign*(-3.0*nominal+4.0*precise_relativity(have_after?after:before)-
                precise_relativity(far))/(2.0*h);
    return CLOCK_FINITE(*rate);
}

extern sat_clock_status_t peph2pos_state(gtime_t time, int sat, const nav_t *nav,
                                        int opt, sat_state_t *state)
{
    clock_grid_t grid;
    sat_state_t result={0};
    double varc=0.0,rel,rate;
    int status;

    memset(state,0,sizeof(*state));
    state->time=time;
    state->svh=-1;
    result.time=time;
    if (!nav||sat<=0||MAXSAT<sat||
        !precise_orbit(time,sat,nav,opt,result.rs,&result.var)||
        !CLOCK_FINITE(result.var)) return state->status;
    if (nav->nc<0||(nav->nc>0&&!nav->pclk)) {
        trace(2,"precise state: inconsistent CLK grid sat=%d\n",sat);
        return state->status=SAT_CLOCK_BAD_METADATA;
    }

    grid.nav=nav;
    grid.sat=sat;
    grid.use_clk=nav->pclk&&nav->nc>=2&&
        timediff(time,nav->pclk[0].time)>=-PRECISE_MAXDTE&&
        timediff(time,nav->pclk[nav->nc-1].time)<=PRECISE_MAXDTE;
    grid.n=grid.use_clk?nav->nc:nav->ne;
    status=clock_interpolate(time,&grid,&result,&varc);
    if (status<0) {
        trace(2,"precise state: invalid required clock metadata sat=%d\n",sat);
        return state->status=SAT_CLOCK_BAD_METADATA;
    }
    if (!status) {
        if (grid.use_clk) {
            trace(3,"precise state: covered CLK outage sat=%d\n",sat);
            return state->status;
        }
        result.status=SAT_CLOCK_ORBIT_ONLY;
        *state=result;
        return state->status;
    }
    rel=precise_relativity(result.rs);
    result.dts[0]+=rel;
    if (!CLOCK_FINITE(result.dts[0])) return state->status;
    if (result.rate==SAT_RATE_COMPLETE&&
        precise_relative_rate(time,sat,nav,opt,rel,&rate)&&
        CLOCK_FINITE(result.dts[1]+rate)) {
        result.dts[1]+=rate;
    }
    else {
        result.rate=SAT_RATE_UNAVAILABLE;
        result.dts[1]=0.0; /* unpopulated, only the status describes validity */
    }
    /* The existing precise product model neglects orbit-clock covariance. */
    result.var+=varc;
    result.source=grid.use_clk?SAT_CLOCK_CLK:SAT_CLOCK_SP3;
    result.status=SAT_CLOCK_BIAS;
    *state=result;
    return state->status;
}

extern int peph2pos(gtime_t time, int sat, const nav_t *nav, int opt,
                    double *rs, double *dts, double *var)
{
    sat_state_t state;

    peph2pos_state(time,sat,nav,opt,&state);
    if (state.status!=SAT_CLOCK_BIAS||state.rate!=SAT_RATE_COMPLETE) {
        memset(rs,0,6*sizeof(double));
        memset(dts,0,2*sizeof(double));
        if (var) *var=0.0;
        return 0;
    }
    memcpy(rs,state.rs,sizeof(state.rs));
    memcpy(dts,state.dts,sizeof(state.dts));
    if (var) *var=state.var;
    return 1;
}
