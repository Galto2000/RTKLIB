# makefile for rtklib unit test

SRC    = ../../src
#CFLAGS = -Wall -O3 -ansi -pedantic -I$(SRC) -DENAGLO
CFLAGS = -Wall -O3 -ansi -pedantic -I$(SRC) -DTRACE -DENAGLO -DENAQZS
LDLIBS = -lm -llapack -lblas
CC = gcc

BIN    = t_matrix t_time t_coord t_rinex t_lambda t_atmos t_misc t_preceph t_gloeph \
t_geoid t_ppp t_ionex t_tle

all        : $(BIN)
t_matrix   : t_matrix.o rtkcmn.o preceph.o
t_time     : t_time.o rtkcmn.o preceph.o
t_coord    : t_coord.o rtkcmn.o geoid.o preceph.o
t_rinex    : t_rinex.o rtkcmn.o rinex.o preceph.o
t_lambda   : t_lambda.o rtkcmn.o lambda.o preceph.o
t_atmos    : t_atmos.o rtkcmn.o preceph.o
t_misc     : t_misc.o rtkcmn.o preceph.o
t_preceph  : t_preceph.o rtkcmn.o preceph.o rinex.o ephemeris.o sbas.o qzslex.o
t_gloeph   : t_gloeph.o rtkcmn.o rinex.o ephemeris.o sbas.o preceph.o qzslex.o
t_geoid    : t_geoid.o rtkcmn.o preceph.o geoid.o
t_ppp      : t_ppp.o rtkcmn.o ephemeris.o preceph.o sbas.o ionex.o pntpos.o ppp.o ppp_ar.o qzslex.o
t_ppp      : lambda.o
t_ionex    : t_ionex.o rtkcmn.o preceph.o ionex.o
t_tle      : t_tle.o rtkcmn.o rinex.o ephemeris.o sbas.o preceph.o tle.o

# Focused point-position regression; independent of the legacy all/utest targets.
# t_pntpos.c includes pntpos.c to exercise its file-local estimator directly.
PNT_SOURCES = $(SRC)/rtkcmn.c $(SRC)/ephemeris.c $(SRC)/preceph.c \
              $(SRC)/sbas.c $(SRC)/ionex.c
PNT_FLAGS = -std=gnu99 -Wall -Wextra -O2 -g -DTRACE \
            -DENAGLO -DENAQZS -DENAGAL -DENACMP -DENAIRN -DNFREQ=5

t_pntpos: t_pntpos.c $(SRC)/pntpos.c $(SRC)/rtklib.h $(SRC)/precise_clock.h $(PNT_SOURCES)
	$(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -o $@ \
	    t_pntpos.c $(PNT_SOURCES) $(LDFLAGS) -lm -lrt -pthread

.PHONY: check-pntpos
check-pntpos: t_pntpos
	./t_pntpos

CLOCK_CORE = $(PNT_SOURCES) $(SRC)/rinex.c
CLOCK_TESTS = t_satclock.c t_satclock_diff.c t_satclock_ppp.c
CLOCK_SUPPORT = $(SRC)/lambda.c $(SRC)/ppp_ar.c $(SRC)/tides.c
CLOCK_C_OBJECTS = $(patsubst $(SRC)/%.c,t_satclock_%.o,$(CLOCK_CORE))

t_satclock: $(CLOCK_TESTS) $(CLOCK_CORE) $(CLOCK_SUPPORT) $(SRC)/pntpos.c \
            $(SRC)/rtkpos.c $(SRC)/ppp.c $(SRC)/rtklib.h $(SRC)/precise_clock.h
	$(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -o $@ \
	    $(CLOCK_TESTS) $(CLOCK_CORE) $(CLOCK_SUPPORT) $(LDFLAGS) -lm -lrt -pthread

t_satclock_%.o: $(SRC)/%.c $(SRC)/rtklib.h $(SRC)/precise_clock.h
	$(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -c $< -o $@

t_satclock_cpp: t_satclock_cpp.cpp $(CLOCK_C_OBJECTS)
	$(CXX) $(CPPFLAGS) $(filter-out -std=gnu99,$(PNT_FLAGS)) -std=c++11 -I$(SRC) \
	    -o $@ $^ $(LDFLAGS) -lm -lrt -pthread

t_product_replace: t_product_replace.c $(CLOCK_CORE) $(SRC)/rtksvr.c $(SRC)/rtklib.h $(SRC)/precise_clock.h
	$(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -ffunction-sections -fdata-sections \
	    -o $@ t_product_replace.c $(CLOCK_CORE) $(LDFLAGS) \
	    -Wl,--gc-sections,--wrap=realloc -lm -lrt -pthread

.PHONY: check-sat-clock
check-sat-clock: t_satclock t_satclock_cpp t_product_replace
	@tmp=$$(mktemp -d) && trap 'rm -rf "$$tmp"' EXIT && \
	    cd "$$tmp" && "$(CURDIR)/t_satclock" && "$(CURDIR)/t_satclock_cpp" && \
	    "$(CURDIR)/t_product_replace"

t_product_matrix: t_product_matrix.c $(CLOCK_CORE) $(SRC)/rtksvr.c $(SRC)/rtklib.h $(SRC)/precise_clock.h
	$(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -ffunction-sections -fdata-sections \
	    -o $@ t_product_matrix.c $(CLOCK_CORE) $(LDFLAGS) -Wl,--gc-sections -lm -lrt -pthread

t_product_disabled: t_product_disabled.c $(SRC)/rtkcmn.c $(SRC)/rinex.c $(SRC)/rtklib.h $(SRC)/precise_clock.h
	$(CC) $(CPPFLAGS) $(filter-out -DENAGLO,$(PNT_FLAGS)) -I$(SRC) \
	    -o $@ t_product_disabled.c $(SRC)/rtkcmn.c $(SRC)/rinex.c $(LDFLAGS) -lm -lrt -pthread

PYTHON ?= python3
.PHONY: check-product-matrix
check-product-matrix: t_product_matrix t_product_disabled
	@tmp=$$(mktemp -d) && trap 'rm -rf "$$tmp"' EXIT && \
	    cd "$$tmp" && $(PYTHON) "$(CURDIR)/precise_product_fixtures.py" && \
	    "$(CURDIR)/t_product_matrix" && "$(CURDIR)/t_product_disabled"

# The application is built separately with its established GCC makefile.
.PHONY: check-precise-app
check-precise-app:
	sh check-precise-app.sh "$(CURDIR)/../../app/consapp/rnx2rtkp/gcc/rnx2rtkp" "$(CURDIR)/../data" "$(PYTHON)"

# Run against the application built by the established GCC makefile.
.PHONY: check-sat-trace
check-sat-trace:
	@tmp=$$(mktemp -d) && trap 'rm -rf "$$tmp"' EXIT && \
	    $(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -o "$$tmp/t_sat_trace" \
	        t_sat_trace.c $(PNT_SOURCES) $(LDFLAGS) -lm -lrt -pthread && \
	    cd "$$tmp" && ./t_sat_trace fixture.trace && \
	    $(PYTHON) "$(CURDIR)/check-sat-trace.py" \
	        "$(CURDIR)/../../app/consapp/rnx2rtkp/gcc/rnx2rtkp" "$(CURDIR)/../data" fixture.trace

# The fixture includes the relative solver to test its file-local stages.
.PHONY: check-rtk-validity
check-rtk-validity:
	@tmp=$$(mktemp -d) && trap 'rm -rf "$$tmp"' EXIT && \
	    $(CC) $(CPPFLAGS) $(PNT_FLAGS) -I$(SRC) -ffunction-sections -fdata-sections \
	        -o "$$tmp/t_rtk_validity" t_rtk_validity.c $(PNT_SOURCES) $(SRC)/ppp.c $(SRC)/tides.c \
	        $(LDFLAGS) -Wl,--gc-sections -lm -lrt -pthread && "$$tmp/t_rtk_validity"

rtkcmn.o   : $(SRC)/rtklib.h $(SRC)/rtkcmn.c
	$(CC) -c $(CFLAGS) $(SRC)/rtkcmn.c
rinex.o    : $(SRC)/rtklib.h $(SRC)/rinex.c
	$(CC) -c $(CFLAGS) $(SRC)/rinex.c
rtkpos.o   : $(SRC)/rtklib.h $(SRC)/rtkpos.c
	$(CC) -c $(CFLAGS) $(SRC)/rtkpos.c
lambda.o   : $(SRC)/rtklib.h $(SRC)/lambda.c
	$(CC) -c $(CFLAGS) $(SRC)/lambda.c
geoid.o    : $(SRC)/rtklib.h $(SRC)/geoid.c
	$(CC) -c $(CFLAGS) $(SRC)/geoid.c
ephemeris.o: $(SRC)/rtklib.h $(SRC)/ephemeris.c
	$(CC) -c $(CFLAGS) $(SRC)/ephemeris.c
sbas.o     : $(SRC)/rtklib.h $(SRC)/sbas.c
	$(CC) -c $(CFLAGS) $(SRC)/sbas.c
preceph.o  : $(SRC)/rtklib.h $(SRC)/preceph.c
	$(CC) -c $(CFLAGS) $(SRC)/preceph.c
ppp.o      : $(SRC)/rtklib.h $(SRC)/ppp.c
	$(CC) -c $(CFLAGS) $(SRC)/ppp.c
ppp_ar.o   : $(SRC)/rtklib.h $(SRC)/ppp_ar.c
	$(CC) -c $(CFLAGS) $(SRC)/ppp_ar.c
pntpos.o   : $(SRC)/rtklib.h $(SRC)/pntpos.c
	$(CC) -c $(CFLAGS) $(SRC)/pntpos.c
ionex.o    : $(SRC)/rtklib.h $(SRC)/ionex.c
	$(CC) -c $(CFLAGS) $(SRC)/ionex.c
tle.o      : $(SRC)/rtklib.h $(SRC)/tle.c
	$(CC) -c $(CFLAGS) $(SRC)/tle.c
qzslex.o   : $(SRC)/rtklib.h $(SRC)/qzslex.c
	$(CC) -c $(CFLAGS) $(SRC)/qzslex.c

utest : utest1 utest2 utest3 utest4 utest5 utest6 utest7 utest8
utest : utest9 utest10 utest11 utest12 utest14

utest1 :
	./t_matrix  > utest1.out
utest2 :
	./t_time    > utest2.out
utest3 :
	./t_coord   > utest3.out
utest4 :
	./t_rinex   > utest4.out
utest5 :
	./t_lambda  > utest5.out
utest6 :
	./t_atmos   > utest6.out
utest7 :
	./t_misc    > utest7.out
utest8 :
	./t_preceph > utest8.out
utest9 :
	./t_gloeph  > utest9.out
utest10 :
#	./t_geoid   > utest10.out
utest11 :
	./t_ppp     > utest11.out
utest12 :
	./t_ionex   > utest12.out
utest14 :
	./t_tle     > utest14.out

clean :
	rm -f *.o *.out *.exe $(BIN) t_pntpos t_satclock t_satclock_cpp t_product_replace t_product_matrix t_product_disabled *.stackdump gmon.out
