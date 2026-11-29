/* Internal helpers shared by the precise clock product readers. */
#ifndef RTKLIB_PRECISE_CLOCK_H
#define RTKLIB_PRECISE_CLOCK_H

#include "rtklib.h"
#include <float.h>
#include <limits.h>

/* The established GCC application builds in C90 mode. */
#define CLOCK_FINITE(x) ((x)>=-DBL_MAX&&(x)<=DBL_MAX)

/* Explicit loader IDs occupy the low half of uint32_t. Automatically
 * assigned IDs occupy the high half so independent loads cannot alias them. */
#define CLOCK_AUTO_ID ((uint32_t)0x80000000u)

/* Maximum precise orbit/clock extrapolation in seconds. Comparisons around
 * a clock epoch or event allow half a nanosecond of arithmetic roundoff. */
#define PRECISE_MAXDTE 900.0
#define PRECISE_CLOCK_TIME_TOL 5E-10

int precise_integer_field(const char *line, int offset, int width, int *value);
int precise_satellite_id(const char *id, int sp3);
int clock_field(const char *line, int offset, int width, double *value);
int clock_metadata(uint8_t flags, uint32_t series, double bias, double sigma);
int clock_series_config(const char *name, uint32_t *series);
int precise_load_sp3(const char *file, nav_t *nav, int opt, uint32_t *loaded_series,
                     const char **why);
int precise_load_clk(const char *file, nav_t *nav, uint32_t *loaded_series,
                     const char **why);
int precise_epoch(const char *line, int offset, int width, gtime_t *time, int *leap);
int precise_epoch_gpst(gtime_t *time, int utc, int leap);
int precise_has_orbit(const nav_t *nav);
uint32_t precise_metadata_max_series(const precise_clock_events_t *events);
int precise_grid_inherit(precise_clock_events_t *dest, const precise_clock_events_t *src);
int precise_metadata_copy(precise_clock_events_t *dest, const precise_clock_events_t *src);
int precise_grid_declare(precise_clock_events_t *events, gtime_t origin, int utc,
                         double interval, uint32_t series, double resolution, const char **why);
int precise_grid_steps(gtime_t origin, gtime_t time, double interval, double resolution,
                       double *steps);
int precise_grid_span(const precise_clock_events_t *events, uint32_t series, gtime_t left,
                      gtime_t right, double interval, double resolution, double *steps);
int precise_product_type(const char *file);
int precise_event_add(precise_clock_events_t *events, gtime_t time, int sat, uint32_t series);
void precise_event_sort(precise_clock_events_t *events);
int precise_event_between(const precise_clock_events_t *events, gtime_t left,
                          gtime_t right, int sat, uint32_t series);
int precise_buffer_copy(void **dest, const void *src, int count, size_t size);
void satposs_arrays(gtime_t time, const obsd_t *obs, int n, const nav_t *nav,
                    int ephopt, double *rs, double *dts, double *var, int *svh,
                    sat_rate_status_t *rates);

#endif
