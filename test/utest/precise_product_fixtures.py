"""Generate fixed-column SP3 and compact CLK products for the native tests."""
from datetime import datetime, timedelta
from pathlib import Path
import sys

out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("fixtures")
out.mkdir(exist_ok=True)
epoch = datetime(2024, 2, 6, 3, 46, 40)
leap = datetime(2017, 1, 1)
gps_start = datetime(1980, 1, 6)
mjd_start = datetime(1858, 11, 17)

def tag(t):
    return t.strftime("%Y %m %d %H %M") + f" {(t.second+t.microsecond*1e-6):11.8f}"

def sp3(name, offsets, *, interval=60., scale="GPS", version="d",
        rows=(("G01", 26560., "0.0", "", False),), start=epoch, mode="P"):
    dates = [start + timedelta(seconds=x) for x in offsets]
    first = dates[0]
    tow = (first - gps_start).total_seconds()
    day = (first - mjd_start).total_seconds()/86400
    lines = [f"#{version}{mode}{tag(first)} {len(dates):7d} ORBIT IGS20 FIT TEST",
             f"## {int(tow//604800):4d} {tow%604800:15.8f} {interval:14.8f} {int(day):5d} {day%1:15.13f}"]
    ids = "".join(r[0] for r in rows) + "  0" * (17-len(rows))
    for j in range(5):
        count = f"{len(rows):3d}" if not j else "   "
        lines.append(f"+  {count}   " + (ids if not j else "  0" * 17))
    lines.extend("++       " + "  0" * 17 for _ in range(5))
    if scale is not None:
        lines.extend([f"%c G  cc {scale} ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc",
                      "%c cc cc ccc ccc cccc cccc cccc cccc ccccc ccccc ccccc ccccc",
                      "%f  1.2500000  1.025000000  0.00000000000  0.000000000000000",
                      "%f  0.0000000  0.000000000  0.00000000000  0.000000000000000",
                      "%i    0    0    0    0      0      0      0      0         0",
                      "%i    0    0    0    0      0      0      0      0         0"])
    lines.extend(["/* Independent RTKLIB product fixture", "/*", "/*", "/*"])
    for date in dates:
        lines.append("*  " + tag(date))
        for sid, z, bias, exponent, event in rows:
            if callable(bias):
                bias = bias((date-start).total_seconds())
            lines.append(f"P{sid}{0.:14.6f}{0.:14.6f}{z:14.6f}{bias:>14s}{'':10}{exponent:>3} {'E' if event else ' '}".rstrip())
            if mode == "V":
                lines.append(f"V{sid}{0.:14.6f}{0.:14.6f}{0.:14.6f}{0.:14.6f}")
    (out/(name+".sp3")).write_text("\n".join(lines + ["EOF", ""]))

def clk(name, offsets, *, version="3.00", system="G", scale=None,
        rows=(("G01", (1e-9, 2e-9)),), remainder=True):
    lines = [f"{version:>9}{'':11}CLOCK DATA{'':10}{system:19} RINEX VERSION / TYPE",
             f"{'008 Independent audit':60}PGM / RUN BY / DATE"]
    if scale:
        lines.append(f"   {scale:57}TIME SYSTEM ID")
    lines.extend([f"{'     1    AS':60}# / TYPES OF DATA",
                  f"{'AUD  INDEPENDENT AUDIT':60}ANALYSIS CENTER",
                  f"{len(rows):6}{'':54}# OF SOLN SATS",
                  f"{' '.join(sid for sid, _ in rows):60}PRN LIST",
                  f"{'':60}END OF HEADER"])
    for x in offsets:
        t = epoch + timedelta(seconds=x)
        for sid, values in rows:
            if callable(values):
                values = values(x)
            timestamp = t.strftime("%Y %m %d %H %M") + f"{t.second+t.microsecond*1e-6:10.6f}"
            data = " ".join(f"{v:19.12E}" for v in values[:2])
            lines.append(f"AS {sid}  {timestamp}{len(values):3d}   {data}")
            if len(values) > 2 and remainder:
                lines.append(" ".join(f"{v:19.12E}" for v in values[2:]))
    (out/(name+".clk")).write_text("\n".join(lines)+"\n")

sp3("all", range(-360, 421, 60))
sp3("a", range(-360, 1, 60))
sp3("b", range(120, 421, 60))
sp3("adjacent", range(60, 421, 60))
sp3("fix", [60])
sp3("offgrid", [15])
sp3("cadence_30", range(120, 301, 30), interval=30.)
sp3("fractional_a", [x+.123456 for x in range(-360,1,60)])
sp3("fractional_b", [120.123456,180.123456,240.123456,300.123456,360.123456,420.123456])
sp3("evt-a", [60], rows=(("G01", 0., "999999", "", True),))
sp3("evt-z", range(-360, 421, 60))
sp3("evt-edge", [440], rows=(("G01", 0., "999999", "", True),))
sp3("evt2", [60], rows=(("G02", 0., "999999", "", True),))
sp3("evt-duplicate-bias", [60], rows=(("G01", 26560., "12.0", "", False),))
sp3("legacy-a", [-60, 0], version="a", scale=None, rows=(("  1", 26560., "0.0", "", False),))
sp3("legacy-b", [-60, 0], version="b", scale=None)
sp3("velocity", [-60, 0], version="c", mode="V")
sp3("bad-time", [-60, 0], scale="TAI")
sp3("bad-date", [-60, 0])
f = out/"bad-date.sp3"
f.write_text(f.read_text().replace("2024 02 06","2024 02 31",1))
sp3("utc", range(-360, 421, 60), scale="UTC", start=leap)
sp3("utc_gap", [x for x in range(-360, 421, 60) if x], scale="UTC", start=leap)
sp3("utc_mend", [0], scale="UTC", start=leap)
sp3("zero_interval", [-60,0], interval=0.)
sp3("unsup_sat", [-60,0], rows=(("G00", 26560., "1.0", "", False),))
sp3("outage", [-60,0], rows=(("G01", 26560., "0.0", "", False),
                               ("G02", 0., "999999", "", False)))
sp3("empty_numeric", [-60,0], rows=(("G01", 0., "999999", "", False),))
for key, exponent in (("blank",""),("zero","0"),("positive","219"),
                      ("reserved","999"),("garbage","bad"),("decimal","1.0"),("scientific","1e2")):
    sp3("unc_"+key, [0], rows=(("G01", 26560., "0.0", exponent, False),))
for key, version, system, scale, sat in [
    ("legacy-2","2.00","",None,"G01"),("gps-302","3.02","G",None,"G01"),
    ("qzss-302","3.02","J",None,"J01"),("bad-qzss","3.00","J",None,"J01"),
    ("glo-default","3.02","R",None,"R01"),("bad-mixed","3.00","M",None,"G01"),
    ("gps-explicit","3.00","G","GPS","G01"),("utc-300","3.00","G","UTC","G01"),
    ("unsupported-304","3.04","G","GPS","G01"),("invalid_sat","3.00","G","GPS","G00")]:
    clk(key, [0,60], version=version, system=system, scale=scale, rows=((sat, (0.,2e-9)),))
clk("mixed-explicit", [0,60], system="M", scale="GPS",
    rows=(("G01", (0.,2e-9)), ("R01", (2e-9,3e-9))))
clk("continuation", [0,60], rows=(("G01", (1e-9,2e-9,3e-12,4e-12,5e-15,6e-15)),))
clk("short-continuation", [0,60], rows=(("G01", (1e-9,2e-9,3e-12)),), remainder=False)
clk("clock-a", [-60,0], rows=(("G01", (0.,2e-9)),))
clk("clock-b", [120,180], rows=(("G01", (12e-9,2e-9)),))
clk("clock-fix", [60], rows=(("G01", (6e-9,2e-9)),))
clk("clk-adjacent", [60,120], rows=(("G01", (6e-9,2e-9)),))
clk("clock-skew", [15], rows=(("G01", (1e-9,2e-9)),))
clk("clock-round-a", [-60+.123456,.123456])
clk("clock-round-b", [120.123457,180.123457])
clk("clock-irregular", [-60,0,17,39,121], rows=(("G01", (0.,2e-9)),))

sp3("event-leading", [-380], rows=(("G01", 0., "999999", "", True),))
sp3("event-first", [-360], rows=(("G01", 26560., "0.0", "", True),))
sp3("clock_only", [0, 60], rows=(("G01", 0., "1.0", "", False),))
sp3("orbit_only", [0, 60], rows=(("G01", 26560., "999999", "", False),))
sp3("disabled-system", [0, 60], rows=(("G01", 26560., "0.0", "", False),
                                       ("L01", 26560., "1.0", "", False)))
sp3("exponent_interval", [0, 60])
path = out/"exponent_interval.sp3"
lines = path.read_text().splitlines()
lines[1] = lines[1][:24] + f"{'6e1':>14}" + lines[1][38:]
path.write_text("\n".join(lines) + "\n")
clk("negative-continuation", [0, 60],
    rows=(("G01", (1e-9, 2e-9, 3e-12, -4e-12)),))
path = out/"malformed-continuation.clk"
path.write_text((out/"continuation.clk").read_text().replace("3.000000000000E-12", "X.000000000000E-12"))
sp3("utc_leap_label", [0], scale="UTC", start=leap)
path = out/"utc_leap_label.sp3"
path.write_text(path.read_text().replace(tag(leap), "2016 12 31 23 59 60.00000000"))
sp3("invalid_leap_label", [0], scale="UTC", start=leap)
path = out/"invalid_leap_label.sp3"
path.write_text(path.read_text().replace(tag(leap), "2016 12 30 23 59 60.00000000"))

clk("clock-30", [120, 150, 180], rows=(("G01", (12e-9, 2e-9)),))
clk("clock-round-wide", [0, 60.000001, 179.999999])
clk("disabled-only", [0, 60], system="R", scale="GPS",
    rows=(("R01", (1e-9, 2e-9)),))
sp3("event-plus-empty", [440, 500], rows=(("G01", 0., "999999", "", True),))
path = out/"event-plus-empty.sp3"
lines = path.read_text().splitlines()
lines[-2] = lines[-2][:-1].rstrip()
path.write_text("\n".join(lines) + "\n")

sp3("legacy-b-integer", [-60, 0], version="b", scale=None,
    rows=(("G 1", 26560., "0.0", "", False),))
sp3("overprecision_interval", [0, 60])
path = out/"overprecision_interval.sp3"
lines = path.read_text().splitlines()
lines[1] = lines[1][:24] + f"{'60.000000000':>14}" + lines[1][38:]
path.write_text("\n".join(lines) + "\n")

def live_bias_ns(offset):
    return 5 + offset / 60 + (100 if offset >= 60 else 0)

sp3("live-orbit-numerical", range(-360, 421, 60),
    rows=(("G01", 26560., lambda x: f"{live_bias_ns(x)*1e-3:.6f}", "", False),
          ("G02", 26560., "0.0045", "", False)))
sp3("live-orbit-breaks", [-380, 60, 440, 1321],
    rows=(("G01", 0., "999999", "", True),))
for name in ("live-clock-active", "live-clock-replacement"):
    clk(name, [-60, 0, 60, 120],
        rows=(("G01", lambda x: (live_bias_ns(x)*1e-9,)), ("G02", (4.5e-9,))))
with (out/"live-clk-breaks.txt").open("w") as f:
    for offset in (-80, 60, 125, 1021):
        elapsed = int((epoch - gps_start).total_seconds()) + offset
        week, tow = divmod(elapsed, 604800)
        print(week, tow, "G01", file=f)
