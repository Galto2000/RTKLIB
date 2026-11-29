"""Verify the satellite batch trace from state APIs and both CLI estimators."""
from datetime import datetime
from pathlib import Path
import re
import subprocess
import sys

TIME = r"\d{4}/\d\d/\d\d \d\d:\d\d:\d\d"
MSEC = TIME + r"\.\d{3}"
USEC = TIME + r"\.\d{6}"
DEC = r"-?\d+\.\d{3}"
HEADER = re.compile(rf"3 satposs : teph=({MSEC}) n=(\d+) ephopt=(\d+)")
ROW = re.compile(rf"4 ({USEC}) sat= *(\d+) rs= *({DEC}) +({DEC}) +({DEC})"
                 rf" dts= *({DEC}) var= *({DEC}) svh=([0-9A-F]{{2,}})")
STATUS = re.compile(rf"4 satposs: ({USEC}) sat=(\d+) bias_ns=(-?\d+\.\d{{9}})"
                    r" var=(-?\d+\.\d{6}) status=(\d+) rate=(\d+) source=(\d+)"
                    r" series=(\d+) obs=(\d+) rcv=(\d+) tx=([01])")
SELECTED = re.compile(rf"4 seleph selected: sat= *(\d+) iode=(\d+) toe=({MSEC}) index=(\d+)")
BREAK = re.compile(r"3 (?:rtkpos  : |pntpos  : |relpos  : )")
OBSERVATION = re.compile(rf" \( *\d+\) ({MSEC}) G(\d\d) rcv([12]) ")
PNT = re.compile(rf"3 pntpos  : tobs=({MSEC}) n=(\d+)")
RTK = re.compile(rf"3 rtkpos  : time=({MSEC}) n=(\d+)")
RELATIVE = re.compile(r"3 relpos  : nx=\d+ nu=(\d+) nr=(\d+)")


def check_batches(lines, trace_name):
    headers = [i for i, line in enumerate(lines) if HEADER.fullmatch(line)]
    assert headers, f"{trace_name}: missing level-3 satellite batch header"
    batches = {}
    for start, end in zip(headers, headers[1:] + [len(lines)]):
        teph, count, mode = HEADER.fullmatch(lines[start]).groups()
        rows = []
        selected = []
        i = start + 1
        while i < end and not BREAK.match(lines[i]):
            if match := SELECTED.fullmatch(lines[i]):
                selected.append(match.groups())
            if match := ROW.fullmatch(lines[i]):
                info = STATUS.fullmatch(lines[i + 1])
                assert info, (trace_name, i, "missing adjacent status")
                epoch, sat, x, y, z, bias, var, health = match.groups()
                stamp, sat_info, bias_info, var_info, status, rate, source, series, obs, rcv, tx = info.groups()
                assert (epoch, sat) == (stamp, sat_info)
                assert abs(float(bias) - float(bias_info)) <= 0.000501
                assert abs(float(var) - float(var_info)) <= 0.000501
                assert int(obs) == len(rows) + 1
                assert all(record[0] == sat for record in selected)
                rows.append((epoch, int(sat), tuple(map(float, (x, y, z))), float(bias),
                             float(var), int(health, 16), int(status), int(rate),
                             int(source), int(series), int(rcv), int(tx), selected))
                selected = []
                i += 1
            else:
                assert not STATUS.fullmatch(lines[i]), (trace_name, i, "status without row")
            i += 1
        assert len(rows) == int(count), (trace_name, teph, count, len(rows))
        batches[start] = (teph, int(mode), rows)
    return batches


def check_fixture(path):
    batches = check_batches(path.read_text().splitlines(), path)
    assert len(batches) == 3
    for teph, mode, rows in batches.values():
        assert teph == "2024/02/06 03:46:40.000" and mode == 1
        assert [(row[1], row[10]) for row in rows] == [(2, 2), (1, 1), (2, 1), (3, 1), (4, 1)]
        for index in (0, 2):
            epoch, _, pos, bias, var, health, status, rate, source, series, _, tx, selected = rows[index]
            assert epoch == teph + "000"
            assert pos == (0.0, 0.0, 26560000.0) and bias == 20.0 and var > 0.0 and health == 0
            assert (status, rate, source, series, tx) == (2, 0, 2, 73, 1)
            assert selected == [("2", "27", teph, "1")]
        for index, tx, selected in ((1, 0, []), (3, 1, [("3", "28", teph, "2")]), (4, 0, [])):
            row = rows[index]
            assert row[0] == (teph + "000" if tx else "2024/02/06 03:46:40.125000")
            assert row[2:5] == ((0.0, 0.0, 0.0), 0.0, 0.0) and row[5] > 0xFF
            assert row[6:10] == (0, 0, 0, 0) and row[11:] == (tx, selected)
    print("PASS precise bias-only and rejected states through estimator, legacy and status batch APIs")


def check_positioning(app, data, relative):
    path = Path("relative.pos" if relative else "standalone.pos")
    args = ["-p", "2", "-r", "-3978242.4348", "3382841.1715", "3649902.7667"] if relative else ["-p", "0"]
    args += ["-ts", "2005/04/02", "00:00:00", "-te", "2005/04/02", "00:01:00", "-x", "4", "-o", str(path)]
    args += [data / "07590920.05o"]
    if relative:
        args += [data / "30400920.05o"]
    args += [data / "30400920.05n"]
    subprocess.run([app, *args], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    assert sum(1 for line in path.read_text().splitlines() if line and not line.startswith("%")) == 3

    trace = path.with_suffix(".pos.trace")
    lines = trace.read_text().splitlines()
    batches = check_batches(lines, trace)
    expected = {}
    observations = []
    teph = ""
    for i, line in enumerate(lines):
        if match := RTK.fullmatch(line):
            teph, count = match.groups()
            assert lines[i + 1] == "4 obs="
            observed = [OBSERVATION.match(x).groups() for x in lines[i + 2:i + 2 + int(count)]]
            assert all(time == teph for time, _, _ in observed)
            observations = [(int(sat), int(rcv)) for _, sat, rcv in observed]
        if match := PNT.fullmatch(line):
            time, count = match.groups()
            assert teph == time
            expected[i + 1] = (time, observations[:int(count)])
        if match := RELATIVE.fullmatch(line):
            nu, nr = map(int, match.groups())
            assert len(observations) == nu + nr
            assert [rcv for _, rcv in observations] == [1] * nu + [2] * nr
            expected[i + 1] = (teph, observations)
    assert len(expected) == (6 if relative else 3)
    assert batches.keys() == expected.keys(), (trace, batches.keys(), expected.keys())
    for start, (epoch, order) in expected.items():
        teph, mode, rows = batches[start]
        assert teph == epoch and mode == 0
        assert [(row[1], row[10]) for row in rows] == order
        rx = datetime.strptime(teph, "%Y/%m/%d %H:%M:%S.%f")
        for time, _, _, _, var, health, status, rate, source, series, _, tx, selected in rows:
            transmit = datetime.strptime(time, "%Y/%m/%d %H:%M:%S.%f")
            assert 0.05 < (rx - transmit).total_seconds() < 0.10
            assert (status, rate, source, series, tx) == (2, 1, 1, 0, 1)
            assert len(selected) == 2 and selected[0] == selected[1]
            assert var > 0.0 and health == 0
    print(f"PASS {'relative rover/base' if relative else 'standalone'} positioning batch lineage")


if __name__ == "__main__":
    app, data, trace = map(Path, sys.argv[1:])
    check_fixture(trace)
    check_positioning(app, data / "rinex", False)
    check_positioning(app, data / "rinex", True)
