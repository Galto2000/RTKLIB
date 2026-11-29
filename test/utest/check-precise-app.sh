#!/bin/sh
# Run against the rebuilt GCC application with the historical RINEX fixtures.
set -eu
app=$1
data=$2
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
printf '%-60sRINEX VERSION / TYPE\n%-60sEND OF HEADER\n' '     3.04           C' '' > "$tmp/rejected.clk"
"$app" -p 0 -o "$tmp/good.pos" "$data/rinex/07590920.05o" \
    "$data/rinex/30400920.05n" "$data/sp3/igs15904.sp3" > "$tmp/good.log" 2>&1
awk '!/^%/ && NF {n++} END {exit(n!=115)}' "$tmp/good.pos"
if "$app" -p 0 -o "$tmp/bad.pos" "$data/rinex/07590920.05o" \
    "$data/rinex/30400920.05n" "$data/sp3/igs15904.sp3" "$tmp/rejected.clk" > "$tmp/bad.log" 2>&1; then
    cat "$tmp/bad.log"
    exit 1
fi
test ! -e "$tmp/bad.pos"
grep -q 'rejected requested CLK.*unsupported or malformed RINEX CLK' "$tmp/bad.log"
cp "$tmp/rejected.clk" "$tmp/wide.input"
if "$app" -p 0 -o "$tmp/wild.pos" "$data/rinex/07590920.05o" \
    "$data/rinex/30400920.05n" "$tmp/*.input" > "$tmp/wild.log" 2>&1; then
    cat "$tmp/wild.log"
    exit 1
fi
test ! -e "$tmp/wild.pos"
grep -q 'rejected requested CLK.*wide.input' "$tmp/wild.log"
echo 'PASS post-processing validated product and rejected requested CLK (explicit and wildcard)'

"${3:-python3}" "$(dirname "$0")/precise_product_fixtures.py" "$tmp/fixtures"
"$app" -p 0 -o "$tmp/continued.pos" "$data/rinex/07590920.05o" \
    "$data/rinex/30400920.05n" "$tmp/fixtures/continuation.clk" > "$tmp/continued.log" 2>&1
awk '!/^%/ && NF {n++} END {exit(n!=115)}' "$tmp/continued.pos"
for input in invalid_sat.clk unsup_sat.sp3 zero_interval.sp3 empty_numeric.sp3 malformed-continuation.clk; do
    name="$tmp/fixtures/$input"
    if "$app" -p 0 -o "$tmp/reject-$input.pos" "$data/rinex/07590920.05o" \
        "$data/rinex/30400920.05n" "$name" > "$tmp/reject-$input.log" 2>&1; then
        cat "$tmp/reject-$input.log"
        exit 1
    fi
    test ! -e "$tmp/reject-$input.pos"
    grep -q "rejected requested .* $name" "$tmp/reject-$input.log"
    case "$input" in
        *sat.*) grep -q 'invalid .* satellite identifier' "$tmp/reject-$input.log" ;;
        zero_interval.sp3) grep -q 'invalid SP3 sampling interval declaration' "$tmp/reject-$input.log" ;;
        empty_numeric.sp3) grep -q 'no usable orbit, clock or clock event' "$tmp/reject-$input.log" ;;
        malformed-continuation.clk) grep -q 'malformed.*CLK continuation' "$tmp/reject-$input.log" ;;
    esac
done
echo 'PASS compact CLK continuation and explicit malformed product rejection'
if RTKLIB_SP3_CLOCK_SERIES=11 "$app" -p 0 -o "$tmp/conflict.pos" "$data/rinex/07590920.05o" \
    "$data/rinex/30400920.05n" "$tmp/fixtures/all.sp3" "$tmp/fixtures/offgrid.sp3" \
    > "$tmp/conflict.log" 2>&1; then
    cat "$tmp/conflict.log"
    exit 1
fi
test ! -e "$tmp/conflict.pos"
grep -q 'rejected requested SP3.*conflicting clock grid' "$tmp/conflict.log"
echo 'PASS explicit conflicting grid terminates post-processing'
