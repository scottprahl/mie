#!/bin/sh
# Test the options of the mie program: sh tests/test_cli.sh ./mie

mie=${1:-./mie}
tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT
failures=0
tests=0

result() {  # result STATUS DESCRIPTION
    tests=$((tests + 1))
    if [ "$1" -ne 0 ]; then
        failures=$((failures + 1))
        echo "FAIL $2"
    fi
}

value() {  # value NAME OPTIONS...: one number from the summary
    name=$1
    shift
    "$mie" "$@" 2>/dev/null | awk -v name="$name" '$2 == name && $3 != "g" { print $3; exit }'
}

is() {  # is WANTED NAME OPTIONS...
    wanted=$1
    shift
    found=$(value "$@")
    awk -v a="$found" -v b="$wanted" 'BEGIN { d = a - b; exit !(a != "" && d * d <= 1e-8 * b * b) }'
    result $? "$*: found <$found> instead of $wanted"
}

count() {  # count WANTED PATTERN OPTIONS...: the number of lines that match
    wanted=$1
    pattern=$2
    shift 2
    # head stops a program that never does
    found=$("$mie" "$@" 2>/dev/null | head -5000 | grep -c "$pattern")
    [ "$found" -eq "$wanted" ]
    result $? "$*: found $found lines instead of $wanted"
}

rejects() {  # rejects OPTIONS...: exits with 1, one line of explanation, and no results
    "$mie" "$@" > "$tmp/out" 2> "$tmp/err"
    [ $? -eq 1 ] && [ "$(grep -c '^mie: ' "$tmp/err")" -eq 1 ] && ! grep -q Qsca "$tmp/out"
    result $? "$*: should be an error"
}

# Bohren and Huffman, page 482
is 0.6328 lambda_vac
is 5.2128 X
is 3.1054 Qsca
is 3.1054 Qext
is 2.9253 Qback

# each option changes what it should
is 1.33 n_real -n 1.33
is 1.33 n_medium -m 1.33
is 1.2 radius -r 1.2
is 0.5 lambda_vac -l 0.5
is 2 density -d 2
is -0.1 n_imag -i -0.1
is -0.1 n_imag -i 0.1
is 2.8617 Qext -i -0.1
is 2.8617 Qext -i 0.1

# a range of wavelengths, with and without angles
count 1 '^# lambda_vac' -l 0.5 -L 0.6
count 11 '^  0\.[56]' -l 0.5 -L 0.6
count 5 '^  0\.[56]' -l 0.5 -L 0.6 -P 5
count 11 '^##theta' -l 0.5 -L 0.6 -p 4
count 11 '^##theta' -l 0.5 -L 0.6 -p 40
count 5 '^##theta' -p 40 -P 5 -l 0.5 -L 0.6
count 5 '^##theta' -P 5 -p 40 -l 0.5 -L 0.6
count 40 '^ *-\{0,1\}[0-9]' -p 40
count 1 '  0\.60000' -l 0.5 -L 0.6

# the phase function integrates to one over all solid angles
"$mie" -p 720 | awk '
    /^#/ || NF < 10 { next }
    $1 >= 0 { t = $1 * 3.14159265 / 180; sum += $2 * sin(t) * 2 * 3.14159265 * 0.5 * 3.14159265 / 180 }
    END { exit !(sum > 0.999 && sum < 1.001) }'
result $? "the phase function is not normalized"

# errors
rejects -r abc
rejects -r 1x
rejects -r 0
rejects -r -1
rejects -n nan
rejects -l inf
rejects -d -1
rejects -p 1.5
rejects -p -4
rejects -P 0
rejects -r 100000

"$mie" -h 2> "$tmp/err"
result $? "-h should succeed"
"$mie" -v 2> "$tmp/err" && grep -q "BSD 3-Clause" "$tmp/err"
result $? "-v should show the license"
"$mie" -z 2> "$tmp/err" && status=1 || status=0
result $status "an unknown option should be an error"
"$mie" file 2> "$tmp/err" && status=1 || status=0
result $status "a file name should be an error"
"$mie" -o "$tmp/out" && grep -q Qsca "$tmp/out"
result $? "-o should write a file"

echo "$tests option tests, $failures failed"
[ "$failures" -eq 0 ]
