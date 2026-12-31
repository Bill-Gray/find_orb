#!/bin/sh
# Test of fo's '-v' switch (starting state vector on the command line).
# Each object is fitted twice : first from scratch,  then starting from the
# state vector that the first run wrote in 'elements.txt'.  The second run is
# given the answer,  so it should do about as well as the first : no larger
# mean residual,  and no fewer observations used.
#
# Usage : ./vect_test.sh [path to fo]        (exit code = number of failures)

LC_ALL=C;  export LC_ALL       # so awk writes decimal points,  not commas
fo=${1:-./fo}
tmp=$(mktemp -d) || exit 99
mkdir "$tmp/1" "$tmp/2"
fails=0

get_val()            # first value of JSON key $1 in the output of run $2
{
   sed -n "s/.*\"$1\": *\([0-9.eE+-]*\).*/\1/p" "$tmp/$2/total.json" 2> /dev/null | head -1
}

for obs in "$(dirname "$0")"/vect_test_*.txt
do
   rm -f "$tmp"/[12]/*
   "$fo" "$obs" -O "$tmp/1" < /dev/null > /dev/null 2>&1
   vect=$(awk '/^Epoch/ { for( i = 1; i < NF; i++) if( $i == "JDT") jd = $(i + 1) }
               /^# State vector/ { getline; x = $2 "," $3 "," $4
                  getline; v = sprintf( "%.15f,%.15f,%.15f", $2 / 1000, $3 / 1000, $4 / 1000) }
               END { print jd "," x "," v ",eq" }' "$tmp/1/elements.txt")
   "$fo" "$obs" -O "$tmp/2" "-v$vect" < /dev/null > /dev/null 2>&1
   r1=$(get_val rms_residual 1);  n1=$(get_val used 1)
   r2=$(get_val rms_residual 2);  n2=$(get_val used 2)
   if awk "BEGIN { exit !( ${r2:-1e9} < ${r1:-0} * 1.1 + .01 && ${n2:-0} > ${n1:-1e9} * .9) }"
   then
      verdict=ok
   else
      verdict=FAILED
      fails=$((fails + 1))
   fi
   echo "$(basename "$obs" .txt): from scratch $r1\" ($n1 obs used),  with -v $r2\" ($n2 used) : $verdict"
done
rm -r "$tmp"
exit $fails
