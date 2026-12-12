#!/bin/bash
# Builds the 22 MOMST instances: every pair and triple of kroA100-kroE100,
# plus kroAB150 and kroAB200, one TSPLIB EUC_2D file per objective.
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"

make instance_parser_exec

# parse <instance> <tsp>...: writes instances/<instance>.txt.
parse() {
    local instance=$1 args=() i=0
    shift
    for tsp in "$@"
    do
        args+=(--instance-$i "instances/${tsp}.tsp")
        i=$((i+1))
    done
    ./bin/exec/instance_parser_exec "${args[@]}" > "instances/${instance}.txt"
}

letters=(A B C D E)

for ((a=0;a<5;a++))
do
    for ((b=a+1;b<5;b++))
    do
        A=${letters[a]}
        B=${letters[b]}
        parse kro${A}${B}100 kro${A}100 kro${B}100
        for ((c=b+1;c<5;c++))
        do
            C=${letters[c]}
            parse kro${A}${B}${C}100 kro${A}100 kro${B}100 kro${C}100
        done
    done
done

parse kroAB150 kroA150 kroB150
parse kroAB200 kroA200 kroB200
