#!/bin/bash
set -e
echo "1/12 Compiling baseline.c (Stages 1-2) ..."
gcc -O2 -o baseline baseline.c -lm
echo "2/12 Running Stages 1-2 (about 10 seconds) ..."
./baseline | tee results.txt
echo "3/12 Compiling stages34.c (Stages 3-4) ..."
gcc -O2 -o stages34 stages34.c -lm
echo "4/12 Running Stages 3-4 (about 10 seconds) ..."
./stages34 | tee results34.txt
echo "5/12 Compiling stage5.c (Stage 5) ..."
gcc -O2 -o stage5 stage5.c -lm
echo "6/12 Running Stage 5 (about 10 seconds) ..."
./stage5 | tee results5.txt
echo "7/12 Compiling stage6_kD.c, stage6.c and stage7.c (Stages 6-7) ..."
gcc -O2 -o stage6_kD stage6_kD.c -lm
gcc -O2 -o stage6 stage6.c -lm
gcc -O2 -o stage7 stage7.c -lm
echo "8/12 Running Stage 6, part 1: k^D of the DES for Stages 2-4 (about 3 minutes) ..."
./stage6_kD | tee results6_kD.txt
echo "9/12 Running Stage 6, part 2: k^F of Erlang C, the lunch peak, Delta TH and the Erlang C schedules simulated with the DES (about 35 minutes) ..."
./stage6 | tee results6.txt
echo "10/12 Running Stage 7: the metamodel (less than a second) ..."
./stage7 | tee results7.txt
echo "11/12 Compiling the figure programs ..."
gcc -O2 -o figures figures.c $(pkg-config --cflags --libs cairo) -lm
gcc -O2 -o figures34 figures34.c $(pkg-config --cflags --libs cairo) -lm
gcc -O2 -o figures5 figures5.c $(pkg-config --cflags --libs cairo) -lm
gcc -O2 -o figures67 figures67.c $(pkg-config --cflags --libs cairo) -lm
gcc -O2 -o paper_figures paper_figures.c $(pkg-config --cflags --libs cairo) -lm
echo "12/12 Drawing the figures ..."
./figures
./figures34
./figures5
./figures67
./paper_figures
echo
echo "Done. Files created:"
ls -1 results*.txt *.csv *.png
