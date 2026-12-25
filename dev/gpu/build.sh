#!/bin/sh
# usage: build.sh <roadrunner checkout>
RR=$1
CXX="${CXX:-g++}"
$CXX -std=c++17 -O3 -march=native -fPIC -shared -fopenmp $(R CMD config --cppflags) -I$RR/src/frf gpuforest.cpp $RR/src/frf_codes.cpp -o gpuforest.so ${OCL:--lOpenCL}
