#!/bin/bash
set -e
cd "$(dirname "$0")"
mkdir -p bin
g++ -O3 -std=c++17 -pthread -o bin/pmsa msa.cpp
