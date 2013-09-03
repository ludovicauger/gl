#!/bin/sh

cd ../
path=`pwd`


BUFR_TABLES=$path/mf_bufrtables/
export BUFR_TABLES

cd mf_examples

./DECOD_BUFR -i ../mf_data/BUFR.07005 > DECOD_BUFR.out
gprof -lb DECOD_BUFR gmon.out > DECOD_BUFR.prof


