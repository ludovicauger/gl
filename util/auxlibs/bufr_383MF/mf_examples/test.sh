#!/bin/sh

cd ../
path=`pwd`


BUFR_TABLES=$path/mf_bufrtables/
export BUFR_TABLES

cd mf_examples

./DECOD_BUFR -i ../mf_data/ACAR.bufr
