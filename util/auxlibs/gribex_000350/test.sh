#!/bin/sh

cd ../../
path=`pwd`

ECMWF_LOCAL_TABLE_PATH=$path/gribtables
export ECMWF_LOCAL_TABLE_PATH

LOCAL_DEFINITION_TEMPLATES=$path/gribtemplates
export LOCAL_DEFINITION_TEMPLATES

cd examples/gribex

./agrdemo -i ../../data/latlon.grib
