#!/bin/ksh

# script to compile osm MASTER

set -xe
##====================================
time ./osm_setup.sc $branch
time ./osm_makex.sc yes
##===============================================
