#!/bin/bash
#plotbase="../../../utils/viz"
#glob="*"
#glob="*_*.?0*"
glob="*_00.50*dump"
[ x"$1" == x"-h" ] && { echo "Usage: $(basename $0) <fileglob to be used in front of \".{pix,vpix,zpix,dbz,vr,*flag}\", default: \"$glob\">";exit 1; }
if [ $# -eq 1 ]; then glob="$1";fi
for f in ${glob}.pix;  do conrad_plot_pix $f; done
for f in ${glob}.vpix; do conrad_plot_pix $f; done
for f in ${glob}.zpix; do conrad_plot_pix $f; done
for f in ${glob}.dbz;  do conrad_plot_dbz $f; done
for f in ${glob}.vr;   do conrad_plot_vr $f; done
for f in ${glob}.*flag;do conrad_plot_flag $f;done
