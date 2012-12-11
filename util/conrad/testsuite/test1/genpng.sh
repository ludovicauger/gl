#!/bin/bash
plotbase="../../../../../../utils/viz"
#glob="*"
glob="*_00.?0*"
for f in ${glob}dump.dbz;  do $plotbase/conrad_plot_dbz $f; done
for f in ${glob}dump.pix;  do $plotbase/conrad_plot_pix $f; done
for f in ${glob}dump.*flag;do $plotbase/conrad_plot_flag $f;done
