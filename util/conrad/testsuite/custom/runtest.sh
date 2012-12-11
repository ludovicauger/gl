#!/bin/bash
set -x
set -e
if [ "$1" == "clean" ];then
    rm custom_*.bfr
    exit 0
fi

maxnx=3
maxny=3
maxelev=2
nadvvecs=0
# Sorry, I don't know how to refer to these in a good way (MartinG):
exe=../../linuxgfortran.prorad/bin/conrad_custom
exe2=../../linuxgfortran.prorad/bin/conrad_mfbufr_readwrite

for x in $exe $exe2;do
    [ -f $x ] || { echo "Sorry, cannot find $x. Please correct path and re-run. Aborting"; exit 1; }
done

# Note, debug files will be overwritten as they use the same name,
# this is purely to make sure the debug code doesn't crash...:
debugflag=""
#debugflag="-d"

for nadvvecs in 0 256;do
    for datalayout in 'cartesian' 'polar';do
	for datatype in 'dbz' 'vr';do
	    for nx in $(seq 1 $maxnx); do
		for ny in $(seq 1 $maxny); do
		    for elev in $(seq 1 $maxelev); do
			for legacywind in T F;do
			    args="$nx $ny $elev $nadvvecs $datatype $datalayout $legacywind $debugflag"
			    echo $(date '+%Y-%m-%d_%H%M%S') $exe $args 
			    echo $(date '+%Y-%m-%d_%H%M%S') $exe $args >> $exe.log
			    $exe $args
			done
		    done
		done
	    done
	done
    done
done

# test combined product:
datalayout='polar'
datatype='comb'
for nx in $(seq 1 $maxnx); do
    for ny in $(seq 1 $maxny); do
	for elev in $(seq 1 $maxelev); do
	    for legacywind in T F;do
		args="$nx $ny $elev $nadvvecs $datatype $datalayout $legacywind"
		echo $(date '+%Y-%m-%d_%H%M%S') $exe $args 
		echo $(date '+%Y-%m-%d_%H%M%S') $exe $args >> $exe.log
		$exe $args
	    done
	done
    done
done

if [ "$1" == "all" ];then
    echo "Converting to txt..."
    #for f in *.bfr;do bufrread.pl $f > ${f%.*}.txt;done
    for f in custom_*.bfr;do bufrread.pl $f > ${f%.*}.txt;done

    echo "Washing Cartesian files through mfbufr-readwrite..."
    for f in custom_*cartesian*.bfr;do
	ff=${f%.*}b.bfr
	$exe2 $f $ff
	bufrread.pl $ff > ${ff%.*}.txt
    done

    echo "Comparing washed Cartesian dbz (advvecs=256) files with originals..."
    for f in custom_*advvecs_0256_*dbz_cartesian*.bfr;do
	b=${f%.*}b.bfr
	[ ! -f $b ] && continue
	cmp $f $b && echo "OK:  $f ${f%.*}b.bfr" || { echo "FAIL"; exit 1; }
    done

    echo ""
    echo "This test succeded."
    
#    set +x
#    for f in custom_*cartesian.txt;do
#	ff=${f%.*}b.txt
#	echo kompare $f $ff
#    done
#    set -x
fi


