#!/bin/bash
#fa-ascii-fa.sh 
#set -x
#-----------------------------------
#sh ./fa-ascii-fa.sh F2A MUSCIN_hai40m.atm MUSCIN_hai40m.atm.ascii
#sh ./fa-ascii-fa.sh A2F MUSCIN_hai40m.atm.ascii MUSCIN_hai40m.atm_ed
#
#$1 = Direction F2A or A2F [default: F2A]
#$2 = MUSC input file [default: MUSCIN.atm]
#$3 = MUSC output file [default: MUSCIN.atm.ascii]

gl=${ownlib}/bin/gl_grib_api # WE NEED gl WHO UNDERSTANDS MUSC SURFEX FA FORMAT!

condir=${1-F2A}
muscin=${2-MUSCIN.atm}
muscout=${3-${muscin}.ascii}

if [ $condir = "F2A" ] ; then
# Generate MUSC ASCII file for further editing etc

test -e  ${muscout} && rm -f ${muscout}
cat > naminterp_fa2ascii << EOF

&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_ATM_ASCII',
  INPUT_FORMAT      = 'FA',
  OUTGEO%GRIDTYPE   = '#',
/
EOF

${gl} -l -n naminterp_fa2ascii ${muscin} -o ${muscout} -igd 2>&1 > gl-fa2ascii-${muscin}.log || exit

elif [ $condir = "A2F" ] ; then
# Generate MUSC FA file from the MUSC ASCII file 

test -e  ${muscout} && rm -f ${muscout}
cat > naminterp_ascii2fa << EOF
&NAMINTERP
  OUTPUT_FORMAT     = 'MUSC_FORCING_FA',
  INPUT_FORMAT      = 'MUSC_ATM_ASCII',
  OUTGEO%GRIDTYPE   = '#',
/
EOF

${gl} -n naminterp_ascii2fa ${muscin} -o ${muscout} -igd 2>&1 > gl-ascii2fa-${muscout}.log || exit

fi
echo
echo
echo
echo
echo ================================================================================
echo
echo CONVERTED ${muscin} to ${muscout}
echo
echo ================================================================================
