#
# SHELL variables are set to depend on other SHELL or SMS variables
# Required to run the new EDA-SVINI EPS
#
# Authors: R Buizza - M Leutbecher
# Version: Original Feb 2010
#

INIENDA=%INIENDA:false%
WAVEENDA=%WAVEENDA:false%
RECENTRE=%RECENTRE:true%
N_PERT_AN=%N_PERT_AN:unset%
if [[ $FSFAMILY = "/longrange" ]] ; then
  INIEXPVER=%INIEXPVER:${INIEXPVER:-unset}%
  INISTREAM=%INISTREAM:${INISTREAM:-DA}%
  INICLASS=%INICLASS:${INICLASS:-unset}%
  INITYPE=%INITYPE:${INITYPE:-unset}%
  INISTEP=%INISTEP:${INISTEP:-unset}%
else
  INIEXPVER=%INIEXPVER:unset%
  INISTREAM=%INISTREAM:unset%
  INICLASS=%INICLASS:unset%
  INITYPE=%INITYPE:unset%
  INISTEP=%INISTEP:unset%
fi
ININUMBER=%ININUMBER:unset%

EPSMODE=%EPSMODE:EPS%
EPSTROP=%EPSTROP:0%
SVMODE=%SVMODE:EPS%
TLMODE=%TLMODE:buizza%
SVREGION=%SVREGION:unset%
SVNUM=%SVNUM:0%

