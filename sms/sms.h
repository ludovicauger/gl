%comment
$Id: sms.h 4950 2007-02-16 15:05:33Z towil $
%end
%manual
sms.h: header file to start all sms containers

This file is interpreted by JSF, the Universal Job Submission Filter;
in particular, exported variables are read (hence: require format:
variable:value		export variable
but in this line I wrote : instead of = to avoid it itself is interpreted ;-)

JSF inserts the mini-SMS headers, if submission is through mini-SMS
%end


SMSNAME=%SMSNAME%	export SMSNAME
SMSHOST=%SMSHOST%	export SMSHOST
SMSNODE=%SMSNODE%	export SMSNODE
SMSHOME=%SMSHOME%	export SMSHOME
SMSFLAGDIR=%SMSFLAGDIR%	export SMSFLAGDIR
TASK=%TASK%		export TASK
SMS_PROG=%SMS_PROG%	export SMS_PROG
SMSTRYNO=%SMSTRYNO%	export SMSTRYNO
HH=%HH%			export HH
YMD=%YMD%		export YMD
HM_REV=%HM_REV% 	export HM_REV
LBCN=%LBCN%             export LBCN

ERROR() {
   if [ "$1" = XCPU ]; then
      echo '</pre><h2>CPU time limit exceeded</h2>'
      echo 'The limit is set in <tt>scripts/submission.db</tt>.'
      echo 'This job is identified by <tt>SMSNAME=%SMSNAME%</tt>.<pre>'
   else
      cat << \EndOnERR
ERROR:SMSABORT_HM
</PRE>
<PRE>
EndOnERR
   fi
   smsabort
   exit 1
}

###[ "$SMSTRYNO" -gt 1 ] && { set -vx; env; }

trap ERROR 0
trap '{ echo "Killed by a signal"; ERROR ; }' 1 2 3 4 5 6 7 8 10 12 13 15
trap '{ echo "CPU time exceeded"; ERROR XCPU; }' XCPU

eval "set -e$SH_FLAGS" || { smsinit; smsabort; }

smsinit $killcmd || { ERROR; exit 1; }
cat << EndDoc
</PRE>
<PRE id="_logtop">
EndDoc

# HH needs two characters. From that, define DTG etc
HH=`echo 0%HH% | awk '{printf "%%2.2d",$1}'`
DTG=%YMD%$HH                export DTG
DTGPP=%YMD%$HH              export DTGPP
DTGEND=%DTGEND%             export DTGEND
DTGBEG=%DTGBEG%             export DTGBEG

YY=`echo %YMD% | awk '{print substr($1,1,4)}'`
MM=`echo %YMD% | awk '{print substr($1,5,2)}'`
DD=`echo %YMD% | awk '{print substr($1,7,2)}'`
export YY MM DD

CYCLEDIR=%YMD%_$HH      	export CYCLEDIR
CYCLEDATE=%YMD%_$HH	        export CYCLEDATE
ENSMBR=%ENSMBR%
if [ ${ENSMBR--1} -ge 0 ]; then
  ENSMBR=`echo %ENSMBR% | awk '{printf "%%3.3d",$1}'`
  CYCLEDIR=%YMD%_${HH}/mbr$ENSMBR
fi
export ENSMBR

EXP=%EXP%		export EXP
export SMSPARENT SMSGRANDPARENT
SMSPARENT=$( perl -e "@_=split('/','$SMSNAME');"'print $_[$#_-1]' )
SMSGRANDPARENT=$( perl -e "@_=split('/','$SMSNAME');"'print $_[$#_-2]' )
export FORGIVE_ME=0
