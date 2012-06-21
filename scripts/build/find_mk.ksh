#! /bin/ksh
set -e
CCRD=/cc/rd
CCSHARE=/cc/share
MKROOT=/cc/rd/make/make.1.0
BRID=`cleartool  catcs|grep mkbranch|cut -c 10-80|head -1 |awk '{print $3}'`
# find all modified or added include files and modules specified in VPATH
VPATH="$*"

INCL1=""
INCL2=""
INCL3=""
INCL22=""
INCL33=""
ADD=""
# finds all modified includes or modules in VPATH
INCL1="`cleartool find $VPATH -nr -type f -follow -ver \"brtype(${BRID})\" -nxname -exec 'basename \$CLEARCASE_PN'  2>/dev/null | grep -v Makefile || true`"
# finds all includes or modules which use modified includes or modules
export INCL1 INCL2 INCL3
export SPATH=`echo $VPATH | sed -e 's/\.//'`
INCL22=`perl -w $MKROOT/perl/rec_depend_new.pl 2>/dev/null || echo ""`

#finds all files (modules or not) in current directory using any of the above
INCL2=$INCL22
export SPATH="."
export INCL1 INCL2 INCL3
INCL3=`perl -w $MKROOT/perl/rec_depend_new.pl 2>/dev/null || echo ""`

ADD="$INCL1 \n $INCL2 $INCL3"
# finds all includes or modules in current directory
# which use modified includes or modules found in INCL3
INCL1=""
INCL2=""
export INCL1 INCL2 INCL3
local=`perl -w $MKROOT/perl/rec_depend_new.pl 2>/dev/null || echo ""`

ADD=`echo "$local $ADD" | sed -e 's/\([0-z]*\)\.h//g'`

echo "SRC := `perl -w $MKROOT/perl/unique.pl $ADD 2>/dev/null`\n"

