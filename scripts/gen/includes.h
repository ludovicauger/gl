set -a
dummy=`echo $EDITOR | awk '{ print $1 }'`
if [ "${dummy}" != "" ] ; then
  EDITOR=`basename ${dummy}`
fi
dummy=`echo $WINEDITOR | awk '{ print $1 }'`
if [ "${dummy}" != "" ] && [ ! -n "${WINEDITOR}" ] ; then
  WINEDITOR=`basename ${dummy}`
fi

if [ "${WINEDITOR}" = "jot" ] ; then
 if [ "${EDITOR}" = "jot" ] ; then
   WINEDITOR='jot -f'
 else
   WINEDITOR=${EDITOR}
 fi
 export WINEDITOR
fi

if [ "${EDITOR}" = "vi" ] && [ ! -n "${WINEDITOR}" ] ; then
  WINEDITOR='xterm -name vi -e /usr/bin/vi'
  export WINEDITOR
fi

GRP_PATH=/home/rd/rdx/cc/grp.new:/home/rd/${USER}/.grp
export GRP_PATH

CLEARTOOLHOST=leda
CLEARTOOL=/usr/atria/bin/cleartool
CCSCRIPTS=/home/rd/rdx/bin/ccscripts

PATH=$TMPDIR:$CCSCRIPTS:/home/rd/rdx/bin:/usr/atria/bin:$PATH
export PATH
# list of compile projects
PROJECTS="ifsaux trans ifs wam odb obsproc obsort satrad ssa scat bl obstat surf prepdata"
# list of all used projects
CCPROJECTS="ifsaux trans ifs wam obsproc obsort satrad ssa scat scripts odb obstat bl surf prepdata"
#list of ws-projects
WSPROJECTS="obstat"
#list of odb sub projects
ODBPROJECTS="CCMA ECMA ECMASCR PREODB odbdummy odbmain odbport bl95"
# list of all projects made by make_new_cycle
MK_SELECTED_PROJECTS="ifsaux trans ifs wam odb obsproc obsort satrad ssa scat bl prepdata surf"

CCTEST=${CCTEST:-false}

if [ $CCTEST = true ] ; then
  CCRD=/aux_fs/cc-aix/rd
  CCSHARE=/aux_fs/cc-aix/rd
  CCVIEWS=/aux_fs/cc-aix/views
  CCVOBS=/aux_fs/cc-aix/rd
else
  CCRD=/ccvobs
  CCSHARE=/ccvobs
  CCVIEWS=/cc/rd_views
  CCVOBS=/cc/rd_vobs
fi

alias cd=\cd
alias rm=\rm

set +a
