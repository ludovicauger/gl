export MANPATH=$MANPATH:$GMKROOT/man
export GMKROOT=$HOME/gmkpack.5.3
export ROOTPACK=/oper/u/pnch/pnch003/code
export HOMEPACK=$HOME/code
export HOMEBIN=$WORKDIR/bin
export GMKFILE=IBMRS6K.MAROC
export PATH=$PATH:$GMKROOT/util
if [[ "$LOADLBATCH" != "yes" ]]
then
export GMKTMP=/oper/temp/ll.$(id -u).$$
fi

