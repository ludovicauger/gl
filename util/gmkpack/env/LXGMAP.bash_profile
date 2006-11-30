# To use gmkpack and bottom libraries from /public :
MYCHOICE=/public/gmap/khatib
# To use gmkpack and bottom libraries from a local installation : 
#MYCHOICE=$HOME

export GMKROOT=$MYCHOICE/bin/gmkpack
export ROOTPACK=$HOME/pack
export HOMEPACK=$HOME/pack
export HOMEBIN=$HOMEPACK
export GMKFILE=PGI.LXGMAP
export GMKTMP=$TMPDIR
export PATH=$GMKROOT/util:$PATH
export MANPATH=$MANPATH:$GMKROOT/man

# various libraries/include files (gribex, bufrdc, ec, rgb, dummy libs and include files)
# used within gmkpack
export GMAPLIBPATH=$MYCHOICE/lib/pgi
export GMAPINCPATH=$MYCHOICE/include

