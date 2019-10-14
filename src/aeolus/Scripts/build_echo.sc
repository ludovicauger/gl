#!/bin/sh

echo "*************************"
echo "*** $* "
echo "*************************"

# write to stderr, to have some more feedback to the user when he uses the 
# script build_L2BP.sc (i.e. this will nog be redirected to the log file 
# but directly printed to the screen, unless stderr is redirected as well)
if (test -f Scripts/running_build_script) then
  echo "*************************" >&2
  echo "*** $* "                   >&2
  echo "*************************" >&2
fi

# this exception is needed to let it find the running_build_script
# from within the Test directory as well
if (test -f ../Scripts/running_build_script) then
  echo "*************************" >&2
  echo "*** $* "                   >&2
  echo "*************************" >&2
fi
