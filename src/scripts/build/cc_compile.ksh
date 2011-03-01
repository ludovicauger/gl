:
set -e

cc_compile=$(echo $1 | perl -pe 's/\s+/ /g')
buildarch=$2
shift 2

#-- To avoid "/opt/FSGIvpp/bin/acompvp.xc: Segmentation fault" ;-< on VPP700
[[ "$buildarch" != vpp700 ]] || export TMPDIR=.

PARALLEL=${PARALLEL:=1}
if [[ $PARALLEL -gt 1 && $# -lt $PARALLEL ]] ; then
  PARALLEL=$#
fi

#-- some intermittent problems still on metis/leda ==> switch parallelism OFF
if [[ "$buildarch" = rs6000 ]] ; then
  PARALLEL=1
fi

cc_compile_error=$(pwd)/cc_compile_error

#-- function func_cc --

function func_cc {
  set -e
  [[ $# -lt 1 ]] && return   # no dir given
  typeset dir=$1
  shift
  [[ $# -lt 1 ]] && return   # no file(s) supplied

  if [[ $dir != . ]] ; then
  
    if [[ -d $dir ]]; then
      rm -rf $dir
    fi
    
    mkdir $dir || {
      echo "***Error: Cannot create tempdir '$(pwd)/$dir'"
      touch $cc_compile_error
      exit 1
    }
    cd $dir  || {
      echo "***Error: Cannot cd to tempdir '$(pwd)/$dir'"
      touch $cc_compile_error
      exit 1
    } 
  fi

  typeset f
  for f in $*
  do
    if [[ $dir != . ]] ; then
      ln -s ../$f .
    fi
    typeset obj=$(basename $f .c).o
    typeset list=$(basename $f .c).list
    \rm -f $obj $list
    echo "$cc_compile -c $f"
          $cc_compile -c $f 1> $list 2>&1 || {
            cat $list
            if [[ "$buildarch" = vpp700 ]] ; then
              echo "Redoing 1st time ..."
              \rm -f $obj $list
              fix1=-Knovp
              echo "$cc_compile -c $fix1 $f"
                    $cc_compile -c $fix1 $f  1> $list 2>&1 || {
                cat $list
                echo "Redoing 2nd time ..."
                \rm -f $obj $list
                fix2=-Knovp,line
                echo "$cc_compile -c $fix2 $f"
                      $cc_compile -c $fix2 $f  1> $list 2>&1 || {
                  cat $list
                  \rm -f $obj
                }
              }
            else # a non-VPP700
              \rm -f $obj
            fi
          }
    [[ -s $obj ]] || {
      echo "***Error: Unable to locate object file '$obj'"
      touch $cc_compile_error
    }
    if [[ $dir != . ]] ; then
      mv $obj $list ../ || :
    fi
  done
  if [[ $dir != . ]] ; then
    cd ..
    rm -rf $dir
  fi
}

#-- get going from here --

n=0
rm -f $cc_compile_error
subproc="&"
[[ $PARALLEL -gt 1 ]] || subproc=""
objlist=""
for file in $*
do
  if [[ $PARALLEL -gt 1 ]] ; then
    dir=tmp.$(basename $file .c)
  else
    dir=.
  fi
  objlist="$objlist$(basename $file .c).o " 
  eval "(func_cc $dir $file) $subproc"
  if [[ $PARALLEL -gt 1 ]] ; then
    ((n+=1))
    [[ $((n%$PARALLEL)) -ne 0 ]] || wait
  fi
  if [[ -f $cc_compile_error ]] ; then
    break
  fi
done

if [[ $PARALLEL -gt 1 ]] ; then
  wait
fi

if [[ -f $cc_compile_error ]] ; then
  echo "***Error: Compilation error(s) encountered"
  set -x
  rm -f $objlist
  exit 1
fi

exit 0


