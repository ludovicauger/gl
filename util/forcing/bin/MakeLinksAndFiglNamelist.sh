#!/bin/bash

function usage(){
  echo "Usage: $0 startDTG endDTG mode geoFile [config] [-t tstep] [-a] [-g] [-o] [-f default-file-format] [-c config] [-F first-timstep] [-L last-time-step] [-S step-intervall] [-P file-pattern] [-I forecast-intervall] [-H level]"
  echo
  echo "mode: domain/points"
  echo "-a: ASCII forcing"
  echo "-o: Default mode is observations from KDVH (ASCII)"
  echo "-g: Default mode is GL"
  echo "-f: Default file format (netcdf/felt/grib/fa/KDVH)"
  echo "-s: screenlevel parameter"
  echo "-r: relative humidity"
  echo "-G: Orography in geopotential"
  echo "-O: Single variable where default is multiple"
  echo "-A: Turn off default accumulated values"
  echo "-u: Not read units (make sure content is what you expect)"
  echo "-U: No unit check for radiation"
  echo "-R: Rainfall has units mm (default kg/m^2)"
  echo "-M: Snowfall has units mm (default kg/m^2)"
  echo ""
  echo " Config file is needed if format is felt/grib and mode=FIMEX"
  echo " Default config files are called AromeGribReaderConfig.xml or AromeFeltReaderConfig.xml"
  exit 1
}

function createLinks(){

  if [ "$#" -ne "2" -a "$#" -ne "3" -a "$#" -ne "12" -a "$#" -ne "13" ]; then
    echo "Usage: $0 var mode inp_format 'filepattern' fstep lstep stepint fcint level varname 'loopvars' [config]"
    exit 1
  else
    var=$1
    mode=$2 
    inp_format=$3
    filepattern=$4
    fstep=$5
    lstep=$6
    stepint=$7
    fcint=$8
    level=$9
    varname=${10}
    lacc=${11}
    loopvars=${12}
    config=${13}

    used_acc=$default_acc
    if [ "$lacc" != "NA" ]; then
      [ "$lacc" != "TRUE" ] && used_acc="LACC=.FALSE."
    fi

    #set -x
    # Sanity
    if [ "$#" -eq "2" -o "$#" -eq "3" ]; then
      if [ "$mode" != "ASCII" ]; then
        echo "Only mode=ASCII can have 2 or 3 arguments"
        echo "Usage: $0 var mode [inp_format]"
        exit 1
      fi
    fi
    if [ "$mode" != "ASCII" ]; then
      # For single time files
      tdiff=$(($lstep - $fstep))
      if [ "$tdiff" -ne "0" -a "$mode" == "GL" ]; then
        echo "Reading with GL is only tested for one time step in each file"
        exit 1
      fi
      if [ "$lstep" -lt "$fstep" ]; then
        echo "Last step must be larger or equal to first step $lstep < $fstep"
        exit 1
      fi
      if [ "$fcint" -lt "1" ]; then
        echo "WARNING: Cycling must be 1 or larger."
        exit 1
      fi
      if [ "$startDTG" -gt "$endDTG" ]; then
        echo "endDTG must be larger or equal to startDTG $startDTG > $endDTG"
        exit 1
      fi

      hh_first=`echo $startDTG | cut -c9-10`
      ll=$(( $hh_first % $fcint ))
      if [ "$tdiff" -eq "0" ]; then
        fstep0=0
      else
        fstep0=$ll
      fi

      if [ "$lstep" -lt "$fstep0" ]; then
        echo "Last step must be larger or equal to very first step $lstep < $fstep0"
        exit 1
      fi
    fi
    case $mode in
      "FIMEX")
        case $inp_format in
          "netcdf"|"felt"|"grib")
          ;;
          *)
            echo "Invalid format $inp_format for mode=$mode"
            exit 1
          ;;
        esac
      ;;
      "GL")
        case $inp_format in
          "grib"|"fa")
          ;;
          *)
            echo "Invalid format $inp_format for mode=$mode"
            exit 1
          ;;
        esac
        # For single time files
        tdiff=$(($lstep - $fstep))
        if [ "$tdiff" -ne "0" ]; then
          echo "Reading with GL is only tested for one time step in each file"
          exit 1
        fi
      ;;
    esac

    # Link + namelist for GL/FIMEX
    case $mode in
      "FIMEX"|"GL")
                  
        # Check consistency of levels for UREF/ZREF
        echo $var
        case $var in
          "PTA"|"PQA")
            [ "$zdef" == "" ] && zdef=$level
            [ "$var" == "PQA" ] && zrel=$default_zrel
            if [ "$zdef" != "$level" ]; then
              echo "Inconsistency in levels for ZREF: $zdef $level"
              exit 1
            fi
            case $level in
              "2M")
                zlev="  LZ2M=.TRUE.,"
                [ "$var" == "PQA" ] && zrel="LRELATIVE=.FALSE."
              ;;
              "2MRH")
                zlev="  LZ2M=.TRUE.,"
                [ "$var" == "PQA" ] && zrel="LRELATIVE=.TRUE."
              ;;
              "ML65")
                zlev="  LZ2M=.FALSE.,"
                [ "$var" == "PQA" ] && zrel="LRELATIVE=.FALSE."
              ;;
              "ML65RH")
                zlev="  LZ2M=.FALSE.,"
                [ "$var" == "PQA" ] && zrel="LRELATIVE=.TRUE."
              ;;
              *)
                echo "Invalid ZREF"
                exit 1
            esac
          ;;
          "PWINDSPEED"|"PWINDDIR")
            [ "$udef" == "" ] && udef=$level
            if [ "$udef" != "$level" ]; then
              echo "Inconsistency in levels for UREF: $udef $level"
              exit 1
            fi
            case $level in
              "10M")
                ulev="  LU10M=.TRUE.,"
              ;;
              "ML65")
                ulev="  LU10M=.FALSE.,"
              ;;
              *)
                echo "Invalid ZREF"
                exit 1
            esac
          ;;
        esac
        # General case to set screen level values
        if [ "$level" == "OBS" ]; then
          zlev="  LZ2M=.TRUE.,"
          ulev="  LU10M=.TRUE.,"
        fi

        # If variable is provided also set LSINGLE
        nam_cvarname=""
        single=$default_single
        if [ "$varname" != "NA" ]; then
          single="LSINGLE=.TRUE."
          nam_cvarname="NAM_CVARNAME=\"$varname\","
        fi
 
        dtg=$startDTG
        dtgtmp=`echo $dtg | cut -c1-4`"-"`echo $dtg | cut -c5-6`"-"`echo $dtg | cut -c7-8`" "`echo $dtg | cut -c9-10`":00"
        dtgcycle=""
        filedtg=`date -u --date "$dtgtmp $ll hours ago" +%Y%m%d%H`
        filedtgtmp=`echo $filedtg | cut -c1-4`"-"`echo $filedtg | cut -c5-6`"-"`echo $filedtg | cut -c7-8`" "`echo $filedtg | cut -c9-10`":00"
        nextdtgcycle=`date -u --date "$filedtgtmp $fcint hours" +%Y%m%d%H`
        ifile=0
        print=1
        inpts=0
 
        # Link files for GL/FIMEX
        while [ "$dtg" -le "$endDTG" ]; do
          [ "$dtg" -gt "$endDTG" ] && exit
 
          [ "$mode" == "FIMEX" -a "$inp_format" == "grib" -a "$config" != "AromeGribReaderConfig.xml" ] && ln -sf $config AromeGribReaderConfig.xml
          [ "$mode" == "FIMEX" -a "$inp_format" == "felt" -a "$config" != "AromeFeltReaderConfig.xml" ] && ln -sf $config AromeFeltReaderConfig.xml
          yy=`echo $filedtg | cut -c1-4`
          mm=`echo $filedtg | cut -c5-6`
          dd=`echo $filedtg | cut -c7-8`
          hh=`echo $filedtg | cut -c9-10`
          LL=$( perl -e "printf('%2.2i', '$ll')" )
          LLL=$( perl -e "printf('%3.3i', '$ll')" )
          LLLL=$( perl -e "printf('%4.4i', '$ll')" )
          filepattern_mod=$filepattern
          filepattern_mod=`echo $filepattern_mod | sed "s/@YYYY@/$yy/g"`
          filepattern_mod=`echo $filepattern_mod | sed "s/@MM@/$mm/g"`
          filepattern_mod=`echo $filepattern_mod | sed "s/@DD@/$dd/g"`
          filepattern_mod=`echo $filepattern_mod | sed "s/@HH@/$hh/g"`
          filepattern_mod=`echo $filepattern_mod | sed "s/@LL@/$LL/g"`
          filepattern_mod=`echo $filepattern_mod | sed "s/@LLL@/$LLL/g"`
          filepattern_mod=`echo $filepattern_mod | sed "s/@LLLL@/$LLLL/g"`

          # Sym-link file
          cstep=$( perl -e "printf('%8.8i', '$ifile')" )
          opendap=0
          echo $filepattern_mod | grep '^http:' > /dev/null 2>&1
          [ "$?" -eq "0" ] && opendap=1
          echo $filepattern_mod | grep '^https:' > /dev/null 2>&1
          [ "$?" -eq "0" ] && opendap=1

          if [ -f $filepattern_mod -o "$opendap" -eq "1" ]; then
            if [ "$var" == "NA" ]; then
              [ -f $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format} ] || echo "$filepattern_mod" > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format} || exit 1
              for lvar in $loopvars; do
                if [ "$mode" != "GL" ]; then
                  [ -f $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format}_${lvar} ] || ln -s $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format} $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format}_${lvar}
                fi
              done
            else
              [ -f $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format}_${var} ] || echo "$filepattern_mod" > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_${cstep}_${inp_format}_${var} || exit 1
            fi
            [ "$print" -eq "1" ] && echo "Using input file: $filepattern_mod as file number $ifile ifile"
            print=0
          else
            [ "$print" -eq "1" ] && echo "WARNING: $filepattern_mod not found"
            print=0
            #ll=$(( $ll + $stepint ))
          fi
  
          if [ "$dtg" -eq "$nextdtgcycle" ]; then
            dtgtmp=`echo $dtg | cut -c1-4`"-"`echo $dtg | cut -c5-6`"-"`echo $dtg | cut -c7-8`" "`echo $dtg | cut -c9-10`":00"
            dtgcycle=$dtg
            nextdtgcycle=`date -u --date "$dtgtmp $fcint hours" +%Y%m%d%H`
            ll=$fstep
          fi
          # For single time files
          tdiff=$(($lstep - $fstep))
          if [ "$tdiff" -eq "0" ]; then
            [ "$dtgcycle" == "" ] && dtgcycle=$filedtg
            ll=$(( $ll + $stepint ))
            if [ "$fcint" -eq "1" ]; then
              filedtg=$nextdtgcycle
            else
              filedtg=$dtgcycle
            fi
            ifile=$(( $ifile + 1 ))
            print=1
          elif [ "$ll" -ge "$lstep" ]; then
            ll=$fstep
            filedtg=$dtgcycle
            ifile=$(( $ifile + 1 ))
            print=1
          else
            ll=$(( $ll + $stepint ))
          fi
 
          inpts=$(( $inpts + 1 ))
          dtgtmp=`echo $dtg | cut -c1-4`"-"`echo $dtg | cut -c5-6`"-"`echo $dtg | cut -c7-8`" "`echo $dtg | cut -c9-10`":00"
          seconds=`perl -e "print($stepint * $default_tstep);"`
          dtg=`date -u --date "$dtgtmp $seconds seconds" +%Y%m%d%H`

          # Exit
          [ "$dtg" -eq "$endDTG" ] && dtg=`date -u --date "$dtgtmp $seconds seconds" +%Y%m%d%H`
        done

        # Create FIGL namelist block(s)
        if [ "$var" == "NA" ]; then
          [ "$screenlevel" -eq "1" ] && zlev="  LZ2M=.TRUE.,"
          [ "$screenlevel" -eq "1" ] && ulev="  LU10M=.TRUE.,"
          for lvar in $loopvars; do
            if [ "$lvar" != "PUREF" -a "$lvar" != "PZREF" ]; then
              if [ "$lvar" == "PLON" -o "$lvar" == "PLAT" ]; then
                cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  $default_units
/
EOF
              else
                if [ "$lvar" == "PQA" ]; then
                  [ "$rel" == "" ] && zrel=$default_zrel 
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $zrel
  $default_units
  $nam_cvarname
/
EOF
                elif [ "$lvar" == "PZS" ]; then
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  $default_units,
  $default_geopot,
  $nam_cvarname
/
EOF

                elif [ "$lvar" == "PRAIN" ]; then
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $default_rainmm,
  $default_snowmm,
  $single,
  $used_acc,
  $nam_cvarname
/
EOF
                elif [ "$lvar" == "PWINDDIR" -o "$lvar" == "PWINDSPEED" ]; then
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $single,
  $nam_cvarname
/
EOF
                elif [ "$lvar" == "PSNOW" ]; then
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $default_snowmm,
  $used_acc,
  $nam_cvarname
/
EOF
                elif [ "$lvar" == "PDIR_SW" -o "$lvar" == "PLW" ]; then
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_rad_units,
  $used_acc,
  $nam_cvarname
/                 
EOF
                else
                  cat >> namelist << EOF
&NAM_$lvar
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $nam_cvarname
/
EOF
                fi
              fi
            fi
          done
        else
          if [ "$var" != "PUREF" -a "$var" != "PZREF" ]; then
            if [ "$var" == "PLON" -o "$var" == "PLAT" ]; then
                cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  $default_units,
/
EOF
            else
              if [ "$var" == "PQA" ]; then
                [ "$rel" == "" ] && zrel=$default_zrel
                cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $zrel
  $default_units,
  $nam_cvarname
/
EOF
                              elif [ "$var" == "PZS" ]; then
                  cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  $default_units,
  $default_geopot,
  $nam_cvarname
/
EOF

                elif [ "$var" == "PRAIN" ]; then
                  cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $default_rainmm,
  $default_snowmm,
  $single,
  $used_acc,
  $nam_cvarname
/
EOF
                elif [ "$var" == "PWINDDIR" -o "$var" == "PWINDSPEED" ]; then
                  cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $single,
  $nam_cvarname
/
EOF
                elif [ "$var" == "PSNOW" ]; then
                  cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $default_snowmm,
  $used_acc,
  $nam_cvarname
/
EOF
                elif [ "$var" == "PDIR_SW" -o "$var" == "PLW" ]; then
                  cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_rad_units,
  $used_acc,
  $nam_cvarname
/                 
EOF
              else
                cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
  NAM_FORMAT="$inp_format",
  FSTEP0=$fstep0,
  FSTEP=$fstep,
  LSTEP=$lstep,
  STEPINT=$stepint,
  $default_units,
  $nam_cvarname
/
EOF

              fi
            fi
          fi
        fi
      ;;
      # Link and possibly extract observations from KDVH for mode=ASCII 
      "ASCII")
        [ "$zlev" != "" -a "$zlev" != "  LZ2M=.TRUE.," ] && echo "Mismatch in ZREF" && exit 1
        [ "$ulev" != "" -a "$ulev" != "  LU10M=.TRUE.," ] && echo "Mismatch in UREF" && exit 1
        [ "$zlev" == "" ] && zlev="  LZ2M=.TRUE.,"
        [ "$ulev" != "" ] && ulev="  LU10M=.TRUE.,"

        if [ "$inp_format" == "KDVH" ]; then
          #set -x
          $KDVH_DIR/genForcing.sh $startDTG $endDTG $stnr $var "$stations" || exit 1
          mv figl_input_ascii_${var} $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var}
          #set +x
        else
          if [ "$geoMode" == "points" ]; then
            case $var in
              "PLON")
                cat > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var} << EOF
$var $startDTG
$startDTG $lons
EOF
              ;;
              "PLAT")
                cat > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var} << EOF
$var $startDTG
$startDTG $lats
EOF
              ;;
              "PZS")
                cat > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var} << EOF
$var $startDTG
$startDTG $pzss
EOF
              ;;
              *)
                echo "Please manually modify $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var}"
              ;;
            esac
          else
            echo "Please manually modify $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var}"
          fi
        fi
        # Create ASCII FIGL namelist block
        cat >> namelist << EOF
&NAM_$var
  NAM_MODE="$mode",
/
EOF
        found=1
      ;;
      *)
        echo "Mode $mode is not allowed!"
        exit 1
      ;;
    esac
    #set +x
 fi
}


default_tstep=3600
forc_format="NETCDF"
default_mode="FIMEX"
default_inp_format=""
default_fstep=""
default_lstep=""
default_fcint=""
default_stepint=""
default_filepattern=""
default_config=""
default_level=""
zrel_mode=""
default_geopot="LGEOPOT=.FALSE."
default_single="LSINGLE=.FALSE."
default_acc="LACC=.TRUE."
default_rainmm="LRAINMM=.FALSE."
default_snowmm="LSNOWMM=.FALSE."
default_units="LUNIT=.TRUE."
default_rad_units="LUNIT=.TRUE."
if [ "$#" -eq "0" ]; then
  usage
fi

screenlevel=0
prepare=1
set -- $(getopt adgoGOAuURMr:st:f:c:F:L:S:P:I:H: "$@")
while [ $# -gt 0 ]; do
  case "$1" in
    (-a) forc_format="ASCII";;
    (-g) default_mode="GL";;
    (-r) zrel_mode=$2; shift;;
    (-o) default_mode="ASCII";;
    (-t) default_tstep=$2; shift;;
    (-f) default_inp_format=$2; shift;;
    (-c) default_config=$2; shift;;
    (-d) prepare=0;;
    (-F) default_fstep=$2; shift;;
    (-L) default_lstep=$2; shift;;
    (-s) screenlevel=1;;
    (-S) default_stepint=$2; shift;;
    (-P) default_filepattern=$2; shift;;
    (-I) default_fcint=$2; shift;;
    (-H) default_level=$2; shift;;
    (-G) default_geopot="LGEOPOT=.TRUE.";;
    (-O) default_single="LSINGLE=.TRUE.";;
    (-A) default_acc="LACC=.FALSE.";;
    (-u) default_units="LUNIT=.FALSE.";;
    (-U) default_rad_units="LUNIT=.FALSE.";;
    (-R) default_rainmm="LRAINMM=.TRUE.";;
    (-M) default_snowmm="LSNOWMM=.TRUE.";;
    (--) shift; break;;
    (-*) echo "$0: error - unrecognized option $1" 1>&2; exit 1;;
    (*)  break;;
  esac
  shift
done

if [ "$#" -ne "3" -a "$#" -ne "4" -a "$#" -ne "5" ]; then
  usage
else
  startDTG=$1
  if [ "$startDTG" -lt "1900010100" -o "$startDTG" -gt "2100010100" ]; then
    echo "Please provide a valid startDTG (10 digits): $startDTG"
    exit 1
  fi
  endDTG=$2
  if [ "$endDTG" -lt "1900010100" -o "$endDTG" -gt "2100010100" ]; then
    echo "Please provide a valid endDTG (10 digits): $endDTG"
    exit 1
  fi
  geoMode=$3
  geoFile=$4
  configFile=""
  has_config=0
  [ "$#" -eq "5" ] && configFile=$5 && has_config=1

  if [ "$zrel_mode" != "" ]; then
    case $zrel_mode in
      "rel")
        default_zrel="LRELATIVE=.TRUE."
      ;;
      "spes")
        default_zrel="LRELATIVE=.FALSE."
      ;;
      *)
        echo "Invalid rel_mode $zrel_mode"
        exit 1
      ;;
    esac
  else
    default_zrel=""
  fi

  #set -x
  # Default values
  case $default_mode in
    "FIMEX")
      [ "$default_inp_format" == "" ] && default_inp_format="netcdf"
      case $default_inp_format in
        "netcdf")
          [ "$default_fstep"   == "" ] && default_fstep=4
          [ "$default_lstep"   == "" ] && default_lstep=9
          [ "$default_fcint"   == "" ] && default_fcint=6
          [ "$default_stepint" == "" ] && default_stepint=1
          dtg=$startDTG
          hh_first=`echo $dtg | cut -c9-10`
          default_fstep0=$(( $hh_first % $default_fcint ))
          # Fimex starts from zero...
          [ $default_fstep0 -ne 0 ] && default_fstep0=$(( $default_fstep0 + 1))
          [ "$default_level"   == "" ] && default_level="ML65"
          [ "$default_filepattern" == "" ] && default_filepattern="/lustre/storeB/immutable/short-term-archive/DNMI_AROME_METCOOP/@YYYY@/@MM@/@DD@/AROME_MetCoOp_@HH@_fp.nc_@YYYY@@MM@@DD@"
          [ "$default_zrel" == "" ] && default_zrel="LRELATIVE=.TRUE."
          [ "$default_config"  != "" ] && default_config="" && echo "Config file is neglected as it is not needed for netcdf"
        ;;
        "felt")
          [ "$default_fstep"   == "" ] && default_fstep=4
          [ "$default_lstep"   == "" ] && default_lstep=9
          [ "$default_fcint"   == "" ] && default_fcint=6
          [ "$default_stepint" == "" ] && default_stepint=1
          dtg=$startDTG
          hh_first=`echo $dtg | cut -c9-10`
          default_fstep0=$(( $hh_first % $default_fcint ))
          # Fimex starts from zero...
          [ $default_fstep0 -ne 0 ] && default_fstep0=$(( $default_fstep0 + 1))
          [ "$default_level"   == "" ] && default_level="ML65"
          [ "$default_filepattern" == "" ] && default_filepattern="/vol/fou/atmos/arcive/harmonie25_svalbard/@YYYY@/@MM@/@DD@/har25_svalbard_@HH@.dat_@YYYY@@MM@@DD@"
          [ "$default_zrel" == "" ] && default_zrel="LRELATIVE=.FALSE."
          if [ "$default_config" == "" ]; then
            echo "For mode=$default_mode and file format=$default_inp_format you must specify a config file by -c"
            exit 1
          fi
        ;;
        "grib")
          [ "$default_fstep"   == "" ] && default_fstep=0
          [ "$default_lstep"   == "" ] && default_lstep=0
          [ "$default_fcint"   == "" ] && default_fcint=6
          [ "$default_stepint" == "" ] && default_stepint=1
          # For single time files
          tdiff=$(($default_lstep - $default_fstep))
          if [ "$tdiff" -eq "0" ]; then
            [ "$default_fstep0"  == "" ] && default_fstep0=0
          else
            default_fstep0=$(( $hh_first % $default_fcint ))
            # Fimex starts from zero...
            [ $default_fstep0 -ne 0 ] && default_fstep0=$(( $default_fstep0 + 1))
          fi
          [ "$default_level"   == "" ] && default_level="ML65"
          [ "$default_filepattern" == "" ] && default_filepattern="/opdata/arome2_5/work/@HH@/fc@YYYY@@MM@@DD@@HH@+@LLL@grib_fp"
          [ "$default_zrel" == "" ] && default_zrel="LRELATIVE=.FALSE."
          if [ "$default_config" == "" ]; then 
            echo "For mode=$default_mode and file format=$default_inp_format you must specify a config file by -c"
            exit 1
          fi
        ;;
        *)
          echo "Mode $default_mode and $default_inp_format is not supported!"          
          exit 1
        ;;
      esac
    ;;
    "GL")
      [ "$default_inp_format" == "" ] && default_inp_format="fa"
      case $default_inp_format in
        "fa")
          [ "$default_fstep"   == "" ] && default_fstep=0
          [ "$default_lstep"   == "" ] && default_lstep=0
          [ "$default_fcint"   == "" ] && default_fcint=3
          [ "$default_stepint" == "" ] && default_stepint=1
          [ "$default_fstep0"  == "" ] && default_fstep0=0
          [ "$default_level"   == "" ] && default_level="ML65"
          [ "$default_filepattern" == "" ] && default_filepattern="$ARCHIVE_ROOT/@YYYY@/@MM@/@DD@/@HH@/ICMSHHARM+@LLLL@"
        ;;
        "grib")
          [ "$default_fstep"   == "" ] && default_fstep=0
          [ "$default_lstep"   == "" ] && default_lstep=0
          [ "$default_fcint"   == "" ] && default_fcint=3
          [ "$default_stepint" == "" ] && default_stepint=1
          [ "$default_fstep0"  == "" ] && default_fstep0=0
          [ "$default_level"   == "" ] && default_level="ML65"
          [ "$default_filepattern" == "" ] && default_filepattern="$ARCHIVE_ROOT/@YYYY@/@MM@/@DD@/@HH@/fc@YYYY@@MM@@DD@@HH@+@LLL@grib"
        ;;
        *)
          echo "Mode $default_mode and $default_inp_format is not supported!"          
          exit 1
        ;;
      esac
    ;;
    "ASCII")
      [ "$default_inp_format" == "" ] && default_inp_format="KDVH"
      default_level="OBS"
    ;;
    *)
      echo "Mode $default_mode is not supported!"          
      exit 1
    ;;
  esac

  # Set SURFEX path
  if [ "$SRC_SURFEX" == "" ]; then
    echo "You have not set your surfex drectory"
    exit 1
  else
    echo "Creating namelists in $PWD"
    echo "Input data are found in $SRC_SURFEX/MY_RUN/DATA/figl"
  fi

  # Clean up existing data if any
  [ -d $SRC_SURFEX/MY_RUN/DATA/figl ] && rm -r $SRC_SURFEX/MY_RUN/DATA/figl
  mkdir -p $SRC_SURFEX/MY_RUN/DATA/figl

  # Read geometry information
  case $geoMode in
    "domain")
    if [ -f $geoFile ]; then
      echo "Reading domain definition"
      nline=1
      ldegrees=".FALSE."
      while read line; do
        if [ "$line" != "" ]; then
          echo $line | grep '^#' > /dev/null 2>&1
          if [ "$?" -ne "0" ]; then
            if [ "$nline" -eq "1" ]; then
              if [ "$line" != "$geoMode" ]; then
                echo "The file $geoFile is not a valid file for geoMode=$geoMode"
                exit 1
              fi
            fi
            if [ "$nline" -eq "2" ]; then
               nx=`echo $line | awk {' print $1 '}`
               ny=`echo $line | awk {' print $2 '}`
               npoints=$(( $nx * $ny ))
               echo $nx $ny $npoints
            fi
            if [ "$nline" -eq "3" ]; then
              projstring=$line
              proj=""
              echo $projstring | grep -i "+proj=latlon" > /dev/null && proj="latlon"
              echo $projstring | grep -i "+proj=lcc" > /dev/null && proj="rotlamb"
              if [ "$proj" == "" ]; then
                echo "Found no projection in $domaindef"
                exit 1
              fi
              case $proj in
                "latlon")
                  ldegrees=".TRUE."
                  cgrid="LONLAT REG"
                ;;
                "rotlamb")
                 ldegrees=".FALSE."
                 cgrid="CONF PROJ"
                ;;
                *)
                  echo "Proj $proj not defined!"
                  exit 1
                ;;
              esac
            fi
            if [ "$nline" -eq "4" ]; then
              x1=`echo $line | awk {' print $1 '}`
              x2=`echo $line | awk {' print $2 '}`
              dx=`echo $line | awk {' print $3 '}`
              xx=`perl -e "print($x1+$dx);"`
              clons="$x1,$xx,...,$x2"
            fi
            if [ "$nline" -eq "5" ]; then
              y1=`echo $line | awk {' print $1 '}`
              y2=`echo $line | awk {' print $2 '}`
              dy=`echo $line | awk {' print $3 '}`
              yy=`perl -e "print($y1+$dy);"`
              clats="$y1,$yy,...,$y2"
            fi
            nline=$(( $nline + 1 ))
          fi
        fi
      done < "$geoFile"
      if [ "$npoints" -eq "0" ]; then
        echo "ERROR: No points found in $geoFile!"
        exit 1
      fi
      # npoints should be 0 in namelist file for domains
      npoints_figl=0
      case $proj in
        # Calculate x,y values for rotated lambert from centre points and resolution
        "rotlamb")
           if [ "$dx" != "$dy" ]; then
             echo "Resolution must be uniform $dx != $dy"
             exit 1
           fi
           ndx=`perl -e "print(($nx-1)/2);"`
           xx1=`perl -e "print($ndx*$dx);"`
           xx2=`perl -e "print(($ndx-1)*$dx);"`
           clons="-$xx1,-$xx2,...,$xx1"
           ndy=`perl -e "print(($ny-1)/2);"`
           yy1=`perl -e "print($ndy*$dy);"`
           yy2=`perl -e "print(($ndy-1)*$dy);"`
           clats="-$yy1,-$yy2,...,$yy1"
           siny2=`perl -e " use Math::Trig;print(sin(deg2rad($y2)));"` 
        ;;
      esac
    else
      echo "Domain definition $geoFile not found"
      exit 1
    fi
  ;;
  "points")
    if [ -f $geoFile ]; then
      echo "Reading station list:"
      lons=""
      lats=""
      pzs=""
      dxdy=""
      npoints=0
      stations=""
      nline=1
      while read line; do
        if [ "$line" != "" ]; then
          echo $line | grep '^#' > /dev/null 2>&1
          if [ "$?" -ne "0" ]; then
            if [ "$nline" -eq "1" ]; then
              if [ "$line" != "$geoMode" ]; then
                echo "The file $geoFile is not a valid file for geoMode=$geoMode"
                exit 1
              fi
            else
              npoints=$(($npoints+1));
              wmo=`echo $line | awk {'print $1'}`
              sno=`echo $line | awk {'print $2'}`
              if [ "$stations" == "" ]; then
                stations="$sno"
              else
                stations="$stations $sno"
              fi
              lat=`echo $line | awk {'print $3'}`,
              lon=`echo $line | awk {'print $4'}`,
              pzs=`echo $line | awk {'print $5'}`,
              nam=`echo $line | awk {'print $6" "$7" "$8" "$9'}`
              echo "Station ${npoints}: $lon $lat $pzs $nam"
              lons="$lons $lon"
              lats="$lats $lat"
              pzss="$pzss $pzs"
              dxdy="$dxdy 0.01,"
            fi
            nline=$(( $nline + 1 ))
          fi
        fi
      done < "$geoFile"
      if [ "$npoints" -eq "0" ]; then
        echo "ERROR: No points found in $geoFile!"
        exit 1
      fi
      npoints_figl=$npoints
      cgrid="LONLATVAL"
    else
      echo "You must provide a file for stationlist. $geoFile does not exists!"
      exit 1
    fi
  ;;
  *)
    echo "Invalid mode $geoMode" 
    exit 1
  esac

  # Make PGD namelist
  if [ "$prepare" -eq "1" ]; then
    echo "Create OPTIONS.nam_pgd based on input"
    cat > OPTIONS.nam_pgd.pm <<EOF
%pgd=(
 NAM_PGD_GRID=>{
  CGRID=>'"$cgrid",',
 },
 NAM_LONLATVAL=>{
  NPOINTS => '$npoints_figl,',
  XX      => '$lons,',
  XY      => '$lats,',
  XDX     => '$dxdy,',
  XDY     => '$dxdy,',
 },
 NAM_LONLAT_REG=>{
  XLONMIN => '$x1,',
  XLONMAX => '$x2,',
  XLATMIN => '$y1,',
  XLATMAX => '$y2,',
  NLON    => '$nx,',
  NLAT    => '$ny,',
 },
 NAM_CONF_PROJ=>{
  XLAT0   => '$y2,',
  XLON0   => '$x2,',
  XRPK    => '$siny2,',
  XBETA   => '0.,',
 },
 NAM_CONF_PROJ_GRID=>{
  NIMAX   => '$nx,',
  NJMAX   => '$ny,',
  XLATCEN => '$y1,',
  XLONCEN => '$x1,',
  XDX     => '$dx,',
  XDY     => '$dy,',
 },
);
EOF
  fi

  # Create FIGL namelist (default options)
cat > namelist << EOF
&FORCING
  NAM_MODE="$default_mode",
  NAM_FORMAT="$default_inp_format",
  FORC_INTERV=$default_tstep,
  FSTEP0=$default_fstep0,
  FSTEP=$default_fstep,
  LSTEP=$default_lstep,
  STEPINT=$default_stepint,
  NPOINTS=$npoints_figl,
  NAM_LATS=$lats,
  NAM_LONS=$lons,
  LCONTINUE_ON_ERROR=.TRUE.,
  MYPRINTLEV=0,
  PROJSTRING=$projstring,
  CLONS="$clons",
  CLATS="$clats",
  LDEGREES=$ldegrees,
/
EOF
  # Create or link GL namelist
  if [ "$default_mode" == "GL" ]; then
    if [ "$has_config" -eq "1" ]; then
      ln -sf $configFile naminterp
      has_config=0
    else
      cat > naminterp << EOF
&naminterp
  LIGNORE_DUPLICATES =.TRUE.,
/
EOF
    fi
  fi

  #set -x
  # Read config file and link input files
  vars="PTA PQA PPS PWINDSPEED PWINDDIR PRAIN PSNOW PDIR_SW PLW PSCA_SW PCO2 PLON PLAT PZS PUREF PZREF"
  notfound=""
  zdef=""
  zlev=""
  ulev=""
  udef=""
  inpts=0
  if [ "$has_config" -eq "1" ]; then
    for test_var in $vars; do
      echo $test_var
      found=0
      if [ -f $configFile ]; then
        while read line; do
          if [ "$line" != "" ]; then
            echo $line | grep '^#' > /dev/null 2>&1
            if [ "$?" -ne "0" ]; then
              var=`echo $line | awk {' print $1 '}`
              if [ "$var" == "$test_var" ]; then
                found=1
                mode=`echo $line | awk {' print $2 '}`
                inp_format=`echo $line | awk {' print $3 '}`
                filepattern=`echo $line | awk {' print $4 '}`
                fstep=`echo $line | awk {' print $5 '}`
                lstep=`echo $line | awk {' print $6 '}`
                stepint=`echo $line | awk {' print $7 '}`
                fcint=`echo $line | awk {' print $8 '}`
                level=`echo $line | awk {' print $9 '}`
                varname=`echo $line | awk {' print $10 '}`
                lacc=`echo $line | awk {' print $11 '}`
                config=`echo $line | awk {' print $12 '}`
                echo $var $mode $inp_format $filepattern $fstep $lstep $stepint $fcint $level $varname $lacc $config
                if [ "$mode" == "ASCII" ]; then
                  createLinks $var $mode $inp_format
                else
                  createLinks $var $mode $inp_format "$filepattern" $fstep $lstep $stepint $fcint $level $varname $lacc "NA" $config
                fi
              fi
            fi
          fi
        done < "$configFile"
      else
        echo "Config file $configFile not found!"
        exit 1
      fi
      if [ "$found" -eq "0" ]; then
        echo "Did not find $test_var in config file. Using default values."
        notfound="$notfound $test_var"
      fi
    done
    # Using default values for the values not found
    vars=$notfound
  fi

   if [ "$vars" != "" ]; then
    echo "Using default values for $vars"
    # Using only default mode
    link_created=0
    if [ "$default_mode" == "ASCII" ]; then
      if [ "$default_inp_format" == "KDVH" ]; then
        if [ "$geoMode" == "points" ]; then
          for var in $vars; do
            case $var in
              "PLON")
                cat > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var} << EOF
$var $startDTG
$startDTG $lons
EOF
              ;;
              "PLAT")
                cat > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var} << EOF
$var $startDTG
$startDTG $lats
EOF
              ;;
              "PZS")
                cat > $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var} << EOF
$var $startDTG
$startDTG $pzss
EOF

              ;;
              *)
                #set -x
                /lustre/storeB/project/nwp/surfex/FORCING/KDVH/genForcing.sh $startDTG $endDTG $stnr $var "$stations" || exit 1
                mv figl_input_ascii_${var} $SRC_SURFEX/MY_RUN/DATA/figl/figl_input_ascii_${var}
                #set +x
              ;;
            esac
          done
          link_created=1
        else
          echo "It is not possible to extract observations from KDVH unless geoMode is points"
          exit 1
        fi
      fi
    fi
    # Loop all times and link the different variables
    if [ "$link_created" -eq "0" ]; then
      createLinks "NA" $default_mode $default_inp_format "$default_filepattern" $default_fstep $default_lstep $default_stepint $default_fcint $default_level "NA" "NA" "$vars" $default_config
    fi
  fi
  cat >> namelist << EOF
&NAM_PZREF
$zlev
/
&NAM_PUREF
$ulev
/
EOF

  # Create MY_PARAM
  cat > MY_PARAM.nam << EOF
&NAM_MY_PARAM  YEXPERIMENT_NAME   = 'FIGL        ',
               NUMBER_GRID_CELLS  = $npoints          ,
               NUMBER_OF_TIME_STEPS_INPUT  = $inpts   ,
               NUMBER_OF_TIME_STEPS_FINAL  = $inpts   ,
               ZATM_FORC_STEP     = $default_tstep            ,
               YFORCING_FILETYPE  = "$forc_format"    ,
/
EOF
fi
