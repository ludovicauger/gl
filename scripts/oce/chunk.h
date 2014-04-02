echo "starting chunk.h"
#
#  Defines the control variables for three types of 'chunking', needed
#  for seasonal and longer runs of the coupled model.
#
#  The first two types of chunking make up an inner level. The idea is
#  to split the run into a number of 'subchunks', so that each job on
#  the computer has a modest run-time, allowing greater flexibility of
#  scheduling, and the possibility of faster recovery from failures.
#
#  Normally only the first type of subchunking is used, but in operations
#  we require some of the six month forecasts to be 'transmuted' into a
#  different forecast, and then extended to 12 months. This is implemented
#  as a special 'extended run' subchunk. Both types of subchunking
#  assume that the integration first completes, and then the whole of
#  the integration is processed and archived.
#
#  The last type of chunking is an outer level of chunks, suitable for use
#  in long runs. When each chunk is complete, it can then be archived,
#  and that part of the data removed. 
#
#  The subchunks can be forced to always end on calendar month boundaries
#  by setting FCCHUNKSUBCM (for the multiyear suite this is not necessary,
#  since calendar month boundaries are always used anyway). For the extended
#  range forecast, this means the extended forecast starts later than
#  requested: some tasks need to know the requested stop, some the actual.
#
#  In all cases, chunks must be an integer number of days to allow proper
#  sychronization by OASIS of the coupling - the script ensures this
#  automatically. For the multiyear suite, forecasts must start at 0Z on
#  the 1st of a month. For other suites, there is no restriction. However,
#  all chunks will finish at the same time as they start (0Z, 12Z)
#  regardless of calendar month boundaries. 
#
#  The units of the chunk boundaries and restart points are hours.
#
# Inputs to chunk.h:
#    OCSUITE           - eg seasonal or multiyear
#    FCLENGTH          - total length of standard run (inc. outer level chunks)
#    FCLENGTHEXTEND    - total length of extended run (or 0)
#    FCCHUNKSUBTOT     - number of subchunks in standard run (per chunk)
#    FCCHUNKSUBEXTENDTOT  - number of subchunks in extended run (or 0)
#    FCCHUNKSUBCM      - 1 if force subchunks to be whole calendar months (default 0)
#    FCCHUNKTOT        - number of 'outer level' chunks (normally 1)
#    FCCHUNK           - value of present chunk    (from SMS, default 1)
#    FCCHUNKSUB        - value of present subchunk (from SMS, default 1)
#    INEXTENDED        - 1 if in extended family   (from SMS, default 0)
#
# Output from chunk.h:
#    chunkstart        - start of present subchunk
#    chunkstop         - stop of present subchunk
#    restarts          - string defining IFS restarts
#    FCSTART           - start of present outer chunk (normally 0)
#    FCSTOP            - stop of present outer chunk (normally FCLENGTH)
#    TOTCHUNKS         - total number of chunks/subchunks
#    chunkprev         - number of previous chunk
#    mchunkprev        - number of previous subchunk

FCCHUNKSUBEXTENDTOT=${FCCHUNKSUBEXTENDTOT:-0}
FCCHUNKSUBTOT=${FCCHUNKSUBTOT:-1}
FCLENGTHEXTEND=${FCLENGTHEXTEND:-0}
FCCHUNKTOT=${FCCHUNKTOT:-1}
FCLENGTH=${FCLENGTH:-%FCLENGTH%}
FCCHUNKSUBCM=${FCCHUNKSUBCM:-0}

if [[ $FCCHUNKSUBEXTENDTOT -gt 0 && $FCCHUNKTOT -gt 1 ]] ; then
   echo "Setting FCCHUNKSUBEXTENDTOT and FCCHUNKTOT greater than 1"
   echo "at the same time is not supported"
   exit 1
fi

if [[ $FCCHUNKSUBEXTENDTOT -gt 0 ]] ; then
   TOTCHUNKS=$(( FCCHUNKSUBEXTENDTOT + FCCHUNKSUBTOT ))
else
   TOTCHUNKS=$(( FCCHUNKTOT * FCCHUNKSUBTOT ))
fi

FCCHUNK=%FCCHUNK:1%
FCCHUNKSUB=%FCCHUNKSUB:1%
inextended=%INEXTENDED:0%

if [[ $TOTCHUNKS -gt 1 || $SVRF = "yes" ]]; then
   echo "Multiple chunks and/or restarts"

# Option 1: No outer chunks, but possibly include extended forecast chunks

   if [[ "$OCSUITE" != "multiyear" ]] ; then
# settings for whole calendar months 
      ymdstart=$(substring $BASETIME 1 8)
      ystart=$(substring $BASETIME 1 4)
      mstart=$(substring $BASETIME 5 6)
      ymdstop=$(newdate $BASETIME $FCLENGTH )
      ystop=$(substring $ymdstop 1 4)
      mstop=$(substring $ymdstop 5 6)
      dstop=$(substring $ymdstop 7 8)
      (( nmonths = (ystop-ystart)*12+mstop-mstart ))
      (( dstop > 1 )) && (( nmonths = nmonths+1 ))
      (( nsubmon = nmonths/FCCHUNKSUBTOT ))
      (( n_addsubmon = nmonths - FCCHUNKSUBTOT*nsubmon ))
# settings for equal split in whole days
      fcchunksublen=$(( FCLENGTH / FCCHUNKSUBTOT ))
      fcchunksublen=$(( 24*(fcchunksublen/24) ))

      startpoint[0]=0
      subchunk=1
      i=0
      while (( subchunk < FCCHUNKSUBTOT )) ; do 
         i=$((i+1))
         if [[ $FCCHUNKSUBCM = 1 ]] ; then
            (( nmon = i * nsubmon ))
            if (( subchunk <= n_addsubmon )) ; then
              (( nmon = nmon + subchunk ))
            else
              (( nmon = nmon + n_addsubmon ))
            fi
            mstoppoint=$(rundays $ymdstart 999 $nmon )
            (( mstoppoint = mstoppoint * 24 ))
            if (( mstoppoint > FCLENGTH )) ; then
              set +x
              echo "Sub chunks with calendar month boundaries requested (FCCHUNKSUBCM=1),"
              echo "but there are more sub chunks than months, so this is not possible."
              echo "Please check size of FCCHUNKSUBTOT."
              set -x
              exit 1
            fi
            startpoint[$i]=$mstoppoint
         else
            startpoint[$i]=$((subchunk*fcchunksublen));
         fi
         subchunk=$((subchunk + 1))
      done
      startpoint[$FCCHUNKSUBTOT]=$FCLENGTH

# For extended part, subchunk boundaries will again be the end
# of calendar months, even though end of first forecast period 
# was not.
      if [[ $inextended = 1 ]] ; then
      dstopext=$(newdate $BASETIME $FCLENGTHEXTEND )
      ystopext=$(substring $dstopext 1 4)
      mstopext=$(substring $dstopext 5 6)
      dstopext=$(substring $dstopext 7 8)
      (( nmonthsext = (ystopext-ystop)*12+mstopext-mstop ))
      (( dstopext > 1 )) && (( nmonthsext = nmonthsext+1 ))
      (( nsubmonext = nmonthsext/FCCHUNKSUBEXTENDTOT ))
      (( n_addsubmonext = nmonthsext - FCCHUNKSUBEXTENDTOT*nsubmonext ))
      (( nmonthskip = nmonths ))
      (( dstop > 1 )) && (( nmonthskip = nmonthskip-1 ))
      fcchunksublen=$(( (FCLENGTHEXTEND-FCLENGTH) / FCCHUNKSUBEXTENDTOT ))
      fcchunksublen=$(( 24*(fcchunksublen/24) ))

      subchunk=1
      i=$FCCHUNKSUBTOT
      while (( subchunk < FCCHUNKSUBEXTENDTOT )) ; do 
         i=$((i+1))
         if [[ $FCCHUNKSUBCM = 1 ]] ; then
            (( nmon = nmonthskip + subchunk * nsubmonext ))
            if (( subchunk <= n_addsubmonext )) ; then
              (( nmon = nmon + subchunk ))
            else
              (( nmon = nmon + n_addsubmonext ))
            fi
            mstoppoint=$(rundays $ymdstart 999 $nmon )
            (( mstoppoint = mstoppoint * 24 ))
            if (( mstoppoint > FCLENGTHEXTEND )) ; then
              set +x
              echo "Sub chunks with calendar month boundaries requested (FCCHUNKSUBCM=1),"
              echo "but there are more sub chunks than months, so this is not possible."
              echo "Please check size of FCCHUNKSUBEXTENDTOT."
              set -x
              exit 1
            fi
            startpoint[$i]=$mstoppoint
         else
            startpoint[$i]=$((subchunk*fcchunksublen+FCLENGTH));
         fi
         subchunk=$((subchunk + 1))
      done
      startpoint[$TOTCHUNKS]=$FCLENGTHEXTEND
      fi

      chunkstartpos=$((FCCHUNKSUB-1))
      chunkstoppos=$((chunkstartpos+1)) 
      chunkstart=${startpoint[$chunkstartpos]};
      chunkstop=${startpoint[$chunkstoppos]};
      FCSTART=0
      FCSTOP=$FCLENGTH
      if [[ $inextended = 1 ]] ; then
        FCSTOP=$FCLENGTHEXTEND
      fi

   elif [[ "$OCSUITE" = "multiyear" ]] ; then

# Option 2: Multiyear suite, with outer chunks and no extended forecast

      chkstart=$(substring $BASETIME 7 10 )
      if [[ $chkstart != "0100" ]] ; then
        echo "multiyear must start at beginning of month"
        exit 1
      fi
      startpoint[0]=0
      i=0
      mlist=$( /home/rd/ocx/bin/chunks_monthly $BASETIME $FCCHUNKTOT $FCCHUNKLENGTH $FCCHUNKSUBTOT $TSTEP )
      for mstartpointTemp in $mlist; do
        i=$((i+1))
        startpoint[$i]=$mstartpointTemp
      done

      chunkstartpos=$(((FCCHUNK-1)*FCCHUNKSUBTOT+FCCHUNKSUB-1))
      chunkstoppos=$((chunkstartpos+1)) 
      chunkstart=${startpoint[$chunkstartpos]}
      chunkstop=${startpoint[$chunkstoppos]}
      FCSTART=${startpoint[$(((FCCHUNK - 1)*FCCHUNKSUBTOT))]}
      FCSTOP=${startpoint[$((FCCHUNK*FCCHUNKSUBTOT))]}

   fi
   restarts="-1,-$chunkstop"
else
   restarts="-1,-9999"
   chunkstart=0
   chunkstop=$FCLENGTH
   FCSTART=0
   FCSTOP=$FCLENGTH
fi



export  FCCHUNK
export  FCCHUNKSUB
export  chunkstart
export  chunkstop
export  restarts
export  FCSTART
export  FCSTOP
export  TOTCHUNKS



chunkprev=$((FCCHUNKSUB - 1))
if ((chunkprev >0 )); then
   mchunkprev=$FCCHUNK
else
  chunkprev=$FCCHUNKSUBTOT
  mchunkprev=$((FCCHUNK - 1))
fi

export chunkprev mchunkprev

echo "end of chunk.h"
