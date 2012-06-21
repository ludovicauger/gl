SUBROUTINE snow_analysis

#include "tsmbkind.h"

USE YOMSUR   , ONLY : RMSNDS   ,RMXHDF   ,RMXHSG   ,NSNFSC   ,RMSNFS
USE NMBRING  , ONLY : NVNUMB
USE COMOBS   , ONLY : N_SDEPTH ,N_SFALL
USE YOMARRAYS, ONLY : INDEXV   ,SD_FIELD ,SF_FIELD ,RMELTING ,&
            &RINCR    ,FG_INPUT_FIELD, SNOW_DENSITY
USE YOMSSA   , ONLY : L_USE_SDEPTH_OBS,L_USE_SFALL_OBS,L_USE_OBS,&
            &L_USE_FG_FIELD,L_SNOW_DEPTH_ANA
USE YOMFIELDS, ONLY : NLEN_ONE_SUPERFIELD
USE PAROBS
use yomiod, only : nout


IMPLICIT NONE


!**   SUBROUTINE SNWANL - SNOW ANALYSIS

!     D. VASILJEVIC     ECMWF     12/10/87
!     S. SAARINEN       ECMWF     30/11/95 (Fortran-90 version)

!**   PURPOSE
!     -------

!        SNOW ANALYSIS

!**   INTERFACE
!     ---------

!        SNOW_ANALYSIS IS CALLED BY SUBROUTINE CONTROL_SSA

!**   METHOD
!     ------

!        SNOW ANALYSIS IS DONE USING SUCCESSIVE CORRECTION METHOD.

!**   EXTERNALS
!     ---------

!        SUCSNW - SUCCESSIVE CORRECTION SCAN FOR SNOW ANALYSIS

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "sucsnw.h"
#include "melting.h"
#include "snow_fg.h"
#include "scan_obs.h"
#include "statsr.h"
END INTERFACE


INTEGER_M :: JSCAN, i_NSNFSC, j
REAL_B, parameter :: zeps = 0.001_JPRB
INTEGER_M :: ilandsea
logical, parameter :: LL_reject = .TRUE.
logical LL_update_orog, LL_ignore_mask


!*       1.       SNOW DEPTH ANALYSIS USING FIRST SNOWFALL INFORMATION
!                 ----------------------------------------------------
!                 TO DERIVE SNOWFALL ANALYSIS, WHICH IS THEN USED TO
!                 -------------------------------------------------
!                 FIND OUT SNOW DEPTH ANALYSIS FIRST GUESS
!                 ----------------------------------------

1 CONTINUE

!*          1.1   SNOW ANALYSIS (USING SUCCESSIVE CORRECTION METHOD)


write(NOUT,*)'SNOW_ANALYSIS: Snow depth first guess creation'
write(NOUT,*)'1) SNOWFALL ANALYSIS'
1001 format(10x,a,f20.2,' meters')
write(NOUT,1001) '        SCAN RADIUS (RMAX) : ',RMSNFS(1)
write(NOUT,1001) 'MAX HEIGHT DISTANCE (HMAX) : ',RMXHDF
write(NOUT,*)'2) INITIAL SNOW DEPTH FIRST GUESS'
write(NOUT,1001) 'MAX VERT. DIST. FOR INTERP.: ', RMXHSG
write(NOUT,*)'3) SNOW DEPTH ANALYSIS'
write(NOUT,1001) '        SCAN RADIUS (RMAX) : ',RMSNDS(1)
write(NOUT,1001) 'MAX HEIGHT DISTANCE (HMAX) : ',RMXHDF

ilandsea = 1
LL_update_orog = .TRUE.
LL_ignore_mask = .FALSE.

i_NSNFSC = NSNFSC
if (.not. L_use_obs) then
  write(NOUT,*) & 
&'*** There were no snow observations left/present at this stage'
  i_NSNFSC = 0
endif

if (.not. L_use_obs .and. L_use_fg_field) then
  write(NOUT,*) 'Since "L_use_fg_field" is TRUE ...'
  write(NOUT,*)&
   &'We use the snow depth f.g. input field for the analysis result'

  SD_FIELD(:) = FG_INPUT_FIELD(:)
  SF_FIELD(:) = 0
  RINCR(:) = 0 
 
  i_NSNFSC = 0
endif

if (L_SNOW_DEPTH_ANA) then
  write(NOUT,*) 'Since "L_SNOW_DEPTH_ANA" is TRUE ...'
  write(NOUT,*)&
   &'We use the snow depth f.g. as input field instead of empirical formula'

  SD_FIELD(:) = 1000._JPRB*FG_INPUT_FIELD(:)/SNOW_DENSITY(:) ! snow depth in mm
  SF_FIELD(:) = 0
  RINCR(:) = 0 
endif

110 CONTINUE
DO 130 JSCAN = 1,i_NSNFSC

!*          1.2   SNOW ANALYSIS BY MEANS OF SUCCESIVE CORRECTION

  120 CONTINUE

!*          1.2.1 SCAN OVER SNOW DATA COMING FROM RAIN
!                 (SNOWFALL INFORMATION IS USED)

  121 CONTINUE

! By-pass building of the FG field when taken from the model 

!*
  if (.not.L_SNOW_DEPTH_ANA) then 
!*
  do j=1,nlen_one_superfield
    RINCR(j) = 0
    SD_FIELD(j) = 0
    SF_FIELD(j) = 0
    INDEXV(j) = 0
  enddo

  CALL SUCSNW(RMSNFS(JSCAN),NVNUMB(46),RMXHDF,n_sfall,&
   &jpraw_var1, LL_ignore_mask)

  do j=1,nlen_one_superfield
    SF_FIELD(j) = RINCR(j)
  enddo
  CALL STATSR('SNOWFALL', SF_FIELD, zeps)


!*          1.2.2 Calculate snow melting part

  122 continue
  CALL MELTING
  CALL STATSR('SNOW MELTING',RMELTING)


!*          1.2.3 Sum up fields to get first guess for snow depth

  123 continue
  CALL SNOW_FG('SNOW DEPTH F.G.')
  CALL STATSR('SNOW DEPTH F.G.',SD_FIELD)

  FG_INPUT_FIELD(:) = SD_FIELD(:)
!*
  endif
!*

!*          1.2.4 Interpolate initial snow depth f.g. field to obs. points
!                 and calculate obs. departure i.e. observed value minus
!                 first guess

  124 continue
  CALL SCAN_OBS('INTERPOLATION',&
   &SD_FIELD,&
   &ilandsea, jpraw_departure,&
   &LL_update_orog, LL_reject)

  write(NOUT,*) 'SNOW_ANALYSIS: Obs. existence status after '//&
   &'SCAN_OBS("INTERPOLATION")'
  write(NOUT,*)'L_use_sdepth_obs = ',L_use_sdepth_obs
  write(NOUT,*)'L_use_sfall_obs  = ',L_use_sfall_obs
  write(NOUT,*)'L_use_obs        = ',L_use_obs


!*          1.2.5 PASS OVER THE SNOW DEPTH DATA
!                 (JUST CREATED SNOW DEPTH DEPARTURE INFORMATION IS USED)

  125 CONTINUE
  do j=1,nlen_one_superfield
    INDEXV(j) = 0
    RINCR(j) = 0
  enddo

  CALL SUCSNW(RMSNDS(JSCAN),NVNUMB(25),RMXHDF,n_sdepth,&
   &jpraw_departure, LL_ignore_mask)
  CALL STATSR('SNOW DEPTH INCREMENT', RINCR, zeps)

!*          1.2.6   CLOSE THE SCAN LOOP

130 CONTINUE


!*          1.3 Add increment (RINCR) to the existing initial SD_FIELD

CALL SNOW_FG('SNOW DEPTH ANALYSIS')
CALL STATSR('SNOW DEPTH ANALYSIS',SD_FIELD)

RETURN
END SUBROUTINE snow_analysis
