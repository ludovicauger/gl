SUBROUTINE AIREP_FLIGHT_PHASE(KTSLOT,KPOOLNO)

!**** SUBROUTINE AIREP_FLIGHT_PHASE - PROCESS CONVENTIONAL OBS (NO SATOB)

!*         DRASKO VASILJEVIC ECMWF          01/MAR/2001

!*    METHOD
!     ------

!*       THE ODB IS SCANNED FOR ALL AIREP OBSERVATIONS AND Dp/Dt calculated

!*    INTERFACE
!     ---------

!     ***CALL*AIREP_FLIGHT_PHASE(KTSLOT,KPOOLNO)
!     WHERE KTSLOT = TIME SLOT
!           KPOOLNO= POOL NO.

!*    EXTERNALS
!     ---------

!        GETDB    - GET DB
!        PUTDB    - STORE DB
!        CMOCTMAP - GET OBS./CODE TYPE SEQUENCE NO.s
!        ABOR1    - ABNORMAL TERMINATION

!        AIREP_FLIGHT_PHASE IS CALLED BY SUBROUTINE SUOBS

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMLUN   , ONLY : NULOUT   
USE YOMANCS  , ONLY : NMDI      ,RMDI, NHOUPDAY ,NMINPHOU, NSECPMIN, &
                     &Cruse_dpdt, Ascend_dpdt, Descend_dpdt
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBS   , ONLY : L_SMOOTH_DpDt, &
                     &No_Passes, Land_Take_off_time_limit, &
                     &Ascending_code, Descending_code

IMPLICIT NONE

INTEGER(KIND=JPIM) ,INTENT(IN) :: KTSLOT 
INTEGER(KIND=JPIM) ,INTENT(IN) :: KPOOLNO
INTEGER(KIND=JPIM) :: INFO(1), IRET, IERR

INTEGER(KIND=JPIM) :: ILEN, IOBS
INTEGER(KIND=JPIM) :: JOBS, IVNM

INTEGER(KIND=JPIM), EXTERNAL :: IYMD2CD

REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: I_Current_position_Pointer, I_Previous_position_Pointer
INTEGER(KIND=JPIM) :: I_Current_position_date, I_Previous_position_date
INTEGER(KIND=JPIM) :: I_Current_position_time, I_Previous_position_time
INTEGER(KIND=JPIM) :: I_Current_position_YYYYMMDD, I_Previous_position_YYYYMMDD
INTEGER(KIND=JPIM) :: I_Current_position_HHMMSS, I_Previous_position_HHMMSS
INTEGER(KIND=JPIM) :: I_Current_position_HHMM, I_Previous_position_HHMM
INTEGER(KIND=JPIM) :: I_Current_position_HH, I_Previous_position_HH
INTEGER(KIND=JPIM) :: I_Current_position_MM, I_Previous_position_MM
INTEGER(KIND=JPIM) :: I_Current_position_SS, I_Previous_position_SS
INTEGER(KIND=JPIM) :: I_Current_position_CENTURY_day, I_Previous_position_CENTURY_day
INTEGER(KIND=JPIM) :: I_no_of_flight_positions
INTEGER(KIND=JPIM) :: initial_same_time_count, I_previous_same_time_count
INTEGER(KIND=JPIM) :: jpass, jsmooth, jredo, I_Day_difference, I_Time_difference, I_Dt

REAL(KIND=JPRB)    :: Z_Current_position_pressure, Z_Previous_position_pressure
REAL(KIND=JPRB)    :: Z_Dp, Z_DpODt, Z_AbsDpDt

CHARACTER (LEN = 8) :: CL_Previous_FLIGHT_ID, CL_Current_FLIGHT_ID

LOGICAL :: LL_new_flight, Ll_do_previous_time, Ll_do_initial_time

!     ------------------------------------------------------------------
#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"

#include "openmp_obs.h"

!*       0.       AIREP OBS
!                 ---------


!*         0.1   INITIALIZE

IF (LHOOK) CALL DR_HOOK('AIREP_FLIGHT_PHASE',0,ZHOOK_HANDLE)
!*
WRITE(NULOUT,'('' *** Enter AIREP_FLIGHT_PHASE '',2(i5,x))') KTSLOT, KPOOLNO
CALL FLUSH(NULOUT)

!*         0.1.1 LOCAL SWITCHES


!*         0.1.2 GET AIREPs

IRET = 0
!CALL GETDB('AIREP_FLIGHT_STAGE',0,IRET,INFO,0,ZINFO,0,-1, KTSLOT, KPOOLNO, -1, -1, -1)
CALL GETDB('AIREP_FLIGHT_STAGE',0,IRET,INFO,0,ZINFO,0,-1,-1,-1, -1, -1, -1)

IF(IRET == 0) THEN
  WRITE(NULOUT,'(''     NO REPORTS (AIREP) AVAILABLE '')')
ELSE
  WRITE(NULOUT,'(''     REPORTS (AIREP) FOUND: '',I10)') IRET
ENDIF
CALL FLUSH(NULOUT)
ILEN = IRET

!*       1.       CALCULATE Dp/Dt
!                 ---------------
WRITE(NULOUT,'(''           AIREP_FLIGHT_PHASE; Dp/Dt Calculation '')')
CALL FLUSH(NULOUT)

!*          1.2   LOOP OVER AIREPs

CL_Previous_FLIGHT_ID        = '        '
CL_Current_FLIGHT_ID         = '        '
LL_new_flight                = .FALSE.
I_Current_position_date      = NMDI
I_Current_position_time      = NMDI
I_Previous_position_date     = NMDI
I_Previous_position_time     = NMDI
Z_Current_position_pressure  = RMDI
Z_Previous_position_pressure = RMDI

!*
LL_do_previous_time          = .false.
I_Previous_same_time_count   = 0
Initial_same_time_count      = 0
!*
Airep_LOOP: DO JOBS = 1, ILEN
  IOBS = JOBS

!*          1.2.0 Preset

  I_Current_position_Pointer      = IOBS
  CL_Current_FLIGHT_ID            = TRANSFER(ROBHDR(I_Current_position_Pointer,MDBSID),CL_Current_FLIGHT_ID)
  Z_Current_position_pressure     = RMDI
  I_Current_position_date         = ROBHDR(I_Current_position_Pointer,MDBDAT)
  I_Current_position_time         = ROBHDR(I_Current_position_Pointer,MDBETM)
  I_Current_position_YYYYMMDD     = I_Current_position_date
  I_Current_position_HHMMSS       = I_Current_position_time
  I_Current_position_HHMM         = I_Current_position_HHMMSS / 100
  I_Current_position_HH           = I_Current_position_HHMM   / 100
  I_Current_position_MM           = (I_Current_position_HHMM - I_Current_position_HH*100)
  I_Current_position_SS           = (I_Current_position_HHMMSS - I_Current_position_HHMM*100)
!*
  IERR                          = 0
  I_Current_position_CENTURY_day  = IYMD2CD(I_Current_position_YYYYMMDD,IERR)
  IF(IERR /= 0)     THEN
    WRITE(NULOUT,'(''0AIREP_FLIGHT_PHASE; ERROR: '',I10,'' IN IYMD2CD'')') IERR
    CALL ABOR1('AIREP_FLIGHT_PHASE')
  ENDIF
!*
  IVNM = ROBHDR(I_Current_position_Pointer,MDBVNM)
  if(IVNM == NVNUMB( 8)) THEN
    Z_Current_position_pressure = ROBHDR(I_Current_position_Pointer,MDBPPP)
  endif

!*          1.2.1 Calculate time and p difference

  I_Day_difference            = (I_Current_position_CENTURY_day-I_Previous_position_CENTURY_day)*NHOUPDAY*NMINPHOU*NSECPMIN
  I_Time_difference           = (I_Current_position_HH*NMINPHOU *NSECPMIN+I_Current_position_MM *NSECPMIN+I_Current_position_SS )-&
                               &(I_Previous_position_HH*NMINPHOU*NSECPMIN+I_Previous_position_MM*NSECPMIN+I_Previous_position_SS)
  I_Dt                        = I_Day_difference+I_Time_difference

!*          1.2.2 Check if the time is the same and copy teh dp/dt

  IF(CL_Current_FLIGHT_ID == CL_Previous_FLIGHT_ID) then
    if(I_Dt == 0) then
      LL_do_previous_time = .true.
    endif
  endif
   
!*          1.2.3 Check if new flight or take off

  IF(CL_Current_FLIGHT_ID == CL_Previous_FLIGHT_ID .or.&
    &I_Dt < Land_Take_off_time_limit*NSECPMIN           ) then
   
!*          1.2.4 Calculate time and p difference

    
    if(Z_Current_position_pressure  == RMDI .OR.&
   &   Z_Previous_position_pressure == RMDI      ) THEN
!     WRITE(NULOUT,'(''     Pressure Missing; Dp set to 0 '')')
!     CALL FLUSH(NULOUT)
      Z_Dp = 0.0_JPRB
    else
      Z_Dp = Z_Current_position_pressure - Z_Previous_position_pressure
    endif

!*          1.2.5 Calculate change of P over time

    if(I_Dt < 0) then
      WRITE(NULOUT,'(''     Time difference is < 0 and should not have been the case'')')
      CALL FLUSH(NULOUT)
      CALL ABOR1('AIREP_FLIGHT_PHASE')
    elseif(I_Dt == 0) then
      Z_DpODt = ROBHDR(I_Previous_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV)
      if(Ll_do_previous_time) then
        I_Previous_same_time_count = I_Previous_same_time_count + 1
      endif
      if(Ll_do_initial_time) then
        Initial_same_time_count = Initial_same_time_count + 1
      endif
    else
      if(Ll_do_previous_time .and. I_Previous_same_time_count > 1) then
        if(Z_Current_position_pressure  == RMDI .OR.&
   &       ROBHDR(I_Current_position_Pointer-I_Previous_same_time_count,MDBPPP) == RMDI      ) THEN
          Z_Dp = 0.0_JPRB
        else
          Z_Dp = Z_Current_position_pressure - ROBHDR(I_Current_position_Pointer-I_Previous_same_time_count,MDBPPP)
        endif
      endif
      Ll_do_previous_time        = .false.
      I_Previous_same_time_count = 1
      Ll_do_initial_time         = .false.
      Z_DpODt                    = Z_Dp/I_Dt
    endif

!*          1.2.6 Store it for the current POSITION

    ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV) = Z_DpODt
    if(.not.Ll_do_initial_time .and. Initial_same_time_count > 1) then
      do jredo =  I_Current_position_Pointer-Initial_same_time_count, I_Current_position_Pointer-1
        ROBHDR(jredo,MDB_FLIGHT_DP_O_DT_AT_CONV) = Z_DpODt
      enddo
      Initial_same_time_count  = 0
      Ll_do_initial_time       = .false.
    endif

!*          1.2.7 Store it for the previous position if it was the a new flight first POSITION

    if(LL_new_flight) THEN
      ROBHDR(I_Previous_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV) = Z_DpODt
      LL_new_flight = .FALSE.
    endif

!*          1.2.8 New flight

  else
    LL_new_flight              = .TRUE.  
    CL_Previous_FLIGHT_ID      = CL_Current_FLIGHT_ID
    I_Previous_same_time_count = 1
    LL_do_previous_time        = .true.
    Initial_same_time_count    = 1
    LL_do_initial_time         = .true.
    ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV)   =   Cruse_DpDt
    if(    ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_PHASE_AT_CONV) == Ascending_code) then
      ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV) = Ascend_dpdt
    elseif(ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_PHASE_AT_CONV) == Descending_code) then
      ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV) =  Descend_dpdt
    endif
  endif
    
!*          1.2.91Swap current as previous position parameterts

  I_Previous_position_Pointer     = I_Current_position_Pointer
  Z_Previous_position_pressure    = Z_Current_position_pressure
  I_Previous_position_date        = I_Current_position_date
  I_Previous_position_time        = I_Current_position_time
  I_Previous_position_YYYYMMDD    = I_Current_position_YYYYMMDD
  I_Previous_position_HHMMSS      = I_Current_position_HHMMSS
  I_Previous_position_HHMM        = I_Current_position_HHMM
  I_Previous_position_HH          = I_Current_position_HH
  I_Previous_position_MM          = I_Current_position_MM
  I_Previous_position_SS          = I_Current_position_SS
  I_Previous_position_CENTURY_day = I_Current_position_CENTURY_day
!*
ENDDO Airep_LOOP

!*       2.       SMOOTH OVER DpDt
!                 ----------------

if(L_SMOOTH_DpDt) then
  WRITE(NULOUT,'(''           AIREP_FLIGHT_PHASE; SMOOTH DpDt '')')
  CALL FLUSH(NULOUT)

!*          2.1   LOOP OVER AIREPs

  CL_Previous_FLIGHT_ID        = '        '
  CL_Current_FLIGHT_ID         = '        '
  I_Current_position_date      = NMDI
  I_Current_position_time      = NMDI
  I_no_of_flight_positions     = 0
!*
  Smooth_Airep_LOOP: DO JOBS = 1, ILEN
    IOBS = JOBS

!*          2.1.0 Preset

    I_Current_position_Pointer      = IOBS
    CL_Current_FLIGHT_ID            = TRANSFER(ROBHDR(I_Current_position_Pointer,MDBSID),CL_Current_FLIGHT_ID)
    I_Current_position_date         = ROBHDR(I_Current_position_Pointer,MDBDAT)
    I_Current_position_time         = ROBHDR(I_Current_position_Pointer,MDBETM)
    I_Current_position_YYYYMMDD     = I_Current_position_date
    I_Current_position_HHMMSS       = I_Current_position_time
    I_Current_position_HHMM         = I_Current_position_HHMMSS / 100
    I_Current_position_HH           = I_Current_position_HHMM   / 100
    I_Current_position_MM           = (I_Current_position_HHMM - I_Current_position_HH*100)
    I_Current_position_SS           = (I_Current_position_HHMMSS - I_Current_position_HHMM*100)
!*
    IERR                          = 0
    I_Current_position_CENTURY_day  = IYMD2CD(I_Current_position_YYYYMMDD,IERR)
    IF(IERR /= 0)     THEN
      WRITE(NULOUT,'(''0AIREP_FLIGHT_PHASE; ERROR: '',I10,'' IN IYMD2CD'')') IERR
      CALL ABOR1('AIREP_FLIGHT_PHASE')
    ENDIF
 
    I_Day_difference  = (I_Current_position_CENTURY_day-I_Previous_position_CENTURY_day) &
                        &     *NHOUPDAY*NMINPHOU*NSECPMIN
    I_Time_difference = (I_Current_position_HH*NMINPHOU *NSECPMIN+I_Current_position_MM &
                        &     *NSECPMIN+I_Current_position_SS ) -  &
                        &(I_Previous_position_HH*NMINPHOU*NSECPMIN+I_Previous_position_MM*&
                        &     NSECPMIN+I_Previous_position_SS)
    I_Dt              = I_Day_difference+I_Time_difference
 
!*          2.1.1 Same flight; increase the counter

    IF(CL_Current_FLIGHT_ID == CL_Previous_FLIGHT_ID .or.&
      &I_Dt < Land_Take_off_time_limit*NSECPMIN           ) then
        I_no_of_flight_positions = I_no_of_flight_positions + 1

!*          2.1.2 New flight; finish off the previous one

    else
      if(I_no_of_flight_positions > 1) then
        Pass_Loop: do jpass = 1 , no_passes
          Smooth_Loop: do jsmooth = &
              & I_Current_position_Pointer-I_no_of_flight_positions,(I_Current_position_Pointer-1)-1
            ROBHDR(jsmooth,MDB_FLIGHT_DP_O_DT_AT_CONV) = &
              & (ROBHDR(jsmooth,MDB_FLIGHT_DP_O_DT_AT_CONV)+&
              & ROBHDR(jsmooth+1,MDB_FLIGHT_DP_O_DT_AT_CONV))/2.0_JPRB
          enddo Smooth_Loop
          ROBHDR(I_Current_position_Pointer-1,MDB_FLIGHT_DP_O_DT_AT_CONV) = &
              & ROBHDR(I_Current_position_Pointer-1-1,MDB_FLIGHT_DP_O_DT_AT_CONV)
        ENDDO Pass_Loop
      ENDIF
!*
      CL_Previous_FLIGHT_ID    = CL_Current_FLIGHT_ID
      I_no_of_flight_positions = 1
    endif

!*          2.1.3 New obs

    I_Previous_position_YYYYMMDD    = I_Current_position_YYYYMMDD
    I_Previous_position_HHMMSS      = I_Current_position_HHMMSS
    I_Previous_position_HHMM        = I_Current_position_HHMM
    I_Previous_position_HH          = I_Current_position_HH
    I_Previous_position_MM          = I_Current_position_MM
    I_Previous_position_SS          = I_Current_position_SS
    I_Previous_position_CENTURY_day = I_Current_position_CENTURY_day
!*
  ENDDO Smooth_Airep_LOOP
endif

!*       3.       FINAL pass over Dp/Dt
!                 ---------------------

Final_Pass_over_DpDt_LOOP: DO JOBS = 1, ILEN
  I_Current_position_Pointer = JOBS

!*          3.1.0 Preset

  IF(ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV) == RMDI ) THEN 
    WRITE(NULOUT,'(''0AIREP_FLIGHT_PHASE; Dp/DT missing'')')
    CL_Current_FLIGHT_ID            = TRANSFER(ROBHDR(I_Current_position_Pointer,MDBSID),CL_Current_FLIGHT_ID)
    I_Current_position_date         = ROBHDR(I_Current_position_Pointer,MDBDAT)
    I_Current_position_time         = ROBHDR(I_Current_position_Pointer,MDBETM)
    WRITE(NULOUT,'('' Flight ID: '',A)')   CL_Current_FLIGHT_ID
    WRITE(NULOUT,'('' Date     : '',I10)') I_Current_position_date
    WRITE(NULOUT,'('' Time     : '',I10)') I_Current_position_time
    CALL ABOR1('AIREP_FLIGHT_PHASE')
  endif

!*          3.1.1 Remove small values

  Z_AbsDpDt = ABS(ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV))

  if(Z_AbsDpDt < 1.0_JPRB) THEN
    ROBHDR(I_Current_position_Pointer,MDB_FLIGHT_DP_O_DT_AT_CONV) = 0.0_JPRB 
  ENDIF
!*
ENDDO Final_Pass_over_DpDt_LOOP

!*       4.       Put DB away
!                 -----------

CALL PUTDB('AIREP_FLIGHT_STAGE',0,IRET,INFO,0,ZINFO,0)

!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------

WRITE(NULOUT,'('' *** Exit AIREP_FLIGHT_PHASE '')')
CALL FLUSH(NULOUT)
IF (LHOOK) CALL DR_HOOK('AIREP_FLIGHT_PHASE',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE AIREP_FLIGHT_PHASE
