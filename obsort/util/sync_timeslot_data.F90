SUBROUTINE sync_timeslot_data(log_io, ddr_1)


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARCONST , ONLY : MAXTIME_SLOTS
USE YOMSTDIN , ONLY : NULOUT   ,INCREMENTAL_RUN,CANARI_RUN,&
            &NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,&
            &TIME_DELTA_4DVAR,BACKWARD_TIME,FORWARD_TIME,&
            &SYNC_TIMESLOTS
USE YOMPER   , ONLY : PER_TSLOT_OBSTYPE_LOCAL,TIME_SLOT_YYYYMMDD,&
            &TIME_SLOT_HHMMSS,TIME_SLOT_DATALEN,TIME_SLOT_NOBS,&
            &TIME_SLOT_WEIGHT,TIME_SLOT_PART_CORNERS
USE YOMPARALLEL, ONLY : MYPROC
USE PARCMA   , ONLY : JPMXOTP
USE YOMCMDDR , ONLY : NCD1OT   ,NCD1OD   ,NCD1NPU  ,NCD1TVA  ,&
            &NTSL_STEPSIZE,NCD1TSL_WORDS,NCD1TSL_INIT_DATE,&
            &NCD1TSL_INIT_TIME,NCD1TSL_BACKWARD_TIME,&
            &NCD1TSL_FORWARD_TIME,NCD1TSL_TIME_DELTA,&
            &NCD1TSL_NUMSLOTS,NCD1TSL_TIMESLOT_NO,NCD1TSL_END_DATE,&
            &NCD1TSL_END_TIME,NCD1TSL_DATALEN,NCD1TSL_NOBS,&
            &NCD1TSL_WEIGHT,NCD1TSL_NWLAT,NCD1TSL_NWLON,&
            &NCD1TSL_SELAT,NCD1TSL_SELON,NCD1TSL_OBSTYPE1,&
            &NCD1TSL_OBSTYPE2,NCD1TSL_OBSTYPE3,NCD1TSL_OBSTYPE4,&
            &NCD1TSL_OBSTYPE5,NCD1TSL_OBSTYPE6,NCD1TSL_OBSTYPE7,&
            &NCD1TSL_OBSTYPE8,NCD1TSL_OBSTYPE9,NCD1TSL_OBSTYPE10
USE YOMNUMC  , ONLY : NMDI
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
REAL(KIND=JPRB),    intent(in) :: ddr_1(:)

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "gen_timeslot_data.h"
#include "ref_time.h"
#include "init_common.h"
END INTERFACE

INTERFACE SETPARAM_OBSORT
#include "bool_setparam_obsort.h"
#include "int_setparam_obsort.h"
#include "intarr_setparam_obsort.h"
END INTERFACE

REAL(KIND=JPRB) :: local_DDR(size(ddr_1))
INTEGER(KIND=JPIM), parameter :: p_ddr1 = 0
INTEGER(KIND=JPIM) :: ntime_slots, iret, j, tslot
INTEGER(KIND=JPIM) :: start_date, start_time, time_delta
INTEGER(KIND=JPIM) :: bck_time, fwd_time, analysis_type
INTEGER(KIND=JPIM) :: init_ref_time, nan_ref_time, finish_ref_time
INTEGER(KIND=JPIM) :: NANDAT, NANTIM
INTEGER(KIND=JPIM) :: yyyymmdd(MAXTIME_SLOTS)
INTEGER(KIND=JPIM) :: hhmmss(MAXTIME_SLOTS)

INTEGER(KIND=JPIM), parameter :: max_obstype    = JPMXOTP
INTEGER(KIND=JPIM) :: ICD1TSL_TIMESLOT_NO(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_END_DATE(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_END_TIME(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_DATALEN(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_NOBS(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_WEIGHT(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_NWLAT(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_NWLON(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_SELAT(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_SELON(NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: ICD1TSL_OBSTYPE(max_obstype, NUM_TIME_SLOTS)
INTEGER(KIND=JPIM) :: STEPSIZE

if (.not. SYNC_TIMESLOTS) return

if (myproc == 1) write(NULOUT,*)'=== SYNC_TIMESLOT_DATA ==='

!-----------------------------------------------------------------------
!**   Let's assume this stage that the processor#1 has proper values
!     of the TIME_SLOT_YYYYMMDD & TIME_SLOT_HHMMSS.

local_DDR(:) = 0
if (myproc == 1) local_DDR(:) = ddr_1(:)

CALL MPL_ALLREDUCE(local_DDR, 'SUM', LDREPROD=.FALSE.)

!--   Resolve Incremental and Canari run flags
CALL setparam_obsort(log_io, 'INCREMENTAL_RUN',local_DDR(NCD1NPU) > 0, iret)

analysis_type = local_DDR(NCD1TVA)
CALL setparam_obsort(log_io, 'CANARI_RUN',ANALYSIS_TYPE == 1, iret)

ntime_slots = local_DDR(p_ddr1 + NCD1TSL_NUMSLOTS)

if (ntime_slots == 0.or. ntime_slots == NMDI) then
  write(log_io,*)'*** Warning: Timeslot info not present'
  local_DDR(:) = 0
  CALL init_common(log_io, 'TIMESLOT_PHASE#2')
  CALL gen_timeslot_data(log_io)
  return
else if (ntime_slots < 0.or.ntime_slots > MAXTIME_SLOTS) then
  write(log_io,*)'*** Error: Invalid no. of timeslots =',ntime_slots
  CALL endrun
endif

STEPSIZE    = local_DDR(p_ddr1 + NCD1TSL_WORDS)
if (STEPSIZE == NMDI) STEPSIZE = NTSL_STEPSIZE
start_date  = local_DDR(p_ddr1 + NCD1TSL_INIT_DATE)
start_time  = local_DDR(p_ddr1 + NCD1TSL_INIT_TIME)
bck_time    = local_DDR(p_ddr1 + NCD1TSL_BACKWARD_TIME)
fwd_time    = local_DDR(p_ddr1 + NCD1TSL_FORWARD_TIME)
time_delta  = local_DDR(p_ddr1 + NCD1TSL_TIME_DELTA)


!--   Supply parameters for OBSORT through the standard interface

CALL setparam_obsort(log_io,'TIME_INIT_YYYYMMDD',start_date,iret)
CALL setparam_obsort(log_io,'TIME_INIT_HHMMSS',start_time,iret)
CALL setparam_obsort(log_io,'NUM_TIME_SLOTS',ntime_slots,iret)

if (bck_time == NMDI .or. fwd_time == NMDI) then

  CALL ref_time(TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS,init_ref_time)

  NANDAT = local_DDR(p_ddr1 + NCD1OD)
  NANTIM = local_DDR(p_ddr1 + NCD1OT)

  CALL ref_time(NANDAT,NANTIM,nan_ref_time)

  bck_time = init_ref_time - nan_ref_time

  CALL ref_time(&
   &TIME_SLOT_YYYYMMDD(NUM_TIME_SLOTS), &
   &TIME_SLOT_HHMMSS(NUM_TIME_SLOTS),&
   &finish_ref_time)

  fwd_time = finish_ref_time - nan_ref_time

endif


CALL setparam_obsort(log_io,'BACKWARD_TIME',bck_time,iret)
CALL setparam_obsort(log_io,'FORWARD_TIME',fwd_time,iret)
CALL setparam_obsort(log_io,'TIME_DELTA_4DVAR',time_delta,iret)

CALL init_common(log_io, 'TIMESLOT_PHASE#2')

#include "update_code.h"

do tslot=1,NUM_TIME_SLOTS
  yyyymmdd(tslot) =local_DDR(p_ddr1 + ICD1TSL_END_DATE(tslot))
  hhmmss(tslot) =local_DDR(p_ddr1 + ICD1TSL_END_TIME(tslot))
  TIME_SLOT_WEIGHT(tslot)  = NMDI
  TIME_SLOT_PART_CORNERS(:,tslot) = NMDI
  PER_TSLOT_OBSTYPE_LOCAL(:,tslot) = NMDI
enddo

CALL setparam_obsort(log_io, 'TIME_SLOT_YYYYMMDD',&
     &yyyymmdd, NUM_TIME_SLOTS, &
     &iret)

CALL setparam_obsort(log_io, 'TIME_SLOT_HHMMSS',hhmmss, NUM_TIME_SLOTS, iret)

END SUBROUTINE sync_timeslot_data
