SUBROUTINE THIN_RED_PRESORT(KLEN,CD_MODE,PKEY,KCOL,&
                           &KP,KDT,KTM,KLT,KLN,KAUX,KRN)

!**** SUBROUTINE THIN_RED_PRESORT - PRESORT OBS FOR THINNING/REDUNDANCY

!          DRASKO VASILJEVIC ECMWF          16/12/2002

!*    PURPOSE
!     -------

!        PRESORT OBS FOR THINNING/REDUNDANCY

!**   INTERFACE
!     ---------

!     ***CALL*THIN_RED_PRESORT(KLEN,CD_MODE,PKEY,KCOL,
!                              KP,KDT,KTM,KLT,KLN,KAUX,KRN)
!     WHERE KLEN       = Length of observation array
!           CD_MODE    = Modus operandii
!           PKEY       = OBS ARRAY
!           KCOL       = 2nd dimension of PKEY
!           KP         = PKEY POSITION TO STORE OBS POINTER
!           KDT        = PKEY POSITION TO STORE OBS DATE
!           KTM        = PKEY POSITION TO STORE OBS TIME
!           KLT        = PKEY POSITION TO STORE OBS LAT
!           KLN        = PKEY POSITION TO STORE OBS LON
!           KAUX       = PKEY POSITION TO STORE OBS AUX PARAMETER
!           KRN        = PKEY POSITION TO STORE OBS RANDOM NO.

!        THIN_RED_PRESORT IS CALLED BY

!*    METHOD
!     ------

!        OBS ARE SORTED BY DATE, TIME, LAT, LON (AND ELSE).

!*    EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!     2003/04/23 M.Fisher : Use RANDOM_NUMBERS
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC ,NCMDPABP ,NCMDPAOC ,&
            &         NCMDREBP ,NCMDREOC ,NCMDBLBP ,NCMDBLOC
USE YOMDB
USE YOMOBS
USE YOMVNMB  , ONLY : NVNUMB
USE ECSORT   , ONLY : KEYSORT
USE RANDOM_NUMBERS

IMPLICIT NONE

!     DUMMY VARIABLES
INTEGER_M, INTENT(IN)   :: KLEN,KCOL,KP,KDT,KTM,KLT,KLN,KAUX,KRN
CHARACTER*(*), INTENT(IN) :: CD_MODE

!     LOCAL VARIABLES
REAL_B                 :: PKEY  (KLEN,KAUX)
REAL_B   , ALLOCATABLE :: ZRAND0(:,:)
REAL_B   , ALLOCATABLE :: ZRAND (:)
INTEGER_M, ALLOCATABLE :: IRAND (:)

INTEGER_M :: MKEY(KCOL-2)

LOGICAL :: LLACT, LLPAS, LLREJ, LLBLA
LOGICAL :: LL_SATOB, LL_MOVPL

INTEGER_M :: JPR, IMULTIP, &
            &IOBS, IKEY, &
            &ILEN, ICOUNT,  &
            &IRET, IVNM, IPASS, JLEV
INTEGER_M :: JOBS
REAL_B    :: ZMULTIP, ZOBPPP

#include "fcobs.h"

#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------

!        0.       INITIALIZE
!                 ----------
!*
!           0.1   LOCAL VARIABLES

ILEN    = KLEN
MKEY(1) = KDT
MKEY(2) = KTM
MKEY(3) = KLT
MKEY(4) = KLN
MKEY(5) = KAUX


!     ------------------------------------------------------------------

!        1.       GET RANDOM NUMBERS

ALLOCATE(ZRAND0 (ILEN,2))
ALLOCATE(ZRAND  (ILEN  ))
ALLOCATE(IRAND  (ILEN  ))
ZMULTIP = 1000000._JPRB
IMULTIP = NINT(_ONE_+ILEN/ZMULTIP)
ZMULTIP = IMULTIP*ZMULTIP
CALL SETRAN(0)
CALL UNIFORM_DISTRIBUTION (ZRAND)
IRAND(:) = INT((_ONE_ - ZRAND(:))*ZMULTIP)
DO JOBS = 1 , ILEN
  ZRAND0(JOBS,1) = JOBS
  ZRAND0(JOBS,2) = IRAND(JOBS)
ENDDO

IKEY=2
CALL KEYSORT(IRET,ZRAND0,ILEN,key=IKEY)

DO JOBS = 1 , ILEN
  IRAND(JOBS) = ZRAND0(JOBS,2)
ENDDO


!     ------------------------------------------------------------------

!        2.       SORT OBS PER DATE, TIME, LAT AND LON

LL_SATOB = (CD_MODE == 'SATOB'.OR.CD_MODE == 'SATAM')
LL_MOVPL = (CD_MODE == 'MOVPL')

PKEY(:,:) = _ZERO_
OBS_LOOP: DO JOBS = 1, ILEN
  PKEY(JOBS,KP ) = JOBS
  PKEY(JOBS,KDT) = MOBHDR(JOBS,MDBDAT)
  PKEY(JOBS,KTM) = MOBHDR(JOBS,MDBETM)
  PKEY(JOBS,KLT) = ROBHDR(JOBS,MDBLAT)*RDEGREES
  PKEY(JOBS,KLN) = ROBHDR(JOBS,MDBLON)*RDEGREES

!        2.1      IF SATOB/SATAM USE COMPUTATIONAL METHOD

  IF(LL_SATOB) THEN
    PKEY(JOBS,KAUX) = ROBHDR(JOBS,MDBSBCMM)

!        2.2      IF MOVPL (AIREPS) USE PRESSURE

  ELSE IF(LL_MOVPL) THEN
    ZOBPPP = RMDI
    CALL P_4_SORT(JOBS,ZOBPPP)
    PKEY(JOBS,KAUX) = ZOBPPP

!        2.3      OTHERWISE SET TO MISSING

  ELSE
    PKEY(JOBS,KAUX) = RMDI
  ENDIF
ENDDO OBS_LOOP

CALL KEYSORT(IRET,PKEY,ILEN,multikey=MKEY)
  

DO JOBS = 1, ILEN
  PKEY(JOBS,KRN) = IRAND(JOBS)
ENDDO

!     ------------------------------------------------------------------

!        3.       RELEASE WORK SPACE
!                 ------------------
DEALLOCATE(ZRAND)
DEALLOCATE(ZRAND0)
DEALLOCATE(IRAND)

!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------
RETURN
END SUBROUTINE THIN_RED_PRESORT
