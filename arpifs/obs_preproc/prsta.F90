SUBROUTINE PRSTA(KSLOT,LDLAST,KLEN)

!**** *PRSTA*  -  Collect and print ifs observation screening statistics

!     Purpose.
!     --------
!           Collect and print ifs observation screening statistics.

!**   Interface.
!     ----------
!        *CALL* *PRSTA

!        Explicit arguments : None
!        --------------------

!        Implicit arguments : None
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        GERSTA - GET REPORT STATUS
!        GEREVE - GET REPORT EVENTS
!        GEDSTA - GET DATUM STATUS
!        GEDEVE - GET DATUM EVENTS

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Heikki Jarvinen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-15
!        Modified : 
!        Elias Holm 20001009 : Use maximum variable number NVNUMAX for
!                              dimensioning NDOBVA, NDEPEX, and NDEPNE
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,NSETOT
USE YOMANCS  , ONLY : RMDI     ,RDEGREES
USE YOMSCREE , ONLY : ND1DQS   ,NRDBRR   ,NRDBRD   ,&
            &         NREVTOT  ,NDEVTOT  ,NDOBVA   ,NDEPEX   ,&
            &         NDEPNE   ,NA1DQS   ,CA1DQS
USE YOMNMEV  , ONLY : NOREV1   ,NODEV1
USE YOMCHEV  , ONLY : CR1EVENT ,CH1EVENT
USE YOMMP    , ONLY : MYPROC
USE YOMDB    , ONLY : MLNKH2B  ,ROBHDR   ,MOBODY   ,MOBHDR   ,ROBODY   ,&
            &         MDBRST   ,MDBREV1  ,MDBVNM   ,MDBOMF   ,&
            &         MDBDSTA  ,MDBDEV1  ,MDBLAT   ,MDBLON   ,MDBOTP
USE YOMSCC   , ONLY : LSCDPR
USE YOMVNMB  , ONLY : NVNUMAX
USE YOMTVRAD , ONLY : NSATGRP

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KSLOT, KLEN

!     DUMMY LOGICAL SCALARS
LOGICAL LDLAST

INTEGER_M :: ILIST(32),IRSTA(4),IDSTA(4)
INTEGER_M :: IRFL(5),IDFL(2),ITOT(5),ISUM(10),I1DSUM
INTEGER_M,DIMENSION(:), ALLOCATABLE :: IGLO(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMVNM, ICOUNT, IDIM,&
             &IEVENT, ILEV, IOBTYP, IPOI, &
             &J, J1, J2, JA, JNLV, JO, JOBS, JS, &
             &JSET, JSTA, JV, ILEN, IPREVSL

!     LOCAL REAL SCALARS
REAL_B :: ZCMOMF

#include "fcobs.h"

INTERFACE GLOBAL
#include "int_global.h"
#include "real_global.h"
END INTERFACE
!*
!     ------------------------------------------------------------------

!*       1.      INITIALIZE
!                ----------

!*          1.1  INITIALIZE THE LOCAL ARRAYS

IRFL(:) = 0
IDFL(:) = 0
ITOT(:) = 0
ISUM(:) = 0
ILIST(:) = 0
IRSTA(:) = 0
IDSTA(:) = 0

!*          1.2  INITIALIZE THE GLOBAL ARRAYS

NRDBRR (:,:) = 0
NREVTOT(:,:) = 0
NRDBRD (:,:) = 0
NDEVTOT(:,:) = 0
NDOBVA (:,:) = 0
NDEPNE (:,:) = 0
NDEPEX (:,:) = 0
!*
!     ------------------------------------------------------------------

!*       2.       COLLECT THE SCREENING INFORMATION
!                 ---------------------------------

ILEN = KLEN
!*          2.0   LOOP OVER THE SETS

IPREVSL = 0
!SET_LOOP: DO JSET = 1, NSETOT

!*          2.1   OBSERVATION TYPE

! IOBTYP = MOD(MTYPOB(JSET),100)

!*          2.2   LOOP OVER THE OBSERVATIONS

  OBS_LOOP: DO JOBS = 1, ILEN

    IOBTYP = MOBHDR(JOBS,MDBOTP)

!*          2.4   GET REPORT STATUS

    CALL NGERSTA(MOBHDR(JOBS,MDBRST),ICOUNT,IRSTA)

!*          2.5   COUNT FOR ACTIVE/PASSIVE/REJECTED/BLACKLISTED

    IF(IRSTA(1) == 1) NRDBRR(IOBTYP,1) = NRDBRR(IOBTYP,1) + 1
    IF(IRSTA(2) == 1) NRDBRR(IOBTYP,2) = NRDBRR(IOBTYP,2) + 1
    IF(IRSTA(3) == 1) NRDBRR(IOBTYP,3) = NRDBRR(IOBTYP,3) + 1
    IF(IRSTA(4) == 1) NRDBRR(IOBTYP,4) = NRDBRR(IOBTYP,4) + 1

!*          2.6   COUNT FOR THE REPORTS

    NRDBRR(IOBTYP,5) = NRDBRR(IOBTYP,5) + 1

!*          2.7   GET REPORT EVENTS

    CALL NGEREVE(JOBS,IEVENT,ILIST)

!*          2.8   COLLECT REPORT EVENTS OF DIFFERENT OBS.TYPES

    IF(IEVENT /= 0) THEN
      DO JO = 1, NOREV1
        IF(ILIST(JO) == 1) THEN
          NREVTOT(IOBTYP,JO) = NREVTOT(IOBTYP,JO)+1
        ENDIF
      ENDDO
    ENDIF
!*
!     ------------------------------------------------------------------

!*       3.       LOOP OVER THE REPORT, DATUM BY DATUM
!                 ------------------------------------

    REP_LOOP: DO JNLV = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
      ILEV = JNLV

!*          3.1   GET DATUM STATUS

      CALL NGEDSTA(MOBODY(JNLV,MDBDSTA),ICOUNT,IDSTA)

!*          3.2   COUNT FOR ACTIVE/PASSIVE/REJECTED/BLACKLISTED

      IF(IDSTA(1) == 1) NRDBRD(IOBTYP,1) = NRDBRD(IOBTYP,1) + 1
      IF(IDSTA(2) == 1) NRDBRD(IOBTYP,2) = NRDBRD(IOBTYP,2) + 1
      IF(IDSTA(3) == 1) NRDBRD(IOBTYP,3) = NRDBRD(IOBTYP,3) + 1
      IF(IDSTA(4) == 1) NRDBRD(IOBTYP,4) = NRDBRD(IOBTYP,4) + 1

!*          3.3   COUNT FOR THE DATA IN OBSERVATION TYPES

      NRDBRD(IOBTYP,5) = NRDBRD(IOBTYP,5) + 1

!*          3.4   COUNT FOR DATA IN OBSERVATION TYPES/VARIABLES

      ICMVNM = MOBODY(ILEV,MDBVNM)
        
      NDOBVA(IOBTYP,ICMVNM) = NDOBVA(IOBTYP,ICMVNM) + 1

!*             3.4.1   FIRST GUESS DEPARTURE EXIST/NONEXIST

      ZCMOMF = ROBODY(ILEV,MDBOMF)
      IF(ZCMOMF == RMDI) THEN
        NDEPNE(IOBTYP,ICMVNM) = NDEPNE(IOBTYP,ICMVNM) + 1
      ELSE
        NDEPEX(IOBTYP,ICMVNM) = NDEPEX(IOBTYP,ICMVNM) + 1
      ENDIF

!*          3.5   GET DATUM EVENTS

      CALL NGEDEVE(ILEV,IEVENT,ILIST)

!*          3.6   COUNT FOR DATUM EVENTS IN DIFFERENT OBS.TYPES

      IF(IEVENT /= 0) THEN
        DO JO = 1, NODEV1
          IF(ILIST(JO) == 1) THEN
            NDEVTOT(IOBTYP,JO) = NDEVTOT(IOBTYP,JO)+1
          ENDIF
        ENDDO
      ENDIF
!*
!     ------------------------------------------------------------------

!*       4.        CLOSE THE LOOP OVER ...
!                  -----------------------
!*
!           4.1    ... THE REPORT

    ENDDO REP_LOOP
!*
!           4.2    ... THE OBSERVATION

  ENDDO OBS_LOOP
!*
!           4.3    ... THE SET

! IPREVSL = IPREVSL + MLNSET(JSET)
!ENDDO SET_LOOP
!*
!     ------------------------------------------------------------------

!*       5.        PRINT OUT THE COLLECTED INFORMATION
!                  -----------------------------------

!*          5.1   MAKE A JOINT ARRAY FOR COMMUNICATION



  IDIM = SIZE(NRDBRR)  + SIZE(NRDBRD) + SIZE(NREVTOT)&
   &+ SIZE(NDEVTOT) + SIZE(NDOBVA) + SIZE(NDEPEX)&
   &+ SIZE(NDEPNE)

  IF(ALLOCATED (IGLO)) DEALLOCATE (IGLO)
  ALLOCATE (IGLO(IDIM))
  IF(LSCDPR) THEN
    WRITE(NULOUT,9990) 'IGLO   ',SIZE(IGLO   ),SHAPE(IGLO   )
  ENDIF
  9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

  IPOI = 0
  IGLO(:) = 0
  DO J1 = 1, SIZE(NRDBRR,DIM=1)
    DO J2 = 1, SIZE(NRDBRR,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NRDBRR(J1,J2)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NRDBRD,DIM=1)
    DO J2 = 1, SIZE(NRDBRD,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NRDBRD(J1,J2)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NREVTOT,DIM=1)
    DO J2 = 1, SIZE(NREVTOT,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NREVTOT(J1,J2)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDEVTOT,DIM=1)
    DO J2 = 1, SIZE(NDEVTOT,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NDEVTOT(J1,J2)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDOBVA,DIM=1)
    DO J2 = 1, SIZE(NDOBVA,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NDOBVA(J1,J2)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDEPEX,DIM=1)
    DO J2 = 1, SIZE(NDEPEX,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NDEPEX(J1,J2)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDEPNE,DIM=1)
    DO J2 = 1, SIZE(NDEPNE,DIM=2)
      IPOI = IPOI + 1
      IGLO(IPOI) = NDEPNE(J1,J2)
    ENDDO
  ENDDO

!*          5.2   TAKE A GLOBAL SUM OF ARRAY ELEMENTS

  CALL GLOBAL('SUM',NULOUT,IGLO,SIZE(IGLO),-1)

!*          5.3   GO BACK TO INDIVIDUAL ARRAYS FROM THE JOINT

  IPOI = 0
  DO J1 = 1, SIZE(NRDBRR,DIM=1)
    DO J2 = 1, SIZE(NRDBRR,DIM=2)
      IPOI = IPOI + 1
      NRDBRR(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NRDBRD,DIM=1)
    DO J2 = 1, SIZE(NRDBRD,DIM=2)
      IPOI = IPOI + 1
      NRDBRD(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NREVTOT,DIM=1)
    DO J2 = 1, SIZE(NREVTOT,DIM=2)
      IPOI = IPOI + 1
      NREVTOT(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDEVTOT,DIM=1)
    DO J2 = 1, SIZE(NDEVTOT,DIM=2)
      IPOI = IPOI + 1
      NDEVTOT(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDOBVA,DIM=1)
    DO J2 = 1, SIZE(NDOBVA,DIM=2)
      IPOI = IPOI + 1
      NDOBVA(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDEPEX,DIM=1)
    DO J2 = 1, SIZE(NDEPEX,DIM=2)
      IPOI = IPOI + 1
      NDEPEX(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO
  DO J1 = 1, SIZE(NDEPNE,DIM=1)
    DO J2 = 1, SIZE(NDEPNE,DIM=2)
      IPOI = IPOI + 1
      NDEPNE(J1,J2) = IGLO(IPOI)
    ENDDO
  ENDDO

!*          5.4   SUM GLOBALLY THE 1D-VAR FLAG STATISTICS

  IF(LDLAST) THEN

    IF(ALLOCATED (IGLO)) DEALLOCATE (IGLO)
    ALLOCATE (IGLO(ND1DQS*NSATGRP))
    IF(LSCDPR) THEN
      WRITE(NULOUT,9990) 'IGLO   ',SIZE(IGLO   ),SHAPE(IGLO   )
    ENDIF

    IPOI = 0
    IGLO(:) = 0
    DO J1 = 1, NSATGRP
      DO J2 = 1, ND1DQS
        IPOI = IPOI + 1
        IGLO(IPOI) = NA1DQS(J1,J2)
      ENDDO
    ENDDO

    CALL GLOBAL('SUM',NULOUT,IGLO,SIZE(IGLO),-1)

    IPOI = 0
    DO J1 = 1, NSATGRP
      DO J2 = 1, ND1DQS
        IPOI = IPOI + 1
        NA1DQS(J1,J2) = IGLO(IPOI)
      ENDDO
    ENDDO

  ENDIF



!*          5.5    PRINT REPORT STATISTICS

IF(MYPROC /= 1) GOTO 6
DO JO = 1,5
  ITOT(JO) = 0
ENDDO
IF(LDLAST) THEN
  WRITE(NULOUT,FMT='('' '')')
  WRITE(NULOUT,FMT='('' *** SCREENING STATISTICS '')')
  WRITE(NULOUT,FMT='(''     -------------------- '')')
  WRITE(NULOUT,FMT='('' '')')
  WRITE(NULOUT,FMT='('' *** FOR WHOLE OBSERVATION ARRAY '',I2)')
ELSE
  WRITE(NULOUT,FMT='('' '')')
  WRITE(NULOUT,FMT='('' *** SCREENING STATISTICS FOR'',&
   &'' TIMESLOT '',I2)') KSLOT
ENDIF
WRITE(NULOUT,FMT='('' '')')
WRITE(NULOUT,FMT='('' STATUS SUMMARY OF REPORTS: '')')
WRITE(NULOUT,FMT='('' '')')
WRITE(NULOUT,FMT='(''  OB.TYP  REPORTS   ACTIVE '',&
                   &'' PASSIVE  REJECTED  BLACKLISTED'')')
DO JO =  1,10
  WRITE(NULOUT,FMT='(5X,I3,1X,I8,1X,I8,1X,I8,1X,I9,1X,I12)')&
   &JO,NRDBRR(JO,5),(NRDBRR(JO,JS),JS=1,4)
  DO J =  1,5
    ITOT(J) = ITOT(J) + NRDBRR(JO,J)
  ENDDO
ENDDO
WRITE(NULOUT,FMT='(''     --------------------------------'',&
                                   &''---------------------'')')
WRITE(NULOUT,FMT='(''     TOT '',I8,1X,I8,1X,I8,1X,I9,1X,I12)')&
                      &ITOT(5),(ITOT(J),J=1,4)
WRITE(NULOUT,FMT='('' '')')

!*          5.6    PRINT DATUM STATISTICS

DO JO = 1,5
  ITOT(JO) = 0
ENDDO
WRITE(NULOUT,FMT='('' STATUS SUMMARY OF DATA: '')')
WRITE(NULOUT,FMT='('' '')')
WRITE(NULOUT,FMT='(''  OB.TYP     DATA   ACTIVE '',&
                   &'' PASSIVE  REJECTED  BLACKLISTED'')')
DO JO =  1,10
  WRITE(NULOUT,FMT='(5X,I3,1X,I8,1X,I8,1X,I8,1X,I9,1X,I12)')&
   &JO,NRDBRD(JO,5),(NRDBRD(JO,JS),JS=1,4)
  DO JA =  1,5
    ITOT(JA) = ITOT(JA) + NRDBRD(JO,JA)
  ENDDO
ENDDO
WRITE(NULOUT,FMT='(''     --------------------------------'',&
                                   &''---------------------'')')
WRITE(NULOUT,FMT='(''     TOT '',I8,1X,I8,1X,I8,1X,I9,1X,I12)')&
                      &ITOT(5),(ITOT(JS),JS=1,4)
WRITE(NULOUT,FMT='('' '')')

!IF(.NOT.LDLAST) GOTO 6

!*          5.7   PRINT REPORT EVENTS

WRITE(NULOUT,FMT='('' EVENT SUMMARY OF REPORTS: '')')
WRITE(NULOUT,FMT='('' '')')
WRITE(NULOUT,FMT='(''   OB.TYP.    1       2       3       4'',&
         &''       5       6       7       8       9      10'')')
WRITE(NULOUT,FMT='('' EVENT '')')
DO JO =  1, NOREV1
  WRITE(NULOUT,FMT='(4X,I2,2X,10(I7,1X))')JO,(NREVTOT(JV,JO),JV=1,10)
ENDDO
WRITE(NULOUT,FMT=*)
DO JO =  1, NOREV1
  WRITE(NULOUT,FMT='(4X,A)') CR1EVENT(JO)
ENDDO
WRITE(NULOUT,FMT=*)

!*          5.8   PRINT DATUM EVENTS

WRITE(NULOUT,FMT='('' EVENT SUMMARY OF DATA: '')')
WRITE(NULOUT,FMT='('' '')')
WRITE(NULOUT,FMT='(''   OB.TYP.    1       2       3       4'',&
         &''       5       6       7       8       9      10'')')
WRITE(NULOUT,FMT='('' EVENT '')')
DO JO =  1, NODEV1
  WRITE(NULOUT,FMT='(4X,I2,2X,10(I7,1X))')JO,(NDEVTOT(JV,JO),JV=1,10)
ENDDO
WRITE(NULOUT,FMT=*)
DO JO =  1, NODEV1
  WRITE(NULOUT,FMT='(4X,A)') CH1EVENT(JO)
ENDDO
WRITE(NULOUT,FMT=*)

IF(.NOT.LDLAST) GOTO 6
!*          5.9   PRINT NUMBER OF VARIABLES IN DIFFERENT OBS.TYPES

ISUM(:) = 0
WRITE(NULOUT,FMT='('' NUMBER OF VARIABLES IN DIFFERENT'',&
                   &'' OBSERVATION TYPES: '')')
WRITE(NULOUT,FMT='(''   OB.TYP.    1       2       3       4'',&
         &''       5       6       7       8       9      10'')')
WRITE(NULOUT,FMT='('' VARIAB '')')
DO JO =  1, NVNUMAX
  IF(MAXVAL(NDOBVA(:,JO)) > 0 )THEN
    WRITE(NULOUT,FMT='(3X,I3,2X,10(I7,1X))')JO,(NDOBVA(JV,JO),JV=1,10)
    DO JV = 1, 10
      ISUM(JV) = ISUM(JV) + NDOBVA(JV,JO)
    ENDDO
  ENDIF
ENDDO
WRITE(NULOUT,FMT='(''   --------------------------------'',&
  &''----------------------------------------------------'')')
WRITE(NULOUT,FMT='(''   TOT  '',10(I7,1X))')(ISUM(JV),JV=1,10)
WRITE(NULOUT,FMT=*)

!*          5.10  PRINT NUMBER OF DEPARTURES IN DIFFERENT OBS.TYPES

ISUM(:) = 0
WRITE(NULOUT,FMT='('' NUMBER OF DEPARTURES IN DIFFERENT'',&
                   &'' OBSERVATION TYPES: '')')
WRITE(NULOUT,FMT='(''   OB.TYP.    1       2       3       4'',&
         &''       5       6       7       8       9      10'')')
WRITE(NULOUT,FMT='('' VARIAB '')')
DO JO =  1, NVNUMAX
  IF(MAXVAL(NDEPEX(:,JO)) > 0 )THEN
    WRITE(NULOUT,FMT='(3X,I3,2X,10(I7,1X))')JO,(NDEPEX(JV,JO),JV=1,10)
    DO JV = 1, 10
      ISUM(JV) = ISUM(JV) + NDEPEX(JV,JO)
    ENDDO
  ENDIF
ENDDO
WRITE(NULOUT,FMT='(''   --------------------------------'',&
  &''----------------------------------------------------'')')
WRITE(NULOUT,FMT='(''   TOT  '',10(I7,1X))')(ISUM(JV),JV=1,10)
WRITE(NULOUT,FMT=*)

!*          5.11  PRINT NUMBER OF MISSING DEPS. IN DIFFERENT OBS.TYPES

ISUM(:) = 0
WRITE(NULOUT,FMT='('' NUMBER OF MISSING DEPARTURES IN DIFFERENT'',&
                   &'' OBSERVATION TYPES: '')')
WRITE(NULOUT,FMT='(''   OB.TYP.    1       2       3       4'',&
         &''       5       6       7       8       9      10'')')
WRITE(NULOUT,FMT='('' VARIAB '')')
DO JO =  1, NVNUMAX
  IF(MAXVAL(NDEPNE(:,JO)) > 0 )THEN
    WRITE(NULOUT,FMT='(3X,I3,2X,10(I7,1X))')JO,(NDEPNE(JV,JO),JV=1,10)
    DO JV = 1, 10
      ISUM(JV) = ISUM(JV) + NDEPNE(JV,JO)
    ENDDO
  ENDIF
ENDDO
WRITE(NULOUT,FMT='(''   --------------------------------'',&
  &''----------------------------------------------------'')')
WRITE(NULOUT,FMT='(''   TOT  '',10(I7,1X))')(ISUM(JV),JV=1,10)
WRITE(NULOUT,FMT=*)

!*          5.12  PRINT 1D-VAR QUALITY STATISTICS

WRITE(NULOUT,FMT='(''   1D-VAR (TOVS) QUALITY FLAG STATISTICS '')')
WRITE(NULOUT,FMT='(''   ------------------------------------- '')')

DO JSTA = 1, NSATGRP
  I1DSUM = SUM(NA1DQS(JSTA,1:ND1DQS))
  IF(I1DSUM == 0) CYCLE

  IF(CA1DQS(JSTA) == ' missing') THEN
    EXIT
  ELSE
    WRITE(NULOUT,FMT='(/,''   PRINT FOR SATELLITE ID '',A8,/)') CA1DQS(JSTA)
  ENDIF

  DO J = 1, 42
    IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
     &I4,1X,'': MEASUREMENT COST TOO HIGH FOR CHANNEL       '',&
     &I4,3X,I7)') J,J,NA1DQS(JSTA,J)
  ENDDO
  J = 55
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': RETRIEVAL AT THE EDGE OF THE SCAN           '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)
  J = 99
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': MINIMISATION FAILED TO CONVERGE             '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)
  J = 100
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': WINDOW CHANNEL CLOUD CHECK FAILED           '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)
  DO J = 501, 542
    IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
     &I4,1X,'': |OB-FG RADIANCE| >4XSQRT[KCK+E] FOR CHANNEL '',&
     &I4,3X,I7)') J,J-500,NA1DQS(JSTA,J)
  ENDDO
  DO J = 601, 642
    IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
     &I4,1X,'': |OB-FG RADIANCE| >20K FOR CHANNEL           '',&
     &I4,3X,I7)') J,J-600,NA1DQS(JSTA,J)
  ENDDO
  DO J = 701, 742
    IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
     &I4,1X,'': FG RADIANCE <150K OR >350K FOR CHANNEL      '',&
     &I4,3X,I7)') J,J-700,NA1DQS(JSTA,J)
  ENDDO
  J = 887
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': FG PROFILE OUTSIDE RTTOV LIMITS             '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)
  J = 888
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': FG PROFILE UNREALISTIC T<150K OR T>350K     '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)
  DO J = 901, 942
    IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
     &I4,1X,'': BAD TOVS RADIANCE <150K OR >350K            '',&
     &I4,3X,I7)') J,J-900,NA1DQS(JSTA,J)
  ENDDO
  J = 999
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': BAD SCAN ANGLE OR BIAS COEFFS OR NO MSU     '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)
  J = 1000
  IF(NA1DQS(JSTA,J) /= 0) WRITE(NULOUT,FMT='(&
   &I4,1X,'': ALL RIGHT                                   '',&
   &4X,3X,I7)') J,NA1DQS(JSTA,J)

  WRITE(NULOUT,FMT='(7X,''--------'',43X,''-------'')')
  WRITE(NULOUT,FMT='(5X,'': IN TOTAL '',42X,I7)') I1DSUM

ENDDO
WRITE(NULOUT,*)
IF(ALLOCATED (IGLO)) DEALLOCATE (IGLO)

!*
!     ------------------------------------------------------------------

!*       6.    RETURN
!              ------

6 CONTINUE
RETURN
END SUBROUTINE PRSTA
