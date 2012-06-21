SUBROUTINE SUOBS

!**** SUBROUTINE SUOBS - SET-UP OBSERVATION PROCESSING

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------

!        ALL NECESSARY FORMATRS ARE SET FIRST, AND THEN THE READ
!     OF DATA IN MEMORY IS DONE.

!*    EXTERNALS
!     ---------

!        SUOBS IS CALLED BY SUBROUTINE CVA1

!*    EXTERNALS
!     ---------

!        SUANCT  - ANALYSIS NUMERICAL CONSTANTS
!        DEFRUN  - DEFINE RUN CONTROL PARAMETERS
!        SUVNMB  - VARIABLES' NUMBERS
!        SUSCRE0 - SET UP SCREENING
!        SUOBSORT- SET UP ROBSERVATION SORTING
!        DEPERERR- DEFINE OBS. PERSISTENCE ERRORS (COH-Lib)
!        PREAMB  - RUN DESCRIPTION
!        IYMD2CD - YYYYMMDD to Centurey Date (ECLIB)
!        SUOBA   - READ OBSERVATIONS INTO MEMORY
!        OBATABS - OBSERVATION TABLES
!        SUSTDO  - SET OBS SDT ERRORS
!        SURAD   - SPECIAL SET UPS FOR TOVS RADIANCES
!        SUERCOOB- R/S VERTICAL OBSERVATION ERROR CORRELATIONS
!        SETTC   - SYNOP/DRIBU TEMPORAL CORRELATION

!*    MODIFICATIONS
!     -------------
!     Ph. Caille   960401 : CMA files new format
!     E. Andersson 971104 : Time correlation of SYNOP/DRIBU
!     E. Andersson 971106 : Space correlation of AIREP
!     F.  Veerse 04/11/97 : SURAD called by CANARI
!     F.  Veerse 17/11/97 : Correct the call to SUVNMB
!     JN Thepaut 980826   : Move call to mkglobstab to SUOBS

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDIMO  , ONLY : NACTIM
USE YOMCMA   , ONLY : LECFIO
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : LCANARI  ,NCONF    , LELAM, LSCREEN
USE YOMANA   , ONLY : NANDAT
USE YOMCST   , ONLY : RPI      ,RG
USE YOMVAR   , ONLY : LBGOBS
USE YOMCOSJO , ONLY : LTC      ,LRSVCZ
USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
            &NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,&
            &NTSLOTNO

IMPLICIT NONE


INTEGER_M :: IANCDY &
       &,ITSLOTNO,IOBTOT,IOFFTOT,IOBTOV,IOFFTOV &
       &,IOBNTV,IOFFNTV,IOBSCA,IOFFSCA &
       &,JTSLOT
REAL_B :: ZHOUPDAY,ZDAYPYEA
INTEGER_M :: IYMD2CD,IRET
LOGICAL :: LLAMTOVS
!     ------------------------------------------------------------------
!*       1.       PRE-SET OBSERVATION PROCESSING
!                 ------------------------------

WRITE(NULOUT,'('' ENTER SUOBS '')')

!*       1.0  set-up analysis constants

CALL SUANCT

!*       1.1   define run

CALL DEFRUN

!*       1.2   define formats/constants/limits etc.

!*       1.2.1  set-up obs. (cma) array variables' numbers


CALL SUVNMB(NULOUT)


!*       1.2.3  set-up observation flag constants

CALL SUSCRE0

!*       1.2.4  initialize obs. sorting interface

IF (.NOT.LCANARI) CALL SUOBSORT

!*       1.3   define obs. persistence errors

IF (.NOT.LCANARI) THEN
  ZHOUPDAY=24._JPRB
  IANCDY=IYMD2CD(NANDAT,IRET)
  IF(IRET /= 0) CALL ABOR1('SUOBS:CALL TO IYMD2CD FAILED')
  ZDAYPYEA=365.25_JPRB
  CALL DEPERERR(ZHOUPDAY,RPI,IANCDY,ZDAYPYEA,RG)
ENDIF

!*       1.4      PRINT RUN DESCRIPTION

CALL PREAMB

!     ------------------------------------------------------------------
!*       2.       GET OBSERVATIONS INTO MEMORY
!                 ----------------------------

IF (LECFIO) CALL SUOBA

!*       2.1   OBSERVATION POINTER TABLES
!*             WITH LMESSP=.TRUE. (AND NO CMA-I/O) IT SHOULD BE
!*             SUFFICIENT TO DO THIS ONCE ONLY! THE CALLS TO OBATABS
!*             FROM OBSVAD AND EVCOST MAY BE UN-NECESSARY.

DO JTSLOT=1,NACTIM
  NTSLOTNO=JTSLOT
  ITSLOTNO=JTSLOT
! IADDR   = NTSLPT(NTSLOTNO)
  IOBTOT  = NTSLTOB(NTSLOTNO)
  IOFFTOT = NTSLTOBOFF(NTSLOTNO)
  IOBTOV  = NTSLTOV(NTSLOTNO)
  IOFFTOV = NTSLTOVOFF(NTSLOTNO)
  IOBNTV  = NTSLNTV(NTSLOTNO)
  IOFFNTV = NTSLNTVOFF(NTSLOTNO)
  IOBSCA  = NTSLSCA(NTSLOTNO)
  IOFFSCA = NTSLSCAOFF(NTSLOTNO)
  IF(IOBTOT /= 0) THEN
    LLAMTOVS=.TRUE.
    CALL OBATABS(ITSLOTNO,&
     &IOBTOT ,IOBTOV ,IOBNTV ,IOBSCA ,&
     &IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA,&
     &LLAMTOVS)
  ENDIF
ENDDO

!*       2.2   CREATE GLOBAL OBSERVATION TABLES

IF ( LECFIO ) CALL MKGLOBSTAB

!     ------------------------------------------------------------------
!*       3.       SPECIAL SET UPS FOR RADIANCES
!                 -----------------------------

CALL SURAD

!     ------------------------------------------------------------------
!*       4.       SET UPS FOR OBSERVATION ERROR CORRELATION
!                 -----------------------------------------

!*       4.1   Set-up radiosonde vertical observaton error corr.

IF(LRSVCZ) CALL SUERCOOB

!*       4.2   Set-up time correlation of SYNOP/DRIBU

IF(NCONF/100 == 1.AND. NACTIM > 1) THEN
  IF(LTC) CALL SETTC
ELSE
  LTC=.FALSE.
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUOBS
