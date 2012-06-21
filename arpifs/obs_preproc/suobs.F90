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
!     N. Bormann 21/09/2001 : Introduce call to SUAMV to set up AMV/SATOBs

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARCMA   , ONLY : JPMXVAR
USE YOMDIMO  , ONLY : NOBTOV   ,NACTIM
USE YOMCMA   , ONLY : LECFIO
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMCT0   , ONLY : LCANARI  ,NCONF    , LELAM, LSCREEN
USE YOMANA   , ONLY : NANDAT
USE YOMCST   , ONLY : RPI      ,RG
USE YOMVAR   , ONLY : LBGOBS   ,LAVCGL
USE YOMECTAB , ONLY : NTSLPT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
            &NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,&
            &NTSLOTNO
USE YOMSCC   , ONLY : LSRERUN
USE YOMOBS   , ONLY : LMKCMARPL, LMKCMARPLO, LRPLSWAPOUT
USE YOMMP    , ONLY : MYPROC
USE YOMMKODB , ONLY : LSCATINT ,NBIASCOR
USE MPL_MODULE

IMPLICIT NONE


INTEGER_M :: IANCDY &
       &,ITSLOTNO,IOBTOT,IOFFTOT,IOBTOV,IOFFTOV &
       &,IOBNTV,IOFFNTV,IOBSCA,IOFFSCA &
       &,JTSLOT, JSLOT, ITSLOT
REAL_B :: ZHOUPDAY,ZDAYPYEA
INTEGER_M :: IYMD2CD,IRET
LOGICAL :: LLAMTOVS
INTEGER_M :: itime(8),imkcmarpl_Time,imkcmarpl_Date
!     ------------------------------------------------------------------
!*       1.       PRE-SET OBSERVATION PROCESSING
!                 ------------------------------


!*       1.0  set-up analysis constants

CALL SUANCT

!*       1.1   define run

CALL DEFRUN

!*       1.2   define formats/constants/limits etc.

CALL SULIM
CALL SULEVLAY
CALL SUSATRET

!*       1.2.1  set-up obs. (cma) array variables' numbers


CALL SUVNMB(NULOUT)


!*       1.2.3  set-up observation flag constants

CALL SUSCRE0

!*       1.2.4  initialize obs. sorting interface

IF (.NOT.LCANARI) CALL SUOBSORT

!*       1.2.5  initialize common obs. processing parameters

CALL SETCOM

!*       1.3   define obs. persistence errors

IF (.NOT.LCANARI) THEN
  ZHOUPDAY=24._JPRB
  IANCDY=IYMD2CD(NANDAT,IRET)
  IF(IRET /= 0) CALL ABOR1('SUOBS:CALL TO IYMD2CD FAILED')
  ZDAYPYEA=365.25_JPRB
  CALL DEPERERR(ZHOUPDAY,RPI,IANCDY,ZDAYPYEA,RG)
ENDIF

!*       1.4      INITIALIZE:
!                 1. OBS ERRORS
!                 2. SCAT PROCESSING
!                 3. SSMI PROCESSING

WRITE(NULOUT,'('' SUOBS; INITIALIZE '',2(l1,1x))') LMKCMARPL,LSCATINT
CALL FLUSH(NULOUT)
IF(LMKCMARPL)  THEN
  WRITE(NULOUT,'(''        OBS ERRORS '')')
  CALL FLUSH(NULOUT)
  CALL SUERRORS
  IF(LSCATINT)    THEN
    WRITE(NULOUT,'(''        SCAT PROCESSING '')')
    CALL FLUSH(NULOUT)
    CALL INIERSCA(NBIASCOR)
  ENDIF
  WRITE(NULOUT,'(''        SSMI PROCESSING '')')
  CALL FLUSH(NULOUT)
  CALL INISSMIP
ENDIF

!*       1.5      PRINT RUN DESCRIPTION

WRITE(NULOUT,'(''        PRINT RUN DESCRIPTION '')')
CALL FLUSH(NULOUT)
CALL PREAMB

!     ------------------------------------------------------------------
!*       2.       GET OBSERVATIONS INTO MEMORY
!                 ----------------------------

WRITE(NULOUT,'(''        GET OBSERVATIONS INTO MEMORY '')')
CALL FLUSH(NULOUT)
IF (LECFIO) THEN
!  IF(LSCREEN .AND. LSRERUN) THEN
!    CALL REINI
!  ENDIF
!ENDIF
!*          1.3   IF SCREENING
!*                1. RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN
!*                2. RUN MAKECMA REPLACMENT
!*                3. SAVE MAKECMA REPLACMENT PRODUCTS
!*                4. CLOSE DB

  IF(LSCREEN) THEN
    WRITE(NULOUT,'('' ** SCREENING RUN '')')
    CALL FLUSH(NULOUT)

!*          1.3.1    RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN

    IF(LSRERUN) THEN
      WRITE(NULOUT,'('' ** RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN'')')
      CALL FLUSH(NULOUT)
      CALL REINI

!*          1.3.2    RUN MAKECMA REPLACMENT

    ELSE
      IF(LMKCMARPL)  THEN
        WRITE(NULOUT,'('' ** RUN MAKECMA REPLACMENT '')')
        CALL DATE_AND_TIME (values=ITIME)
        imkcmarpl_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
        imkcmarpl_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)
        WRITE(NULOUT,'(1X,A,I8.8,2X,I6.6)') &
             'MAKECMA REPLACMENT started on ',imkcmarpl_Date,imkcmarpl_Time
        CALL FLUSH(NULOUT)
        TIMESLOT_LOOP: DO JSLOT = 1, NACTIM
          ITSLOT = JSLOT
          CALL MKCMARPL(ITSLOT)
        ENDDO TIMESLOT_LOOP
        CALL DATE_AND_TIME (values=ITIME)
        imkcmarpl_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
        imkcmarpl_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)
        WRITE(NULOUT,'(1X,A,I8.8,2X,I6.6)') &
             'MAKECMA REPLACMENT finishd on ',imkcmarpl_Date,imkcmarpl_Time
        CALL FLUSH(NULOUT)

!*          1.3.3    SAVE MAKECMA REPLACMENT PRODUCTS

        IF(LRPLSWAPOUT) THEN
          WRITE(NULOUT,'('' * SAVE MAKECMA REPLACMENT PRODUCTS '')')
          CALL FLUSH(NULOUT)
          CALL SWAPOUTDB('*',-1,.TRUE.)
        ENDIF

!*          1.3.4    CLOSE DB

        IF(LMKCMARPLO)  THEN
          WRITE(NULOUT,'('' * MAKECMA REPLACMENT RUN ONLY; CLOSE DB '')')
          CALL FLUSH(NULOUT)
          LSCREEN=.false. ! prevents from accidental CCMA-creation
          LAVCGL=.false.  ! keeps LLSAVE definitely .true. in WRITEOBA
          CALL WRITEOBA
          WRITE(NULOUT,'('' * STOP '')')
          CALL FLUSH(NULOUT)
          CALL MPL_END
          STOP 'MAKECMA REPLACMENT RUN ONLY'
        ENDIF
      ENDIF
    ENDIF
  ENDIF
 ENDIF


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
!*       3.       SPECIAL SET UPS
!                 ---------------

!*       3.1      Set-up for AMV/SATOBs

CALL SUAMV
 
!*       3.2      Set-up for radiances

CALL SURAD

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUOBS
