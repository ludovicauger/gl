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
!        SUREO3  - Setup bias correction fields for REO3

!*    MODIFICATIONS
!     -------------
!     Ph. Caille   960401 : CMA files new format
!     E. Andersson 971104 : Time correlation of SYNOP/DRIBU
!     E. Andersson 971106 : Space correlation of AIREP
!     F.  Veerse 04/11/97 : SURAD called by CANARI
!     F.  Veerse 17/11/97 : Correct the call to SUVNMB
!     JN Thepaut 980826   : Move call to mkglobstab to SUOBS
!     N. Bormann 21/09/2001 : Introduce call to SUAMV to set up AMV/SATOBs
!     A. Dethof  24/04/2003 : Introduce call to SUREO3 

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NACTIM   ,NOBTOT
USE YOMCMA   , ONLY : LECFIO
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : LCANARI  , LSCREEN, NPROC
USE YOMANA   , ONLY : NANDAT
USE YOMCST   , ONLY : RPI      ,RG
USE YOMVAR   , ONLY :    LAVCGL
USE YOMECTAB , ONLY :    NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,&
 & NTSLTOVOFF,NTSLNTV  ,NTSLNTVOFF,NTSLSCA  ,NTSLSCAOFF,&
 & NTSLOTNO  
USE YOMSCC   , ONLY : LSRERUN
USE YOMOBS   , ONLY : LMKCMARPL, LMKCMARPLO, LRPLSWAPOUT
USE YOMMP    , ONLY : MYPROC
USE YOMMKODB , ONLY : LSCATINT ,NBIASCOR
USE YOMDB    , ONLY : NPOOLS_ECMA
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IANCDY &
 & ,ITSLOTNO,IOBTOT,IOFFTOT,IOBTOV,IOFFTOV &
 & ,IOBNTV,IOFFNTV,IOBSCA,IOFFSCA &
 & ,JTSLOT, JSLOT, ITSLOT,JPOOLNO, IPOOLNO  
REAL(KIND=JPRB) :: ZHOUPDAY,ZDAYPYEA
INTEGER(KIND=JPIM) :: IYMD2CD,IRET
INTEGER(KIND=JPIM) :: itime(8),imkcmarpl_Time,imkcmarpl_Date
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=64) :: CDNAME

INTERFACE
#include "swapoutdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "defrun.intfb.h"
#include "depererr.intfb.h"
#include "iniersca.intfb.h"
#include "inissmip.intfb.h"
#include "mkcmarpl.intfb.h"
#include "mkglobstab.intfb.h"
#include "obatabs.intfb.h"
#include "preamb.intfb.h"
#include "readoba.intfb.h"
#include "reini.intfb.h"
#include "setcom.intfb.h"
#include "suamv.intfb.h"
#include "suanct.intfb.h"
#include "suerrors.intfb.h"
#include "sulevlay.intfb.h"
#include "sulim.intfb.h"
#include "suobarea.intfb.h"
#include "suobsort.intfb.h"
#include "surad.intfb.h"
#include "sureo3.intfb.h"
#include "susatret.intfb.h"
#include "suscre0.intfb.h"
#include "suvnmb.intfb.h"
#include "writeoba.intfb.h"

!     ------------------------------------------------------------------
!*       1.       PRE-SET OBSERVATION PROCESSING
!                 ------------------------------

IF (LHOOK) CALL DR_HOOK('SUOBS',0,ZHOOK_HANDLE)
CALL GSTATS(1963,0)

!*       1.0  set-up analysis constants

CALL SUANCT
CALL GSTATS(1963,1)

!*       1.1   define run

CALL GSTATS(1963,0)
CALL DEFRUN
CALL GSTATS(1963,1)

!*       1.2   define formats/constants/limits etc.

CALL GSTATS(1963,0)
CALL SULIM
CALL SULEVLAY
CALL SUSATRET
CALL GSTATS(1963,1)

!*       1.2.1  set-up obs. (cma) array variables' numbers

CALL GSTATS(1963,0)
CALL SUVNMB(NULOUT)
CALL GSTATS(1963,1)

!*       1.2.3  set-up observation flag constants

CALL GSTATS(1963,0)
CALL SUSCRE0
CALL GSTATS(1963,1)

!*       1.2.4  initialize obs. sorting interface

CALL GSTATS(1963,0)
IF (.NOT.LCANARI) CALL SUOBSORT
CALL GSTATS(1963,1)

!*       1.2.5  initialize common obs. processing parameters

CALL GSTATS(1963,0)
CALL SETCOM
CALL GSTATS(1963,1)

!*       1.3   define obs. persistence errors

CALL GSTATS(1963,0)
IF (.NOT.LCANARI) THEN
  ZHOUPDAY=24._JPRB
  IANCDY=IYMD2CD(NANDAT,IRET)
  IF(IRET /= 0) CALL ABOR1('SUOBS:CALL TO IYMD2CD FAILED')
  ZDAYPYEA=365.25_JPRB
  CALL DEPERERR(ZHOUPDAY,RPI,IANCDY,ZDAYPYEA,RG)
ENDIF
CALL GSTATS(1963,1)

!*       1.4      INITIALIZE:
!                 1. OBS ERRORS
!                 2. SCAT PROCESSING
!                 3. SSMI PROCESSING

WRITE(NULOUT,'('' SUOBS; INITIALIZE '',2(l1,1x))') LMKCMARPL,LSCATINT
CALL FLUSH(NULOUT)
CALL GSTATS(1963,0)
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
CALL GSTATS(1963,1)

!*       1.5      PRINT RUN DESCRIPTION

WRITE(NULOUT,'(''        PRINT RUN DESCRIPTION '')')
CALL FLUSH(NULOUT)
CALL GSTATS(1963,0)
CALL PREAMB
CALL GSTATS(1963,1)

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
!*                2. RUN MAKECMA REPLACEMENT
!*                3. SAVE MAKECMA REPLACEMENT PRODUCTS
!*                4. CLOSE DB

  CALL GSTATS(1963,0)
  IF(LSCREEN) THEN
    WRITE(NULOUT,'('' ** SCREENING RUN '')')
    CALL FLUSH(NULOUT)

!*          1.3.1    RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN

    IF(LSRERUN) THEN
      WRITE(NULOUT,'('' ** RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN'')')
      CALL FLUSH(NULOUT)
      CALL REINI

!*          1.3.2    RUN MAKECMA REPLACEMENT

    ELSE
      IF(LMKCMARPL)  THEN
        WRITE(NULOUT,'('' ** RUN MAKECMA REPLACEMENT '')')
        CALL DATE_AND_TIME (values=ITIME)
        imkcmarpl_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
        imkcmarpl_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)
        WRITE(NULOUT,'(1X,A,I8.8,2X,I6.6)') &
         & 'MAKECMA REPLACEMENT started on ',imkcmarpl_Date,imkcmarpl_Time  
        CALL FLUSH(NULOUT)
        POOLNO_LOOP: DO JPOOLNO = MYPROC, NPOOLS_ECMA, NPROC
          TIMESLOT_LOOP: DO JSLOT = 1, NACTIM
            ITSLOT = JSLOT
            IPOOLNO = JPOOLNO
            CALL MKCMARPL(ITSLOT, IPOOLNO)
          ENDDO TIMESLOT_LOOP
          IF(LRPLSWAPOUT) THEN
	    CDNAME='*' 
	    CALL SWAPOUTDB(CDNAME,IPOOLNO,.TRUE.)
          ENDIF
        ENDDO POOLNO_LOOP
        CALL DATE_AND_TIME (values=ITIME)
        imkcmarpl_Time=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
        imkcmarpl_Date=ITIME(1)*10000+ITIME(2)*100+ITIME(3)
        WRITE(NULOUT,'(1X,A,I8.8,2X,I6.6)') &
         & 'MAKECMA REPLACEMENT finishd on ',imkcmarpl_Date,imkcmarpl_Time  
        CALL FLUSH(NULOUT)

!*          1.3.3    SAVE MAKECMA REPLACEMENT PRODUCTS

        IF (LRPLSWAPOUT) THEN
          WRITE(NULOUT,'('' * SAVE MAKECMA REPLACEMENT PRODUCTS '')')
          CALL FLUSH(NULOUT)
          LSCREEN=.false. ! prevents from accidental CCMA-creation
          LAVCGL=.false.  ! keeps LLSAVE definitely .true. in WRITEOBA
          CALL WRITEOBA
          IF (.NOT.LMKCMARPLO) CALL READOBA          
        ENDIF

!*          1.3.4    CLOSE DB

        IF (LMKCMARPLO)  THEN
          WRITE(NULOUT,'('' * MAKECMA REPLACEMENT RUN ONLY; CLOSE DB '')')
          CALL FLUSH(NULOUT)
          IF (.NOT.LRPLSWAPOUT) THEN
            LSCREEN=.false. ! prevents from accidental CCMA-creation
            LAVCGL=.false.  ! keeps LLSAVE definitely .true. in WRITEOBA
            CALL WRITEOBA
          ENDIF
          WRITE(NULOUT,'('' * STOP '')')
          CALL FLUSH(NULOUT)
          CALL MPL_END
          STOP 'MAKECMA REPLACEMENT RUN ONLY'
        ENDIF
      ENDIF
    ENDIF
  ENDIF
ENDIF
CALL GSTATS(1963,1)

!*       2.1   OBSERVATION POINTER TABLES
!*             WITH LMESSP=.TRUE. (AND NO CMA-I/O) IT SHOULD BE
!*             SUFFICIENT TO DO THIS ONCE ONLY! THE CALLS TO OBATABS
!*             FROM OBSVAD AND EVCOST MAY BE UN-NECESSARY.

CALL GSTATS(1963,0)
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
    CALL OBATABS(ITSLOTNO,&
     & IOBTOT ,IOBTOV ,IOBNTV ,IOBSCA ,&
     & IOFFTOT,IOFFTOV,IOFFNTV,IOFFSCA)  
  ENDIF
ENDDO
CALL GSTATS(1963,1)

!*       2.2      Set-up for AMV/SATOBs
CALL GSTATS(1963,0)
CALL SUAMV
CALL GSTATS(1963,1)
 
!*       2.3      Set-up for radiances

CALL GSTATS(1963,0)
CALL SURAD
CALL GSTATS(1963,1)
!*       2.4      Set-up observation 'area' paramter

CALL GSTATS(1963,0)
CALL SUOBAREA(-1,NOBTOT)
CALL GSTATS(1963,1)

!*       2.5   CREATE GLOBAL OBSERVATION TABLES

CALL GSTATS(1963,0)
IF(LECFIO) CALL MKGLOBSTAB
CALL GSTATS(1963,1)

!*       2.6      Set-up for ozone bias correction

CALL SUREO3

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUOBS',1,ZHOOK_HANDLE)
END SUBROUTINE SUOBS
