SUBROUTINE CPREP4(LDOVER)
! ----- routine used only in dead FULLPOS-927-928, will be deleted in cy42 -----

!**** *CPREP4*  - TRANSFORMATION FILE ARPEGE TO FILE ARPEGE

!     PURPOSE.
!     --------
!        To transform a file ARPEGE into an other file ARPEGE, using
!        FULL-POS package

!**   INTERFACE.
!     ----------
!       *CALL* *CPREP4*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDOVER : .TRUE. if post-processing is finished for the current step 

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 16-Jul-2012 Move away from STEPO
!      R. El Khatib : 01-Aug-2012 Remove argument to DYNFPOS
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULFPOS  ,NPPPSH
USE YOMCT0   , ONLY : CFPNCF   ,LFPART2  ,LFDBOP   ,LARPEGEF
USE YOMCT3   , ONLY : NSTEP
USE YOMOPH   , ONLY : YROPH
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMMP0   , ONLY : MYPROC   ,NPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST
USE FDBSUBS_MOD, ONLY : ICLOSEFDBSUBS
USE YOMSP    , ONLY : SPA3
USE YOMRIP   , ONLY : YRRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(OUT)   :: LDOVER 

!     ------------------------------------------------------------------

CHARACTER (LEN = 16) ::  CLLEC

INTEGER(KIND=JPIM) :: IINC, INFILE, IOS, ISTAT, ISTEP, IREP, INBARI

LOGICAL :: LLEXIST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cnt0.intfb.h"
#include "predynfpos.intfb.h"
#include "dynfpos.intfb.h"
#include "freemem.intfb.h"
#include "gridfpos.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPREP4',0,ZHOOK_HANDLE)
ASSOCIATE(CFNPL=>YROPH%CFNPL, LINC=>YROPH%LINC, NFDBREF=>YROPH%NFDBREF, &
 & TSTEP=>YRRIP%TSTEP)
!     ------------------------------------------------------------------

!*       1.    HORIZONTAL INTERPOLATIONS
!              -------------------------

!       1.0  CONTROL IF POST-PROCESSING IS OVER

ISTEP=NSTEP
IF (LINC) THEN
  IINC=NINT(REAL(ISTEP,JPRB)*TSTEP/3600._JPRB)
ELSE
  IINC=ISTEP
ENDIF
IF(MYPROC == 1) THEN
  OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
  REWIND(NULFPOS)
  INFILE=-9999999
  READ(NULFPOS,'(I4.4)',ERR=101,END=101,IOSTAT=IOS) INFILE
  101 CONTINUE
  IF (IOS > 0) THEN
    CALL ABOR1 ('INTERNAL ERROR ON FILE')
  ELSEIF(IOS < 0) THEN
    INFILE=-9999999
  ENDIF
ENDIF
CALL GSTATS(662,0)
IF (NPROC > 1) THEN
  CALL MPL_BROADCAST(INFILE,KROOT=1,KTAG=1000,CDSTRING='CPREP4:')
ENDIF
CALL GSTATS(662,1)
LDOVER=INFILE == IINC
IF(MYPROC == 1) THEN
  CLOSE(UNIT=NULFPOS,STATUS='KEEP')
ENDIF

IF (NFPCT0 /= 0) THEN
  IF (.NOT.LDOVER) THEN

!           1.1  FINISH PREVIOUS STEP AND MAKE RESTART FILE IF NECESSARY

    WRITE(NULOUT,*) ' FIRST PART OF CPREP4 '
    IF (LARPEGEF) THEN
      INQUIRE(FILE=CFNPL,EXIST=LLEXIST)
      IF (LLEXIST) THEN
!       Remove file properly
        CLLEC='CADRE.INTERIM'
        CALL FAITOU(IREP,NPPPSH,.TRUE.,CFNPL,'OLD',.TRUE.,.TRUE.,1,1,INBARI,&
         & CLLEC)  
        CALL LFIMST(IREP,NPPPSH,.FALSE.)
        CALL FAIRME(IREP,NPPPSH,'DELETE')
      ENDIF
    ENDIF

!              1.2  HORIZONTAL POST-PROCESSING

    CALL GRIDFPOS(.TRUE.,.TRUE.,.FALSE.)
    CALL PREDYNFPOS(.TRUE.,SPA3)
    CALL DYNFPOS
    CALL PREDYNFPOS(.FALSE.,SPA3)

!              1.3  GO TO OUTPUT GEOMETRY

    IF(LFDBOP) THEN
      CALL GSTATS(1719,0)
      ISTAT=ICLOSEFDBSUBS(NFDBREF)
      CALL GSTATS(1719,1)
    ENDIF
    NFPCT0=0
    LFPART2=NFPCT0 == 0
    CALL FREEMEM
    CALL CNT0
    NFPCT0=1
    LFPART2=NFPCT0 == 0
  ELSE
    IF (LHOOK) CALL DR_HOOK('CPREP4',1,ZHOOK_HANDLE)
    RETURN
  ENDIF
ELSE

!*       2.    VERTICAL INTERPOLATIONS
!              -----------------------

  WRITE(NULOUT,*) ' SECOND PART OF CPREP4 '

!           2.2  VERTICAL POST-PROCESSING

  CALL GRIDFPOS(.TRUE.,.TRUE.,.FALSE.)
  CALL PREDYNFPOS(.TRUE.,SPA3)
  CALL DYNFPOS
  CALL PREDYNFPOS(.FALSE.,SPA3)

!           2.3  SIGNAL POST-PROCESSING IS OVER

  IF(MYPROC == 1) THEN
    OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
    REWIND(NULFPOS)
    ISTEP=NSTEP
    IF (LINC) THEN
      IINC=NINT(REAL(ISTEP,JPRB)*TSTEP/3600._JPRB)
    ELSE
      IINC=ISTEP
    ENDIF
    WRITE(NULFPOS,'(I4.4)') IINC
    CLOSE(UNIT=NULFPOS,STATUS='KEEP')
  ENDIF

ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPREP4',1,ZHOOK_HANDLE)
END SUBROUTINE CPREP4
