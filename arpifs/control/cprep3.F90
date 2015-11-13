SUBROUTINE CPREP3(YDGEOMETRY,YDFIELDS)

!**** *CPREP3*  - Controls post-processing job at highest level

!     Purpose.
!     --------
!           Controls the post-processing job at highest level

!**   Interface.
!     ----------
!        *CALL* *CPREP3

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      R. El Khatib *METEO-FRANCE*
!      Original : 03-Dec-2014

!     Modifications.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM,    JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NINISH
USE YOMCT0   , ONLY : LECFPOS, LSMSSIG, LARPEGEF, N3DINI
USE YOMMP0   , ONLY : MYPROC,  NPRINTLEV
USE YOMIO_SERV,ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : NIO_SERV_HDR_TYPE_CLO
USE YOMCT3   , ONLY : NSTEP
USE YOMCFU   , ONLY : YRCFU
USE YOMXFU   , ONLY : YRXFU
USE YOMRIP0  , ONLY : NINDAT, NSSSSS
USE SUPPDATE_MOD, ONLY : IDATEF_CFNISH, IDATEF_CFNPL
USE YOMOPH0   , ONLY : CFNISH, CFNIGG
USE YOMSP,     ONLY : SPA3
USE FIELDS_MOD , ONLY : FIELDS
USE YOMFPC   , ONLY : NFPCLI, LFPMOIS

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS

LOGICAL :: LLTIMER, LLDATER, LLCFU, LLXFU
INTEGER (KIND=JPIM) :: ICNT3, IFILETIME, INEW_MONTH, IOLD_MONTH
CHARACTER (LEN = 1) ::  CLENV

REAL(KIND=JPRD) :: ZT1, ZT2 ! jprd because of user_clock
REAL(KIND=JPRB) :: ZFILETIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "user_clock.h"
#include "cnt3_wait.intfb.h"
#include "dynfpos.intfb.h"
#include "gridfpos.intfb.h"
#include "su4fpos.intfb.h"
#include "io_serv_sync.intfb.h"
#include "sigpost.intfb.h"
#include "logdis.intfb.h"
#include "gribioflush.intfb.h"
#include "suct1.intfb.h"
#include "filedate.intfb.h"
#include "sucst.intfb.h"
#include "sufpinif.intfb.h"
#include "sufprfpbuf_clim.intfb.h"

#include "fcttim.func.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPREP3',0,ZHOOK_HANDLE)

!*       0.    Setup starts
!              ------------

NSTEP=0

!*       1.    Initialize YOMCT1.
!              ------------------

CALL SUCT1

!*       2.    Initialize YOMCT2
!              -----------------

CALL GET_ENVIRONMENT_VARIABLE('EC_DATE_AND_TIME', CLENV)
! EC_DATE_AND_TIME =  0 : no date nor time
! EC_DATE_AND_TIME =  1 : time only
! EC_DATE_AND_TIME = -1 : date only
! EC_DATE_AND_TIME =  any other value : date and time
LLTIMER = (CLENV /= '0').AND.(CLENV /= '-1')
LLDATER = (CLENV /= '0').AND.(CLENV /= '1')

CALL GSTATS(1845,0)
IF (MYPROC==1.AND.LSMSSIG.AND.IO_SERV_C001%NPROC_IO == 0) CALL SIGMASTER()
CALL GSTATS(1845,1)

!     ------------------------------------------------------------------

!*       2.    Call level 3 control routine.
!              -----------------------------

ICNT3 = 0


DO

  ! Global Statistics (start)
  CALL GSTATS(1,0)

  ! Timing (start)
  CALL USER_CLOCK(PTOTAL_CP=ZT1)

  ! Wait for next file; ICNT3 is updated :
  ! - ICNT3 =  0 : regular case : single iteration 
  ! - ICNT3 =  N : N-th iteration 
  ! - ICNT3 = -1 : stop now 
  CALL CNT3_WAIT (ICNT3)

  ! Stop 
  IF (ICNT3 < 0) EXIT

  ZFILETIME=REAL(NSTEP,JPRB) ! For now
  IFILETIME=INT(ZFILETIME)
  ! Will enable fine-tuned request per input file, with an appropriate value of IFILETIME
  CALL SU4FPOS(YDGEOMETRY,IFILETIME)
  ! The 2 lines below should be output from that one above !
  LLCFU=YRCFU%LREACFU.AND.YRCFU%LCUMFU
  LLXFU=YRXFU%LREAXFU.AND.YRXFU%LXFU

  ! Time update
  IOLD_MONTH=NMM(NINDAT) 
  IF (N3DINI == 0) THEN 
    CALL FILEDATE(CDFILESH=CFNISH,CDFILEGG=CFNIGG,KUNIT=NINISH,KUDATE=NINDAT,KUSSSS=NSSSSS)
    INEW_MONTH=NMM(NINDAT)
    CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)
  ELSE
    INEW_MONTH=IOLD_MONTH
  ENDIF

  ! Read (and possibly preprocess) input data
  CALL SUFPINIF(YDGEOMETRY,LLCFU,LLXFU,YDFIELDS,SPA3)

  ! What for ?
  IDATEF_CFNISH(:) = 0
  IDATEF_CFNPL(:)  = 0

  ! trichons un peu sur le mois :
  !  if (icnt3==2) then ; NINDAT=NINDAT+100 ; INEW_MONTH=NMM(NINDAT) ; endif
! Besides, I prefer to developp also a flexibility on the target clim filename (month included).
  IF (NFPCLI == 3 .AND. .NOT.LFPMOIS .AND. INEW_MONTH /= IOLD_MONTH) THEN
    CALL SUFPRFPBUF_CLIM(YDGEOMETRY%YRGEM)
  ENDIF

  ! Post-processing itself
  CALL GRIDFPOS(YDGEOMETRY,YDFIELDS%YRSURF,LLCFU,LLXFU,.FALSE.)
  CALL DYNFPOS(YDGEOMETRY,YDFIELDS)

  ! Flush Grib I/Os
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF

  ! Post signal of pp event
  CALL SIGPOST(IFILETIME,LECFPOS)

  ! Send close signal to IO server tasks
  IF (IO_SERV_C001%LSENTFLD) THEN
    CALL IO_SERV_SYNC (IO_SERV_C001, NIO_SERV_HDR_TYPE_CLO, 'close')
    IO_SERV_C001%LSENTFLD = .FALSE.
  ENDIF

  ! Timing (end)
  CALL USER_CLOCK(PTOTAL_CP=ZT2)

  ! Display log of this step
  CALL LOGDIS(NSTEP,ZFILETIME,ZT1,ZT2,LLTIMER,LLDATER)

  ! Global statistics (end)
  CALL GSTATS(1,1)

  ! Next iteration
  IF (ICNT3 == 0) THEN
  ! Single iteration (usual case)
    EXIT
  ELSE
    WRITE(UNIT=NULOUT,FMT='('' RESTARTING IN CPREP3'')')
  ENDIF

ENDDO

IF (LHOOK) CALL DR_HOOK('CPREP3',1,ZHOOK_HANDLE)

!      -----------------------------------------------------------------

END SUBROUTINE CPREP3
