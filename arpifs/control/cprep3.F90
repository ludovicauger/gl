SUBROUTINE CPREP3(YDGEOMETRY,YDFIELDS,YDMODEL,KITER)

!**** *CPREP3*  - Controls post-processing job at highest level

!     Purpose.
!     --------
!           Controls the post-processing job at highest level

!**   Interface.
!     ----------
!        *CALL* *CPREP3

!        Explicit arguments :
!        --------------------
!           KITER : final number of iteration 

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
!      O. Marsden August 2016  Removed use of SPA3

!     Modifications.
!      R. El Khatib 08-Dec-2015 Comments ; KSTEP in argument to FILEDATE
!      R. El khatib 22-Feb-2016 stepping/iteration management
!      R. El Khatib : 23-Aug-2016 Interoperability ; date passed in argument.
!      R. El Khatib 09-Sep-2016 fix call to monitoring file
!      R. El Khatib 13-Sep-2016 CFNIUA name of Upper air gp GRIB data for conf 903
!     ------------------------------------------------------------------

USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE TYPE_MODEL    , ONLY : MODEL
USE PARKIND1      , ONLY : JPIM,    JPRB, JPRD
USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
USE YOMLUN        , ONLY : NULOUT, NINISH
USE YOMCT0        , ONLY : LSMSSIG, LARPEGEF, N3DINI, NFRPOS, NPOSTS, CSCRIPT_PPSERVER
USE YOMMP0        , ONLY : MYPROC,  NPRINTLEV
USE YOMIO_SERV    , ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : NIO_SERV_HDR_TYPE_CLO
USE YOMGFUB       , ONLY : GFUBUF  
USE YOMXFUB       , ONLY : XFUBUF
USE YOMRIP0       , ONLY : NINDAT, NSSSSS
USE YOMOPH0       , ONLY : CFNISH, CFNIGG, CFNIUA
USE FIELDS_MOD    , ONLY : FIELDS
USE YOMFPC        , ONLY : LFPMOIS, L_READ_MODEL_DATE
USE YOMFPFIELDS   , ONLY : YFPFIELDS
USE YOMFPUSERGEO  , ONLY : YFPUSERGEO
USE YOMRFPDS      , ONLY : NFPMONTHLY
USE YOMARG        , ONLY : NGRIBFILE, NFPSERVER
USE FA_MOD        , ONLY : JD_YEA, JD_MON, JD_DAY, JD_HOU, JD_MIN, JD_IAN, JD_FMT, JD_SEM, JD_TUN

USE MPL_MODULE    , ONLY : MPL_BARRIER

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(INOUT) :: YDGEOMETRY !! INOUT because orography is filled in by su(e)orog called by suspec
TYPE(FIELDS)      ,INTENT(INOUT) :: YDFIELDS
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
INTEGER(KIND=JPIM),INTENT(OUT)   :: KITER

! NFPSERVER : configuration of post-processing server.
!             = 0 : disabled unless configured by an external script
!                   (filename CSCRIPT_PPSERVER, defined in namelist NAMCT0)
!                   In this case the external script should handle the input,
!                   output, climatology and events files rotation.
!             = 1 : automatic configuration :
!                   input files and output files have the same suffix ("time
!                   stamp") but different prefix.
!                   The list of files is determined by the time stamps
!                   controlled by the model variables LINC, NTIMEFMT for the
!                   format ; and NFRPOS, NPOSTS for the number and values of
!                   iterations.
!                   The initial file (...INIT) is excluded.
!             =-1 : same as NFPSERVER=1, but the initial file (...INIT) is included. 

! abs(NPOSTS(0)) if /= 0 : number of files to be transformed, ignoring the initial one.
!                     abs(NPOSTS(i)) for i from 1 to n are the value of each iteration 
!                     If NPOSTS contains negative values then iterations are expressed in hours
! NPOSTS(0) if == 0 : abs(NFRPOS+1) is the number of files to be transformed, ignoring the initial one.
!                     The value of each iteration is equal to the iteration index minus 1.
!                     If NFRPOS is negative then then iterations are expressed in hours

INTEGER (KIND=JPIM) :: IDIGITS
CHARACTER (LEN = 5) ::  CLABEL

LOGICAL :: LLTIMER, LLDATER, LLCFU, LLXFU, LLEXIST, LLUPDCLI, LLUPDCLIA, LLRESET, LLFPLAG
INTEGER (KIND=JPIM) :: ITER, IFILETIME, INEW_MONTH, IOLD_MONTH, IFILESTEP, IPPSTEP, ILOGSTEP
INTEGER (KIND=JPIM) :: JI
INTEGER (KIND=JPIM) :: IDATEF(22)
INTEGER (KIND=JPIM), ALLOCATABLE :: IPOSTS(:)
CHARACTER (LEN = 1) ::  CLENV

REAL(KIND=JPRD) :: ZT1, ZT2 ! jprd because of user_clock
REAL(KIND=JPRB) :: ZFILETIME, ZLOGTIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "user_clock.h"
#include "cnt3_wait.intfb.h"
#include "allfpos.intfb.h"
#include "io_serv_sync.intfb.h"
#include "sigpost.intfb.h"
#include "logdis.intfb.h"
#include "gribioflush.intfb.h"
#include "suct1.intfb.h"
#include "filedate.intfb.h"
#include "sucst.intfb.h"
#include "sufpinif.intfb.h"
#include "sufprfpbuf_clim.intfb.h"
#include "suofname.intfb.h"
#include "fpwrncf.intfb.h"
#include "dealfpos.intfb.h"
#include "su4fpos.intfb.h"

#include "fcttim.func.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPREP3',0,ZHOOK_HANDLE)

!*       0.    Setup starts
!              ------------

!*       1.    Initialize YOMCT1.
!              ------------------

CALL SUCT1(YDMODEL%YRML_DIAG%YRLDDH,YDMODEL%YRML_PHY_MF%YRARPHY)

!*       2.    Initialize monitoring
!              ---------------------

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

!*       3.    Lauch post-processing server
!              ----------------------------

IF(NFPSERVER /= 0) THEN
! IO monitoring +/- like in the model :
  IF (NPOSTS(0) == 0) THEN
    IPPSTEP=ABS(NFRPOS)+1
    ALLOCATE(IPOSTS(0:IPPSTEP))
    IPOSTS(0)=IPPSTEP
    DO JI=1,IPPSTEP
      IPOSTS(JI)=JI-1
    ENDDO
  ELSE
    IPPSTEP=ABS(NPOSTS(0))
    ALLOCATE(IPOSTS(0:IPPSTEP))
    IPOSTS(0)=IPPSTEP
    DO JI=1,IPPSTEP
      IPOSTS(JI)=ABS(NPOSTS(JI))
    ENDDO
  ENDIF
ENDIF

! - ITER =  0 : regular case : single iteration 
! - ITER =  N : N-th iteration 
! - ITER = -1 : stop now 

IF(NFPSERVER==-1) THEN
  ! Treat initial file (first iteration is 0)
  ITER =-1
ELSEIF(NFPSERVER==1) THEN
  ! Skip initial file (first iteration is 1)
  ITER =1
ELSE
  ! First iteration is 0
  ITER = 0
ENDIF

DO

  WRITE(NULOUT,*) ' '
  IF (NFPSERVER==-1) THEN
    KITER=ITER+1
  ELSEIF (NFPSERVER==1) THEN
    KITER=ITER-1
  ELSE
    KITER=ITER
  ENDIF

  ! Global Statistics (start)
  CALL GSTATS(1,0)

  ! Timing (start)
  CALL USER_CLOCK(PTOTAL_CP=ZT1)

  ! Synchronize before a new iteration :
  IF (ITER > 0) CALL MPL_BARRIER (CDSTRING='CPREP3:')
  IF(NFPSERVER==0) THEN
    ! Wait for next file; ITER is updated :
    CALL CNT3_WAIT (YFPUSERGEO,ITER)
    IF (ITER < 0) EXIT
  ELSE
    ITER=ITER+1
    IF (ITER > IPOSTS(0)) EXIT
  ENDIF

  IF (NFPSERVER == 0) THEN
    IPPSTEP=0
  ELSEIF (NFPSERVER == 1 .OR. ITER >= 1) THEN
    ! Recompute the input files names with the step stamp
    IF(NFPSERVER==1) THEN
      IPPSTEP=IPOSTS(ITER-1)
    ELSEIF(NFPSERVER==-1) THEN
      IPPSTEP=IPOSTS(ITER)
    ENDIF
    IF (NGRIBFILE==1) THEN
      IDIGITS=6
    ELSE
      IDIGITS=4
    ENDIF
    CLABEL=CFNISH(1:5)
    CALL SUOFNAME(YDMODEL%YRML_GCONF%YRRIP,KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNISH)
    IF (NGRIBFILE==1) THEN
      CLABEL=CFNIGG(1:5)
      CALL SUOFNAME(YDMODEL%YRML_GCONF%YRRIP,KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNIGG)
      CLABEL=CFNIUA(1:5)
      CALL SUOFNAME(YDMODEL%YRML_GCONF%YRRIP,KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNIUA)
    ENDIF
!   Synchronize with the outside system
    IF (MYPROC == 1) THEN
      IF (CSCRIPT_PPSERVER /= ' ') THEN
        INQUIRE(FILE=TRIM(CSCRIPT_PPSERVER),EXIST=LLEXIST)
        IF (LLEXIST) THEN
          CALL SYSTEM(TRIM(CSCRIPT_PPSERVER))
        ENDIF
      ENDIF
    ENDIF
    CALL MPL_BARRIER(CDSTRING='CPREP3:')
  ELSE ! (=> NFPSERVER==-1 and ITER==0)
    IPPSTEP=HUGE(1)
  ENDIF

  ! Time update
  IOLD_MONTH=NMM(NINDAT) 
  IF (N3DINI == 0) THEN 
    CALL FILEDATE(CDFILESH=CFNISH,CDFILEGG=CFNIGG,KUNIT=NINISH,KUDATE=NINDAT,&
     & KUSSSS=NSSSSS,KSTEP=IFILESTEP,KDATEF=IDATEF)
    INEW_MONTH=NMM(NINDAT)
    CALL SUCST(NULOUT,NINDAT,NSSSSS,NPRINTLEV)
  ELSE
    IDATEF(:)=0
    IDATEF(JD_TUN)=1
    INEW_MONTH=IOLD_MONTH
  ENDIF
  IF (LARPEGEF) THEN
  ! Possible overwrite :
    IF (L_READ_MODEL_DATE .OR. N3DINI /= 0) THEN
      IDATEF(JD_YEA)=NCCAA(NINDAT)
      IDATEF(JD_MON)=NMM(NINDAT)
      IDATEF(JD_DAY)=NDD(NINDAT)
      IDATEF(JD_HOU)=NSSSSS/3600
      IF (IDATEF(JD_FMT) > 0) THEN
        IDATEF(JD_MIN)=(NSSSSS-IDATEF(JD_HOU)*3600)/60
      ELSE
        IDATEF(JD_MIN)=0
      ENDIF
      IDATEF(JD_SEM)=NSSSSS
      ! LTIMEP0 (time for 4D-Var) is assumed in this case
      IDATEF(JD_IAN) = 1
    ENDIF
    WRITE(NULOUT,'(''POST-PROCESSING DATE ARRAY = '',I4,10(I3),100(I6))') IDATEF
  ENDIF
  ! Update climatology data under certain conditions
  IF (INEW_MONTH == IOLD_MONTH .OR. LFPMOIS) THEN
    ! Keep on the monthly climatology of the current (starting) date :
    ! For the first iteration, the input climatology may be read, anyway
    ! The output one was read in the setup, already (it should be better to move it away from the setup)
    LLUPDCLIA=(KITER==0)
    LLRESET=(KITER==0)
    LLUPDCLI=.FALSE.
  ELSE
    LLUPDCLIA=.TRUE.
    LLUPDCLI = (NFPMONTHLY==1)
  ENDIF

  ! Fine-tuned request per input file, with a selection file
  IF (NPOSTS(0) < 0 .OR. (NPOSTS(0) == 0 .AND. NFRPOS < 0)) THEN
    ZFILETIME=REAL(IPPSTEP*3600,JPRB) ! in hours
  ELSE
    ZFILETIME=REAL(IPPSTEP,JPRB) ! in step
  ENDIF
  IFILETIME=INT(ZFILETIME)

  ! Allocation/deallocation is needed when namfpc is used to control the file-dependent request
  CALL SU4FPOS(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_PHY_MF%YRPHY,YFPFIELDS,IFILETIME)

  LLCFU=YDFIELDS%YRCFU%LREACFU.AND.YDFIELDS%YRCFU%LCUMFU
  LLXFU=YDFIELDS%YRXFU%LREAXFU.AND.YDFIELDS%YRXFU%LXFU

  ! Read (and possibly preprocess) input data
  CALL SUFPINIF(YDGEOMETRY,YDMODEL,LLCFU,LLXFU,LLUPDCLIA,LLRESET,YDFIELDS)

  IF (LLUPDCLI) THEN
    ! this is the second initialization, already : the first one was in the setup
    CALL SUFPRFPBUF_CLIM(YFPUSERGEO)
  ENDIF

  ! Post-processing itself
  LLFPLAG=.FALSE.
  IF (NFPSERVER == -1 .AND. ITER == 0) THEN
    CALL ALLFPOS(YFPUSERGEO,LLFPLAG,LLCFU,LLXFU,YDGEOMETRY,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF, &
     &           YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,GFUBUF,XFUBUF,YFPFIELDS,IDATEF,ITER)
    IF (LARPEGEF) CALL FPWRNCF(YDMODEL%YRML_GCONF%YRRIP)
  ELSE
    CALL ALLFPOS(YFPUSERGEO,LLFPLAG,LLCFU,LLXFU,YDGEOMETRY,YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF, &
     &           YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,GFUBUF,XFUBUF,YFPFIELDS,IDATEF,ITER,KPPSTEP=IPPSTEP)
    IF (LARPEGEF) CALL FPWRNCF(YDMODEL%YRML_GCONF%YRRIP,KSTEP=IPPSTEP)
  ENDIF

  ! Release file-dependent request
  CALL DEALFPOS

  ! Flush Grib I/Os
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF
  ! Post signal of pp event
  CALL SIGPOST(IFILETIME)

  ! Send close signal to IO server tasks
  IF (IO_SERV_C001%LSENTFLD) THEN
    CALL IO_SERV_SYNC(IO_SERV_C001,NIO_SERV_HDR_TYPE_CLO,'close',YDRIP=YDMODEL%YRML_GCONF%YRRIP)
    IO_SERV_C001%LSENTFLD = .FALSE.
  ENDIF

  ! Timing (end)
  CALL USER_CLOCK(PTOTAL_CP=ZT2)

  ! Display log of this step
  IF (NFPSERVER == 1) THEN
    ILOGSTEP=ITER-1
  ELSEIF (NFPSERVER == -1) THEN
    ILOGSTEP=ITER+1
  ELSE
    ILOGSTEP=ITER
  ENDIF
  IF (NFPSERVER == 0) THEN
    ZLOGTIME=0._JPRB
  ELSE
    ZLOGTIME=REAL(NSSSSS,JPRB)
  ENDIF
  CALL LOGDIS(ILOGSTEP,ZLOGTIME,ZT1,ZT2,LLTIMER,LLDATER)

  ! Global statistics (end)
  CALL GSTATS(1,1)

  ! Next iteration
  IF (NFPSERVER == 0 .AND. ITER == 0) THEN
    ! Single iteration (usual case)
    EXIT
  ELSE
    WRITE(UNIT=NULOUT,FMT='('' RESTARTING IN CPREP3'')')
  ENDIF

ENDDO


IF (LHOOK) CALL DR_HOOK('CPREP3',1,ZHOOK_HANDLE)

!      -----------------------------------------------------------------

END SUBROUTINE CPREP3
