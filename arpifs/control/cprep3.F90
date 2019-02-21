SUBROUTINE CPREP3(KITER)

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
!      R. El Khatib  04-Jun-2018 refactor suct1 against monio
!      R. El Khatib 28-Aug-2018 reorganize to support multiple fullpos objects
!     ------------------------------------------------------------------

USE PARKIND1      , ONLY : JPIM,    JPRB, JPRD
USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
USE YOMLUN        , ONLY : NULOUT, NINISH, NULNAM
USE YOMCT0        , ONLY : LSMSSIG, LARPEGEF, N3DINI, CSCRIPT_PPSERVER, NFRPOS, NPOSTS, LGRIB_API
USE YOMMP0        , ONLY : MYPROC,  NPRINTLEV, LMPOFF
USE YOMIO_SERV    , ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : NIO_SERV_HDR_TYPE_CLO
USE YOMRIP0       , ONLY : NINDAT, NSSSSS
USE YOMOPH0       , ONLY : CFNISH, CFNIGG, CFNIUA
USE YOMFPC        , ONLY : LFPMOIS, L_READ_MODEL_DATE
USE YOMARG        , ONLY : NGRIBFILE, NFPSERVER, NUDATE
USE FA_MOD        , ONLY : JD_YEA, JD_MON, JD_DAY, JD_HOU, JD_MIN, JD_IAN, JD_FMT, JD_SEM, JD_TUN
USE GEOMETRY_MOD  , ONLY : GEOMETRY, GEOMETRY_DELETE
USE MODEL_MOD     , ONLY : MODEL, MODEL_CREATE, MODEL_DELETE
USE FIELDS_MOD    , ONLY : FIELDS, FIELDS_CREATE, FIELDS_DELETE
USE VARIABLES_MOD , ONLY : VARIABLES, VARIABLES_CREATE, VARIABLES_DELETE
USE FULLPOS       , ONLY : TFPOS, TFPDATA
USE YOMFPOBJ      , ONLY : NFPOBJ, NFPCONF, CNAMELIST
USE IOSTREAM_MIX  , ONLY : YGBH
USE MPL_MODULE    , ONLY : MPL_BARRIER

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)   :: KITER

! NFPSERVER : configuration of post-processing server.
!             = 0 : disabled unless configured by an external script
!                   (filename CSCRIPT_PPSERVER, defined in namelist NAMCT0)
!                   In this case the external script should handle the input,
!                   output, climatology and events files rotation.
!             = 1 : automatic configuration :
!                   input files and output files have the same suffix (stamped
!                   by the post-processing iteration) but different prefix.
!                   The list of files is determined by the post-processing iterations
!                   (NFRPOS, NPOSTS for the number and values of iterations.
!                   NTIMEFMT is not used because it would need a time step (or another
!                   convention should be defined).
!                   The initial file (...INIT) is excluded.
!             =-1 : same as NFPSERVER=1, but the initial file (...INIT) is included. 

! abs(NPOSTS(0)) if /= 0 : number of files to be transformed, ignoring the initial one (INIT).
!                     abs(NPOSTS(i)) for i from 1 to abs(NPOSTS(0)) are the value of each iteration 
!                     If NPOSTS contains negative values then iterations are expressed in hours (????)
! NPOSTS(0) if == 0 : abs(NFRPOS) is the number of files to be transformed, ignoring the initial one (INIT).
!                     The value of each iteration is equal to the iteration index minus 1 (ex : NFRPOS=2 => i= 0 to 1).
!                     If NFRPOS is negative then then iterations are expressed in hours (????)

LOGICAL :: LLTIMER, LLDATER, LLEXIST, LLUPDCLIA, LLRESET, LLINEAR, LL

INTEGER (KIND=JPIM) :: ITER, IFILETIME, INEW_MONTH, IOLD_MONTH, IPPSTEP, IMMCLI, JI, IDIGITS, ISTEP, JO
INTEGER (KIND=JPIM) :: IDATEF(22)
INTEGER (KIND=JPIM), ALLOCATABLE :: IPOSTS(:)

CHARACTER (LEN = 5) ::  CLABEL
CHARACTER (LEN = 1) ::  CLENV
CHARACTER (LEN = 16) :: CLNAM
CHARACTER (LEN = 8) ::  CLNUL

TYPE(GEOMETRY)  :: YRGEOMETRY
TYPE(MODEL)     :: YRMODEL
TYPE(VARIABLES) :: YNLVARS
TYPE(FIELDS)    :: YRFIELDS

TYPE(TFPOS), ALLOCATABLE :: YLFPOS(:)
TYPE(TFPDATA), ALLOCATABLE :: YLFPDATA(:)

REAL(KIND=JPRB), ALLOCATABLE :: ZMCUFGP(:,:,:)
REAL(KIND=JPRB) :: ZT ! apparently dummy from model_create
REAL(KIND=JPRD) :: ZT1, ZT2 ! jprd because of user_clock
REAL(KIND=JPRB) :: ZFILETIME, ZLOGTIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "user_clock.h"
#include "cnt3_wait.intfb.h"
#include "io_serv_sync.intfb.h"
#include "sigpost.intfb.h"
#include "logdis.intfb.h"
#include "gribioflush.intfb.h"
#include "filedate.intfb.h"
#include "sucst.intfb.h"
#include "sufpinif.intfb.h"
#include "sp2gpmcuf.intfb.h"
#include "suofname.intfb.h"
#include "fpserver.intfb.h"
#include "sugeometry.intfb.h"
#include "subfpos.intfb.h"
#include "su_grib_api.intfb.h"
#include "io_serv_suiosctmpl.intfb.h"
#include "sufpobj.intfb.h"

#include "fcttim.func.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPREP3',0,ZHOOK_HANDLE)

!*       0.    Setup starts
!              ------------

!*    Setup model geometry
WRITE(NULOUT,*) '------ Set up model geometry  ----------------'
CALL SUGEOMETRY(YRGEOMETRY)

!*    Setup model
WRITE(NULOUT,*) '------ Set up model  ----------------'
LLINEAR=.FALSE.
WRITE(UNIT=CLNUL,FMT='(I8)') NULNAM
CLNAM=TRIM('fort.'//ADJUSTL(CLNUL))
CALL MODEL_CREATE(YRMODEL,YRGEOMETRY,ZT,CLNAM,LLINEAR,KGFLCONF=1)

!*    Setup model fields
WRITE(NULOUT,*) '------ Set up model fields  ----------------'
CALL VARIABLES_CREATE(YNLVARS, .FALSE.)
CALL FIELDS_CREATE(YRFIELDS,YRGEOMETRY,YRMODEL,YNLVARS)

ALLOCATE(ZMCUFGP(YRGEOMETRY%YRDIM%NPROMA,YRFIELDS%YMCUF%NCUFNR,YRGEOMETRY%YRDIM%NGPBLKS))

!*    Setup post-processor
CALL SUFPOBJ
WRITE(NULOUT,*) '------ Set up post-processing ----------------'
ALLOCATE(YLFPOS(NFPOBJ))
ALLOCATE(YLFPDATA(NFPOBJ))
DO JO=1, NFPOBJ
  CALL SUBFPOS(YLFPOS(JO),YRGEOMETRY,YRMODEL,NFPCONF(JO),CDNAM=CNAMELIST(JO))
  IF (NFPOBJ == 1) THEN
    !* Compute GRIB API templates with Fullpos geometry
    IF (NGRIBFILE==1 .OR..NOT.LARPEGEF) THEN
      IF (LGRIB_API) THEN
        WRITE(NULOUT,'('' == Full-Pos server : update GRIB API templates == '')')
        CALL SU_GRIB_API(YRGEOMETRY,YLFPOS(JO)%YFPVAB,YRMODEL%YRML_AOC%YRMCC%LMCC04,YGBH, &
         & YDFPUSERGEO=YLFPOS(JO)%YFPGEOMETRY%YFPUSERGEO(1))
      ELSE
        WRITE(NULOUT,'('' Full-Pos server Call to SU_GRIB_API switched off'')')
      ENDIF
    ENDIF
  ENDIF
ENDDO
!* Initialize the I/O server for Fullpos
IF (NFPOBJ > 0) THEN
  ! not ready for multi-objects
  WRITE(NULOUT,'('' == Full-Pos constructor : setup io server file templates == '')')
  CALL IO_SERV_SUIOSCTMPL(IO_SERV_C001,YRGEOMETRY,YDRIP=YRMODEL%YRML_GCONF%YRRIP, &
   & YDFPGEOMETRY=YLFPOS(1)%YFPGEOMETRY,YDFPOPH=YLFPOS(1)%YFPIOH%YFPOPH,KFPSAT=YRFIELDS%YRSURF%YSD_SMD%NUMFLDS)
ENDIF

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

! - ITER : iteration value
! - ITER = -1 : stop now (if NFPSERVER=0)
IF(NFPSERVER==-1) THEN
  ! Treat initial file (first iteration is 0)
  ITER =0
ELSEIF(NFPSERVER==1) THEN
  ! Skip initial file (first iteration is 1)
  ITER =1
ELSE
  ! First iteration is 0
  ITER = 0
ENDIF

DO

  WRITE(NULOUT,*) ' '
  ! Synchronize before a new iteration :
  IF(NFPSERVER==0) THEN
    KITER=ITER+1
    IF (KITER > 1) CALL MPL_BARRIER (CDSTRING='CPREP3:')
    ! Wait for next file; ITER is updated :
    CALL CNT3_WAIT (ITER)
    IF (ITER < 0) EXIT
  ELSE
    ! IO monitoring +/- like in the model :
    !NPOSTS and NFRPOS to be replaced by the envelope of all NFRFPOS and NFPOSTS
    IF (NPOSTS(0) == 0) THEN
      IPPSTEP=ABS(NFRPOS)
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
    IF (NFPSERVER==-1) THEN
      KITER=ITER+1
      ! total number of output files = IPOSTS(0)+1
      IF (KITER > IPOSTS(0)+1) EXIT
    ELSEIF (NFPSERVER==1) THEN
      KITER=ITER
      IF (KITER > IPOSTS(0)) EXIT
    ENDIF
    IF (KITER > 1) CALL MPL_BARRIER (CDSTRING='CPREP3:')
  ENDIF

  ! Global Statistics (start)
  CALL GSTATS(1,0)
  ! Timing (start)
  CALL USER_CLOCK(PTOTAL_CP=ZT1)

  IF (NFPSERVER == 0) THEN
    IPPSTEP=0
  ELSEIF (ITER > 0) THEN
    ! Recompute the input files names with the step stamp :
    IF(NFPSERVER==1) THEN
      IPPSTEP=IPOSTS(KITER)
    ELSEIF(NFPSERVER==-1) THEN
      IPPSTEP=IPOSTS(KITER-1)
    ENDIF
    DEALLOCATE(IPOSTS)
    IF (NGRIBFILE==1) THEN
      IDIGITS=6
    ELSE
      IDIGITS=4
    ENDIF
    CLABEL=CFNISH(1:5)
    CALL SUOFNAME(KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNISH)
    IF (NGRIBFILE==1) THEN
      CLABEL=CFNIGG(1:5)
      CALL SUOFNAME(KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNIGG)
      CLABEL=CFNIUA(1:5)
      CALL SUOFNAME(KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNIUA)
    ENDIF
!   Synchronize with the outside system
    IF (CSCRIPT_PPSERVER /= ' ') THEN
      IF (MYPROC == 1) THEN
        INQUIRE(FILE=TRIM(CSCRIPT_PPSERVER),EXIST=LLEXIST)
        IF (LLEXIST) THEN
          CALL SYSTEM(TRIM(CSCRIPT_PPSERVER))
        ENDIF
      ENDIF
      CALL MPL_BARRIER(CDSTRING='CPREP3:')
    ENDIF
  ELSE ! (=> NFPSERVER==-1 and ITER==0)
    IPPSTEP=HUGE(1)
    DEALLOCATE(IPOSTS)
  ENDIF
  ! Time update
  IOLD_MONTH=NMM(NINDAT) 
  IF (N3DINI == 0) THEN 
    CALL FILEDATE(CDFILESH=CFNISH,CDFILEGG=CFNIGG,KUNIT=NINISH,KUDATE=NINDAT,&
     & KUSSSS=NSSSSS,KDATEF=IDATEF)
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
      IDATEF(JD_IAN) = 1
    ENDIF
    WRITE(NULOUT,'(''POST-PROCESSING DATE ARRAY = '',I4,10(I3),100(I6))') IDATEF
  ENDIF

  IF (LFPMOIS) THEN
  ! Date of the starting file (no need to change the climatology file)
    IMMCLI=NMM(NUDATE)
  ELSE
  ! Date of the model (more accurate, but needs to update the climatology file)
    IMMCLI=NMM(NINDAT)
  ENDIF

  ! Update source/target climatology data under certain conditions
  IF (INEW_MONTH == IOLD_MONTH .OR. LFPMOIS) THEN
    ! Keep the monthly climatology of the current (starting) date :
    ! For the first iteration, the input climatology may be read, anyway
    LLUPDCLIA = (KITER==1)
    LLRESET   = (KITER==1)
  ELSE
    LLUPDCLIA = .TRUE.
    LLRESET   = .FALSE.
  ENDIF

  ! Read (and possibly preprocess) input data
  IF (LFPMOIS) THEN
    CALL SUFPINIF(YRGEOMETRY,YRMODEL,LLUPDCLIA,LLRESET,YRFIELDS,KINITMONTH=IMMCLI)
  ELSE
    CALL SUFPINIF(YRGEOMETRY,YRMODEL,LLUPDCLIA,LLRESET,YRFIELDS)
  ENDIF
  ! monitoring of coupling-update frequency stays in spectral => convert to gridpoint 
  CALL SP2GPMCUF(YRGEOMETRY,YRFIELDS%YMCUF,ZMCUFGP)

  ! Fine-tuned request per input file, with a selection file
  IF (NPOSTS(0) < 0 .OR. (NPOSTS(0) == 0 .AND. NFRPOS < 0)) THEN
    ZFILETIME=REAL(IPPSTEP*3600,JPRB) ! in hours
  ELSE
    ZFILETIME=REAL(IPPSTEP,JPRB) ! in step
  ENDIF
  IFILETIME=INT(ZFILETIME)


  DO JO=1, NFPOBJ

    ! Find if the object is active for this step : 


    IF (NFPSERVER==-1 .AND. ITER==0) THEN
      ! 'init' file is not accounted in the frequency array
      LL=.TRUE.
    ELSEIF (YLFPOS(JO)%YFPCNT%NFPOSTS(0) == 0) THEN
      ! regular action
      LL=.TRUE.
    ELSEIF (NFPSERVER == 0) THEN
      ISTEP=ABS(YLFPOS(JO)%YFPCNT%NFPOSTS(0))
      ALLOCATE(IPOSTS(0:ISTEP))
      IPOSTS(0)=ISTEP
      DO JI=1,ISTEP
        IPOSTS(JI)=ABS(YLFPOS(JO)%YFPCNT%NFPOSTS(JI))
      ENDDO
      LL=ANY(IPOSTS(:)==ITER)
      DEALLOCATE(IPOSTS)
    ELSE
      ! match the step value
      ISTEP=ABS(YLFPOS(JO)%YFPCNT%NFPOSTS(0))
      ALLOCATE(IPOSTS(0:ISTEP))
      IPOSTS(0)=ISTEP
      DO JI=1,ISTEP
        IPOSTS(JI)=ABS(YLFPOS(JO)%YFPCNT%NFPOSTS(JI))
      ENDDO
      LL=ANY(IPOSTS(:)==IPPSTEP)
      DEALLOCATE(IPOSTS)
    ENDIF

    IF (LL) THEN

      IF (NFPOBJ > 1) THEN
        ! Then, update GRIB API templates with Fullpos geometry
        IF (NGRIBFILE==1 .OR..NOT.LARPEGEF) THEN
          IF (LGRIB_API) THEN
            WRITE(NULOUT,'('' == Full-Pos server : update GRIB API templates == '')')
            CALL SU_GRIB_API(YRGEOMETRY,YLFPOS(JO)%YFPVAB,YRMODEL%YRML_AOC%YRMCC%LMCC04,YGBH, &
             & YDFPUSERGEO=YLFPOS(JO)%YFPGEOMETRY%YFPUSERGEO(1))
          ELSE
            WRITE(NULOUT,'('' Full-Pos server Call to SU_GRIB_API switched off'')')
          ENDIF
        ENDIF
      ENDIF

      ! Update source/target climatology data under certain conditions
      IF (INEW_MONTH == IOLD_MONTH .OR. LFPMOIS) THEN
        ! Keep the monthly climatology of the current (starting) date :
        ! For the first iteration, the input climatology may be read, anyway
        YLFPDATA(JO)%LFPUPDCLI  = (KITER==1)
      ELSE
        YLFPDATA(JO)%LFPUPDCLI  = (YLFPOS(JO)%YNAMFPSCI%NFPCLI > 1)
      ENDIF

      ! Post-processing itself
      IF (NFPSERVER == -1 .AND. ITER == 0) THEN
        CALL FPSERVER(YRFIELDS,ZMCUFGP,YLFPOS(JO),YLFPDATA(JO),IFILETIME,IDATEF,IMMCLI,KITER)
      ELSE
        CALL FPSERVER(YRFIELDS,ZMCUFGP,YLFPOS(JO),YLFPDATA(JO),IFILETIME,IDATEF,IMMCLI,KITER,KPPSTEP=IPPSTEP)
      ENDIF

    ENDIF

  ENDDO 

  ! Flush Grib I/Os
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF
  ! Post signal of pp event
  CALL SIGPOST(IFILETIME)

  ! Send close signal to IO server tasks
  IF (IO_SERV_C001%LSENTFLD) THEN
    CALL IO_SERV_SYNC(IO_SERV_C001,NIO_SERV_HDR_TYPE_CLO,'close',LDSTOP=.TRUE.)
    IO_SERV_C001%LSENTFLD = .FALSE.
  ENDIF

  ! Timing (end)
  CALL USER_CLOCK(PTOTAL_CP=ZT2)

  ! Display log of this step
  IF (NFPSERVER == 0) THEN
    ZLOGTIME=0._JPRB
  ELSE
    ZLOGTIME=REAL(NSSSSS,JPRB)
  ENDIF
  CALL LOGDIS(KITER,ZLOGTIME,ZT1,ZT2,LLTIMER,LLDATER)

  ! Global statistics (end)
  CALL GSTATS(1,1)

  ! Next iteration
  IF (NFPSERVER == 0 .AND. ITER == 0) THEN
    ! Single iteration (usual case)
    EXIT
  ELSE
    WRITE(UNIT=NULOUT,FMT='('' RESTARTING IN CPREP3'')')
  ENDIF

  IF (NFPSERVER /= 0) THEN
    ITER=ITER+1
  ENDIF

ENDDO

IF (.NOT.LMPOFF) THEN
  CALL VARIABLES_DELETE(YNLVARS)
  CALL FIELDS_DELETE(YRFIELDS)
  CALL GEOMETRY_DELETE(YRGEOMETRY)
  CALL MODEL_DELETE(YRMODEL)
ENDIF

IF (LHOOK) CALL DR_HOOK('CPREP3',1,ZHOOK_HANDLE)
!      -----------------------------------------------------------------

END SUBROUTINE CPREP3
