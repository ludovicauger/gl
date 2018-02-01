SUBROUTINE CPREP3(YDFPOS,YDGEOMETRY,YDFIELDS,YDMODEL,KITER)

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
USE YOMRIP0       , ONLY : NINDAT, NSSSSS
USE YOMOPH0       , ONLY : CFNISH, CFNIGG, CFNIUA
USE FIELDS_MOD    , ONLY : FIELDS
USE YOMFPC   , ONLY : LFPMOIS, L_READ_MODEL_DATE, LALLOFP, NFPSURFEX
USE FULLPOS       , ONLY : TFPOS
USE YOMRFPDS , ONLY : NFPMONTHLY
USE YOMWFPB       , ONLY : TFPSUW
USE YOMARG   , ONLY : NGRIBFILE, NFPSERVER, NUDATE
USE FA_MOD        , ONLY : JD_YEA, JD_MON, JD_DAY, JD_HOU, JD_MIN, JD_IAN, JD_FMT, JD_SEM, JD_TUN
USE TYPE_FPFIELDS , ONLY : TFPFIELDS, DEALLOC_FPFIELDS
USE YOMMCUF, ONLY : NCUFNR
USE MPL_MODULE    , ONLY : MPL_BARRIER

IMPLICIT NONE

TYPE(TFPOS)       ,INTENT(IN)    :: YDFPOS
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

INTEGER (KIND=JPIM) :: IDIGITS, IFPDOM
CHARACTER (LEN = 5) ::  CLABEL

LOGICAL :: LLTIMER, LLDATER, LLCFU, LLXFU, LLEXIST, LLUPDCLI, LLUPDCLIA, LLRESET, LLFPLAG,  LLFPOCEDELAY, LLFPOCE, LLUPDSUW, LLPHYS
INTEGER (KIND=JPIM) :: ITER, IFILETIME, INEW_MONTH, IOLD_MONTH, IPPSTEP, ILOGSTEP, IMMCLI
INTEGER (KIND=JPIM) :: JI
INTEGER (KIND=JPIM) :: IDATEF(22)
INTEGER (KIND=JPIM), ALLOCATABLE :: IPOSTS(:)
CHARACTER (LEN = 1) ::  CLENV

TYPE(TFPFIELDS)   :: YLFPFIELDS
TYPE(TFPSUW) :: YLFPSUW

REAL(KIND=JPRB) :: ZMCUFGP(YDGEOMETRY%YRDIM%NPROMA,YDFIELDS%YMCUF%NCUFNR,YDGEOMETRY%YRDIM%NGPBLKS)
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
#include "sp2gpmcuf.intfb.h"
#include "sufprfpds.intfb.h"
#include "sufprfpbuf_clim.intfb.h"
#include "suofname.intfb.h"
#include "fpwrncf.intfb.h"
#include "dealfpos.intfb.h"
#include "su4fpos.intfb.h"
#include "sufpsuw.intfb.h"

#include "gridfpossfx_init.h"

#include "fcttim.func.h"

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPREP3',0,ZHOOK_HANDLE)
ASSOCIATE(YDFPGEOMETRY=>YDFPOS%YFPGEOMETRY, YDFPOFN=>YDFPOS%YFPIOH%YFPOFN(:), YDFPVAB=>YDFPOS%YFPVAB, &
 & YDFPSTRUCT=>YDFPOS%YFPSTRUCT, YDFPWSTD=>YDFPOS%YFPWSTD)
ASSOCIATE(YDFPGEO_DEP=>YDFPGEOMETRY%YFPGEO_DEP, YDFPGEO=>YDFPGEOMETRY%YFPGEO, YDFPUSERGEO=>YDFPGEOMETRY%YFPUSERGEO, &
 & LFPOSHOR=>YDFPGEOMETRY%LFPOSHOR)

!*       0.    Setup starts
!              ------------

IFPDOM=SIZE(YDFPGEOMETRY%YFPUSERGEO)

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
    CALL CNT3_WAIT (ITER)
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
    CALL SUOFNAME(KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNISH)
    IF (NGRIBFILE==1) THEN
      CLABEL=CFNIGG(1:5)
      CALL SUOFNAME(KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNIGG)
      CLABEL=CFNIUA(1:5)
      CALL SUOFNAME(KSTEP=IPPSTEP,KDIGITS=IDIGITS,CDLABEL=CLABEL,CDOFNAME=CFNIUA)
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
      ! LTIMEP0 (time for 4D-Var) is assumed in this case
      IDATEF(JD_IAN) = 1
    ENDIF
    WRITE(NULOUT,'(''POST-PROCESSING DATE ARRAY = '',I4,10(I3),100(I6))') IDATEF
  ENDIF

  ! Update source climatology data under certain conditions
  IF (INEW_MONTH == IOLD_MONTH .OR. LFPMOIS) THEN
    ! Keep the monthly climatology of the current (starting) date :
    ! For the first iteration, the input climatology may be read, anyway
    LLUPDCLIA=(KITER==0)
    LLRESET=(KITER==0)
  ELSE
    LLUPDCLIA=.TRUE.
    LLRESET=.FALSE.
  ENDIF

  ! Fine-tuned request per input file, with a selection file
  IF (NPOSTS(0) < 0 .OR. (NPOSTS(0) == 0 .AND. NFRPOS < 0)) THEN
    ZFILETIME=REAL(IPPSTEP*3600,JPRB) ! in hours
  ELSE
    ZFILETIME=REAL(IPPSTEP,JPRB) ! in step
  ENDIF
  IFILETIME=INT(ZFILETIME)

  LLFPLAG=.FALSE.

  CALL SU4FPOS(YDFPOS%YFPCNT,YDGEOMETRY,YDMODEL%YRML_PHY_MF%YRPHY,YLFPFIELDS,IFILETIME,IFPDOM,YDFPUSERGEO(:)%CFPDOM, &
   & YDFPVAB,LLFPLAG)

  LLCFU=YDFIELDS%YRCFU%LREACFU.AND.YDFIELDS%YRCFU%LCUMFU
  LLXFU=YDFIELDS%YRXFU%LREAXFU.AND.YDFIELDS%YRXFU%LXFU

  ! Read (and possibly preprocess) input data
  CALL SUFPINIF(YDGEOMETRY,YDMODEL,LLCFU,LLXFU,LLUPDCLIA,LLRESET,YDFIELDS)
  ! monitoring of coupling-update frequency stays in spectral => convert to gridpoint 
  CALL SP2GPMCUF(YDGEOMETRY,ZMCUFGP,YDFIELDS%YMCUF)


  ! Update target climatology data under certain conditions
  IF (INEW_MONTH == IOLD_MONTH .OR. LFPMOIS) THEN
    ! Keep the monthly climatology of the current (starting) date :
    ! For the first iteration, the input climatology may be read, anyway
    LLUPDCLI=(KITER==0)
  ELSE
    LLUPDCLI = (NFPMONTHLY==1)
  ENDIF

  LLPHYS=YDMODEL%YRML_PHY_EC%YREPHY%LEPHYS.OR.YDMODEL%YRML_PHY_MF%YRPHY%LMPHYS

  IF (LLUPDCLI) THEN
    IF (LFPMOIS) THEN
    ! Date of the starting file (no need to change the climatology file)
      IMMCLI=NMM(NUDATE)
    ELSE
    ! Date of the model (more accurate, but needs to update the climatology file)
      IMMCLI=NMM(NINDAT)
    ENDIF
    CALL SUFPRFPDS(LLPHYS,YLFPFIELDS)
    CALL SUFPRFPBUF_CLIM(YDFPGEO,IFPDOM,IMMCLI,YDFPUSERGEO,YDFPOFN%CLI)
  ENDIF

!*       4.    SURFACE-RELATED INTERPOLATIONS WEIGHTS
!              --------------------------------------


  IF ((LLPHYS.OR.(NFPSURFEX == 2)).AND.LFPOSHOR) THEN

    LLUPDSUW=(KITER==0) ! Sea ice is not used for interpolations weights
    ! we can even assume that land mask and land-sea mask are constant => cpu savings.
    LLUPDSUW=.TRUE. ! Sea ice may be used for interpolations weights (though it is not, actually.)

    IF (LLUPDSUW) THEN

      IF (KITER > 0) THEN
        ! Release surface-related interpolations weights
        IF (ALLOCATED(YLFPSUW%WLAN12)) THEN
          DEALLOCATE(YLFPSUW%WLAN12)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WLAN12   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%WLAN04)) THEN
          DEALLOCATE(YLFPSUW%WLAN04)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WLAN04   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%WLANML)) THEN
          DEALLOCATE(YLFPSUW%WLANML)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WLANML   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%WSEA12)) THEN
          DEALLOCATE(YLFPSUW%WSEA12)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WSEA12   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%WSEA04)) THEN
          DEALLOCATE(YLFPSUW%WSEA04)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WSEA04   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%WSEAML)) THEN
          DEALLOCATE(YLFPSUW%WSEAML)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WSEAML   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%WSFXPS)) THEN
          DEALLOCATE(YLFPSUW%WSFXPS)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%WSFXPS   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%LPSLSFX)) THEN
          DEALLOCATE(YLFPSUW%LPSLSFX)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%LPSLSFX   '
          ENDIF
        ENDIF
        IF (ALLOCATED(YLFPSUW%NPSLSFX)) THEN
          DEALLOCATE(YLFPSUW%NPSLSFX)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%NPSLSFX   '
          ENDIF
        ENDIF
      ENDIF

      CALL SUFPSUW(YDFPGEOMETRY,YLFPSUW,YDFPWSTD,YDFPSTRUCT,YDGEOMETRY,YDFIELDS%YRSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)

    ENDIF

    IF (NFPSURFEX == 2) THEN
      ! The case of Surfex (retrieve input data and output masks (to be clarified one of these days, possibly ...)
      IF (KITER > 0) THEN
        ! Release surface-related interpolations weights
        IF (ALLOCATED(YLFPSUW%SFXMSK)) THEN
          DEALLOCATE(YLFPSUW%SFXMSK)
          IF (LALLOFP) THEN
            WRITE(NULOUT,9991) 'YLFPSUW%SFXMSK   '
          ENDIF
        ENDIF
      ENDIF
      CALL GRIDFPOSSFX_INIT(YDFPGEO_DEP,YDMODEL,YDFPUSERGEO,YDGEOMETRY,YDFPOFN%CSU,YLFPSUW%SFXMSK)
    ENDIF

  ENDIF

  ! Post-processing itself
  LLFPOCEDELAY=.FALSE.
  LLFPOCE=.FALSE.
  IF (NFPSERVER == -1 .AND. ITER == 0) THEN
    CALL ALLFPOS(YDFPOS,YLFPSUW,LLFPLAG,LLFPOCEDELAY,LLFPOCE,LLCFU,LLXFU,YDGEOMETRY, &
     & YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
     & YDMODEL,YDFIELDS%YRCFU%GFUBUF,YDFIELDS%YRXFU%XFUBUF,YDFIELDS%YMCUF%NCUFNR,ZMCUFGP,YLFPFIELDS,IDATEF,ITER)
    IF (LARPEGEF) CALL FPWRNCF
  ELSE
    CALL ALLFPOS(YDFPOS,YLFPSUW,LLFPLAG,LLFPOCEDELAY,LLFPOCE,LLCFU,LLXFU,YDGEOMETRY, &
     & YDFIELDS%YRGMV,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
     & YDMODEL,YDFIELDS%YRCFU%GFUBUF,YDFIELDS%YRXFU%XFUBUF,YDFIELDS%YMCUF%NCUFNR,ZMCUFGP,YLFPFIELDS,IDATEF,ITER,KPPSTEP=IPPSTEP)
    IF (LARPEGEF) CALL FPWRNCF(KSTEP=IPPSTEP)
  ENDIF

  ! Release file-dependent request
  CALL DEALLOC_FPFIELDS(YLFPFIELDS)
  CALL DEALFPOS

  ! Flush Grib I/Os
  IF (.NOT.LARPEGEF) THEN
    CALL GRIBIOFLUSH
  ENDIF
  ! Post signal of pp event
  CALL SIGPOST(IFILETIME)

  ! Send close signal to IO server tasks
  IF (IO_SERV_C001%LSENTFLD) THEN
    CALL IO_SERV_SYNC(IO_SERV_C001,NIO_SERV_HDR_TYPE_CLO,'close')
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


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPREP3',1,ZHOOK_HANDLE)

9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
!      -----------------------------------------------------------------

END SUBROUTINE CPREP3
