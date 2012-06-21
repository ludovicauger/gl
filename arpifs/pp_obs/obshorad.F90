SUBROUTINE OBSHORAD(&
 & KIBUFP1,KSTOSQN,KENOSQN,KASLB1,KPROMB,KPROMBMP,&
 & POBB1)  

!     *OBSHORAD* - Horizontal interpolation of the model variables
!                  from grid points to observation points (adjoint part)

!     Purpose.
!     -------
!        To prepare use of semi-lagrangian interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHORAD(...)

!     Explicit arguments :
!     --------------------
!            KIBUFP1  = S/L BUFFERS TABLE
!            POBB1    = S/L BUFFER

!     Externals
!     ---------
!        SLINTAD - S/L INTERPOLATOR

!     Author
!     ------
!        Drasko Vasiljevic *ECMWF*

!     Modifications
!     -------------
!     90-05-19 Original by D. Vasiljevic
!     92-12-01 JN.Thepaut  : change of name conventions.
!     92-11-03 F.Bouttier  : Process just one obs for the E.K.F.
!     94-09-18 M.Hamrud    : Multi-tasking change
!     95-09-20 H.Jarvinen  : New CMA- file format
!     95-12-07 F.Bouttier  : Add LDMVO5 option, clean Canari
!     96-12-01 M.Hamrud    : Message passing including 4D-var
!     97-05-27 F.Taillefer : Add DL and DM for the wind orientation
!     97-11-17 E.Andersson : Introduce CIW and O3
!     99-07-02 A. Horanyi  : Bug corrections for ALADIN 3DVAR in order to 
!              avoid inconsistency between direct and adjoint code
!     02-06-19 S.Saarinen  : CALL GETDB to get ABNOB, MAPOMM & OBSTYPE
!     02-03-27 C. Fischer  : Modified correction of compas (adapted from P Moll)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NFLEVG
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LELAM    
USE YOMGEM   , ONLY : NSTTYP
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMECTAB , ONLY : NTSLTOBOFF,NTSLOTNO
USE YOMMP    , ONLY : MYPROC
USE YOMGLOBS , ONLY : NSTAGLOBS,NTYPEOBS ,NSTARECVAD,RLATRECVAD,&
 & RLONRECVAD,NGLOBKEYAD  
USE YOMDB
USE YOMLUN   , ONLY :    NULERR
USE YOMOBSHORCACHE

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBUFP1(NDGSAG:NDGENG) 
INTEGER(KIND=JPIM)               :: KSTOSQN ! Argument NOT used
INTEGER(KIND=JPIM)               :: KENOSQN ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM)               :: KPROMBMP ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POBB1(KASLB1,NFLDOBB1) 
REAL(KIND=JPRB),TARGET  :: ZSL(KPROMB,8*NFLEVG+6)
REAL(KIND=JPRB),POINTER :: ZSLU    (:,:)
REAL(KIND=JPRB),POINTER :: ZSLV    (:,:)
REAL(KIND=JPRB),POINTER :: ZSLT    (:,:)
REAL(KIND=JPRB),POINTER :: ZSLQ    (:,:)
REAL(KIND=JPRB),POINTER :: ZSLO3   (:,:)
REAL(KIND=JPRB),POINTER :: ZSLSP   (:)
REAL(KIND=JPRB),POINTER :: ZSLTS   (:)
REAL(KIND=JPRB),POINTER :: ZSLWS   (:)
REAL(KIND=JPRB),POINTER :: ZSLSN   (:)
REAL(KIND=JPRB),POINTER :: ZSLZ0   (:)
REAL(KIND=JPRB),POINTER :: ZSLWL   (:)
REAL(KIND=JPRB),POINTER :: ZSLCLW  (:,:)
REAL(KIND=JPRB),POINTER :: ZSLCIW  (:,:)
REAL(KIND=JPRB),POINTER :: ZSLCC   (:,:)
REAL(KIND=JPRB) :: ZSLDL   (KPROMB)
REAL(KIND=JPRB) :: ZSLDM   (KPROMB)
REAL(KIND=JPRB) :: ZLON(KPROMB,NFLEVG),ZLAT(KPROMB,NFLEVG)
INTEGER(KIND=JPIM), POINTER :: IOBTYP(:)
INTEGER(KIND=JPIM), POINTER :: IOBNUM(:),IOBNUMA(:)

INTEGER(KIND=JPIM) :: IOBS, IOFF, IOFFTOT, IOFFTS,&
 & IPT, ITS, JLEV, JOBS, IRET, INFO(0), ICOUNT  

REAL(KIND=JPRB) :: ZDL2, ZDM2, ZEPS, ZINFO(0), ZRAY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.h"

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "mpobseqad.intfb.h"
#include "slintad.intfb.h"

#include "openmp_obs.h"

!    --------------------------------------------------------------------
!*       1. PRESET
!           ------

IF (LHOOK) CALL DR_HOOK('OBSHORAD',0,ZHOOK_HANDLE)
CALL GSTATS(44,0)

ITS = NTSLOTNO

CALL GSTATS(1861,0)
IPT = 0
ZSLU => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLV => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLT => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLQ => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLSP => ZSL(:,IPT+1)
IPT = IPT+1
ZSLO3=> ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLTS => ZSL(:,IPT+1)
IPT = IPT+1
ZSLWS => ZSL(:,IPT+1)
IPT = IPT+1
ZSLSN => ZSL(:,IPT+1)
IPT = IPT+1
ZSLZ0 => ZSL(:,IPT+1)
IPT = IPT+1
ZSLWL => ZSL(:,IPT+1)
IPT = IPT+1
ZSLCLW => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLCIW => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG
ZSLCC => ZSL(:,IPT+1:IPT+NFLEVG)
IPT = IPT+NFLEVG

!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS

IOFFTS = NSTARECVAD(1,ITS)
DO JOBS=1,KPROMB
  IOBS = NGLOBKEYAD(IOFFTS+JOBS)
  ZLAT(IOBS,1) = RLATRECVAD(IOFFTS+JOBS)
  ZLON(IOBS,1) = RLONRECVAD(IOFFTS+JOBS)
ENDDO

DO JOBS=1,KPROMB
  IF ( .NOT. LELAM) THEN
    IF (ZLON(JOBS,1) < 0.0_JPRB) THEN
      ZLON(JOBS,1) = ZLON(JOBS,1) + 2.0_JPRB*RPI
    ENDIF
    IF (ZLON(JOBS,1) >= 2.0_JPRB*RPI) THEN
      ZLON(JOBS,1) = ZLON(JOBS,1) - 2.0_JPRB*RPI
    ENDIF
  ENDIF
ENDDO

DO JLEV=2,NFLEVG
  DO JOBS=1,KPROMB
    ZLAT(JOBS,JLEV) = ZLAT(JOBS,1)
    ZLON(JOBS,JLEV) = ZLON(JOBS,1)
  ENDDO
ENDDO

IOFF = NSTAGLOBS(MYPROC,ITS)
IOFFTOT = NTSLTOBOFF(ITS)
CALL OBSHOR_CACHE_ALLOC('OBSHORAD', ITS, KPROMBMP)
CALL GSTATS(1861,1)

IF (.NOT.OBSHOR_CACHE(ITS)%PROCESSED) THEN
  IRET = 0
  CALL GSTATS(1759,0)
  CALL GETDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0,   &! Get MOBSU
   & -1, ITS, -1, -1, -1, -1)  
  CALL GSTATS(1759,1)

  IF (IRET /= KPROMBMP) THEN
    WRITE(NULERR,*) '*** Error in OBSHORAD: INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'
    WRITE(NULERR,*) 'For timeslot=',ITS,' expecting =',KPROMBMP,', but got =',IRET
    CALL ABORTDB('OBSHORAD','INCONSISTENCIES FROM GETDB',IRET)
  ENDIF

  IF (KPROMBMP > 0) THEN
    DO JOBS=1,KPROMBMP
      OBSHOR_CACHE(ITS)%OBSTYPE(JOBS) = MOBSU(JOBS, MDBOTP)
      OBSHOR_CACHE(ITS)%MAPOMM(JOBS)  = MOBSU(JOBS, MDB_MAPOMM_AT_INDEX)
      OBSHOR_CACHE(ITS)%ABNOB(JOBS)   = MOBSU(JOBS, MDB_ABNOB_AT_INDEX)
    ENDDO

    ICOUNT = COUNT(MOD(NTYPEOBS(IOFF+1:IOFF+KPROMBMP),100) &
     & /= MOBSU(1:KPROMBMP,MDBOTP))  
    IF (ICOUNT > 0) THEN
      WRITE(NULERR,*)'***ERROR IN OBSHORAD: TIMESLOT=',ITS,&
       & ' : Some NTYPEOBS(:) /= MOBSU(:,MDBOTP)'  
      CALL ABORTDB('OBSHORAD','Some NTYPEOBS(:) /= MOBSU(:,MDBOTP)',ICOUNT)
    ENDIF
  ENDIF

  CALL GSTATS(1760,0)
  CALL PUTDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0)
  CALL GSTATS(1760,1)

  OBSHOR_CACHE(ITS)%PROCESSED = .TRUE.
ENDIF

!-- Avoid copying, because this is timecritical
IOBTYP  => OBSHOR_CACHE(ITS)%OBSTYPE
IOBNUM  => OBSHOR_CACHE(ITS)%MAPOMM
IOBNUMA => OBSHOR_CACHE(ITS)%ABNOB

!    -------------------------------------------------------------------
!*       2. TAKE INTERPOLATED VARIABLES FROM GOMU ETC.
!           ------------------------------------------

! No worries : We quarantee at least one element allocation for IOB*() in YOMOBSHORCACHE !

!*      2.2  EXCHANGE OBS.EQ.

CALL GSTATS(44,2)
CALL GSTATS(94,0)
CALL MPOBSEQAD(KPROMB  ,KPROMBMP,IOBTYP,IOBNUM,IOBNUMA,&
 & ZSLU,ZSLV,ZSLT,ZSLQ,ZSLO3,&
 & ZSLCLW,ZSLCIW,ZSLCC,&
 & ZSLSP,&
 & ZSLDL,ZSLDM,&
 & ZSLTS,ZSLWS,ZSLSN,ZSLZ0,ZSLWL)  

CALL GSTATS(94,1)
CALL GSTATS(44,3)

!    -------------------------------------------------------------------
!*       3.  S/L INTERPOLATOR
!            ----------------

!*      3.1   Convert u and v from geographical to model grid

IF (NSTTYP == 2.OR.LELAM) THEN
  ZEPS=1.E-8_JPRB
  DO JOBS = 1 , KPROMB
    ZRAY=SQRT(ZSLDL(JOBS)*ZSLDL(JOBS)+ZSLDM(JOBS)*ZSLDM(JOBS))
    IF (ZRAY < ZEPS*SQRT(2.0_JPRB)) THEN
      ZSLDL(JOBS)=SIGN(ZEPS,ZSLDL(JOBS))
      ZSLDM(JOBS)=SIGN(ZEPS,ZSLDM(JOBS))
    ENDIF
    ZRAY=MAX(ZRAY,ZEPS*SQRT(2.0_JPRB))
    ZSLDL(JOBS)=ZSLDL(JOBS)/ZRAY
    ZSLDM(JOBS)=ZSLDM(JOBS)/ZRAY
  ENDDO

  DO JLEV = 1 , NFLEVG
    DO JOBS = 1 , KPROMB
      ZDL2=ZSLU(JOBS,JLEV)*ZSLDM(JOBS)+ZSLV(JOBS,JLEV)*ZSLDL(JOBS)
      ZDM2=-ZSLU(JOBS,JLEV)*ZSLDL(JOBS)+ZSLV(JOBS,JLEV)*ZSLDM(JOBS)
      ZSLU(JOBS,JLEV)=ZDL2
      ZSLV(JOBS,JLEV)=ZDM2
    ENDDO
  ENDDO
ENDIF

!*      3.2   Interpolation

CALL SLINTAD(KSTOSQN,KENOSQN,KPROMB,KIBUFP1,KASLB1,&
 & ZLAT    ,ZLON    ,POBB1   ,ZSL)  

CALL GSTATS(44,1)

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSHORAD',1,ZHOOK_HANDLE)
END SUBROUTINE OBSHORAD
