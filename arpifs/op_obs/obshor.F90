SUBROUTINE OBSHOR(YDSL,LDMVO5,KPROMB,KPROMBMP,PB1,YDG,YDGOM,YDECVAR)

!     *OBSHOR* - Horizontal interpolation of the model variables
!                from grid points to observation points.

!     Purpose.
!     -------
!        To prepare use of interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHOR(...)

!     Explicit arguments.
!     ------------------
!            YDSL     : SL_STRUCT definition
!            LDMVO5   : LOAD GOMU5 ETC. ARRAYS IN YOMMVO WITH TRAJECTORY VALUES
!            KPROMB   : Length of work.
!            KPROMBMP :
!            PB1      : Interpolation buffer.
!            YDG      :
!            YDGOM    :
!            YDECVAR  :

!     Externals.
!     ---------

!**   AUTHOR
!     -------
!     90-05-19 Original by D. Vasiljevic

!     Modifications.
!     -------------
!     02-06-19 S.Saarinen  : CALL GETDB to get ABNOB, MAPOMM & OBSTYPE
!     08-07-04 H.Hersbach  : Add ocean current and wave Charnock
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     30-Jun-2008 J. Masek : Removed argument KIBUFP1.
!     K. Yessad (Jan 2010): revised code (first draft)
!     09-12-04 H. Hersbach : 10-m neutral wind
!     10-11-18 J. Hague    : Pass unpacking of ZBF arrays to mpobseq_pack
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     J.Hague      21-Mar-2011 YDGOM Derived type added
!     A.Geer       17-Jun-2011 Cleaned mpobseq interface
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NFLEVG
USE YOMSC2   , ONLY : NFLDOBB1
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : LELAM    ,LCANARI
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : NSTTYP
USE YOMOBS   , ONLY : LSLREJ
USE YOMECTAB , ONLY : TECVAR
USE YOMGLOBS , ONLY : TGLOBS
USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSYRCD   ,NSHSCD   ,&
 & NABSCD   ,NSHRED   ,NATSHS   ,NDRIBU   ,NTEMP    ,&
 & NLDTCD   ,NROCOB   ,NSHTCD   ,NROCSH   ,NPILOT   ,&
 & NLDPCD   ,NWPPCD   ,NSHPCD   ,NRADOH  
USE GOMS_MIX , ONLY : TYPE_GOMALL
USE YOMDB
USE OBSHOR_CACHE_MIX
USE MODULE_OBB1_MIX,ONLY : YOBB1
USE EINT_MOD , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
LOGICAL           ,INTENT(IN)    :: LDMVO5 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMBMP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1)
TYPE(TGLOBS)      ,INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(INOUT) :: YDECVAR

!    -------------------------------------------------------------------

REAL(KIND=JPRB) :: ZBF(KPROMB,NFLDOBB1)
REAL(KIND=JPRB) :: ZOBSST(KPROMB)
REAL(KIND=JPRB) :: ZLON(KPROMB),ZLAT(KPROMB)

INTEGER(KIND=JPIM) :: ICDTYP(KPROMB),ILSOBS(KPROMB),ICDRET(KPROMB)
INTEGER(KIND=JPIM), POINTER :: IOBTYP(:),IOBNUM(:),IOBNUMA(:)

INTEGER(KIND=JPIM) :: IOFFTS, ITS, JLEV, JOBS
INTEGER(KIND=JPIM) :: IRET, INFO(0)

REAL(KIND=JPRB) :: ZDL2, ZDM2, ZEPS, ZRAY, ZINFO(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "fcobs.h"
#include "qabitu.h"

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "mpobseq_pack.intfb.h"
#include "mpobseq.intfb.h"
#include "slint.intfb.h"

#include "openmp_obs.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHOR',0,ZHOOK_HANDLE)
!    --------------------------------------------------------------------

!*       1. PRESET.
!           ------

CALL GSTATS(43,0)
ITS = YDECVAR%NTSLOTNO

!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS

IOFFTS = YDG%NSTASEND(1,ITS)
DO JOBS = 1 , KPROMB
  ZLAT(JOBS) = YDG%RLATSEND(IOFFTS+JOBS)
  ZLON(JOBS) = YDG%RLONSEND(IOFFTS+JOBS)
  IF ( .NOT. LELAM ) THEN
    IF (ZLON(JOBS) < 0.0_JPRB) THEN
      ZLON(JOBS) = ZLON(JOBS) + 2.0_JPRB*RPI
    ENDIF
    IF (ZLON(JOBS) >= 2.0_JPRB*RPI) THEN
      ZLON(JOBS) = ZLON(JOBS) - 2.0_JPRB*RPI
    ENDIF
  ENDIF
  ICDTYP(JOBS) = YDG%NCHSEND(IOFFTS+JOBS)
  ICDRET(JOBS) = YDG%NRETSEND(IOFFTS+JOBS)
  ILSOBS(JOBS) = MOD(YDG%NTYPSEND(IOFFTS+JOBS),100)
ENDDO

CALL OBSHOR_CACHE_ALLOC('OBSHOR', ITS, KPROMBMP)

IF (.NOT.OBSHOR_CACHE(ITS)%PROCESSED) THEN
  IRET = 0
  CALL GSTATS(1739,0)
  CALL GETDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0,   &! Get ROBSU
   & -1, ITS, -1, -1, -1, -1)  
  CALL GSTATS(1739,1)

  IF (IRET /= KPROMBMP) THEN
    WRITE(NULERR,*) '*** Error in OBSHOR: INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'
    WRITE(NULERR,*) 'For timeslot=',ITS,' expecting =',KPROMBMP,', but got =',IRET
    CALL ABORTDB('OBSHOR','INCONSISTENCIES FROM GETDB',IRET)
  ENDIF

  ! Note: Group needed for Rain Assimilation

  IF (KPROMBMP > 0) THEN
    DO JOBS=1,KPROMBMP
      OBSHOR_CACHE(ITS)%OBSTYPE(JOBS) = ROBSU(JOBS, MDBOTP)
      OBSHOR_CACHE(ITS)%OBSGRP(JOBS)  = ROBSU(JOBS, MDB_AREATYPE_AT_HDR)
      OBSHOR_CACHE(ITS)%MAPOMM(JOBS)  = ROBSU(JOBS, MDB_MAPOMM_AT_INDEX)
      OBSHOR_CACHE(ITS)%ABNOB(JOBS)   = ROBSU(JOBS, MDB_ABNOB_AT_INDEX)
    ENDDO
  ENDIF

  CALL GSTATS(1739,0)
  CALL PUTDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0)
  CALL GSTATS(1739,1)

  OBSHOR_CACHE(ITS)%PROCESSED = .TRUE.
ENDIF

!-- Avoid copying, because this is timecritical
IOBTYP  => OBSHOR_CACHE(ITS)%OBSTYPE
IOBNUM  => OBSHOR_CACHE(ITS)%MAPOMM
IOBNUMA => OBSHOR_CACHE(ITS)%ABNOB

IF (LCANARI.AND.LSLREJ) THEN
  DO JOBS = 1,KPROMB
    IF ( ICDRET(JOBS) == 1 ) THEN
      ILSOBS(JOBS) = 2
    ELSE
      IF ( ILSOBS(JOBS) == NSYNOP ) THEN
        IF ( ICDTYP(JOBS) == NSRSCD .OR. ICDTYP(JOBS) == NATSCD .OR. &
           & ICDTYP(JOBS) == NSYRCD .OR. ICDTYP(JOBS) == NRADOH     ) THEN  
          ILSOBS(JOBS) = 1
        ELSEIF ( ICDTYP(JOBS) == NSHSCD .OR. ICDTYP(JOBS) == NABSCD .OR. &
           & ICDTYP(JOBS) == NSHRED .OR. ICDTYP(JOBS) == NATSHS     ) THEN  
          ILSOBS(JOBS) = 0
        ENDIF
      ELSEIF ( ILSOBS(JOBS) == NDRIBU ) THEN
        ILSOBS(JOBS) = 0
      ELSEIF ( ILSOBS(JOBS) == NTEMP ) THEN
        IF ( ICDTYP(JOBS) == NLDTCD .OR. ICDTYP(JOBS) == NROCOB ) THEN
          ILSOBS(JOBS) = 1
        ELSEIF ( ICDTYP(JOBS) == NSHTCD .OR. ICDTYP(JOBS) == NROCSH ) THEN
          ILSOBS(JOBS) = 0
        ENDIF
      ELSEIF ( ILSOBS(JOBS) == NPILOT ) THEN
        IF ( ICDTYP(JOBS) == NLDPCD .OR. ICDTYP(JOBS) == NWPPCD ) THEN
          ILSOBS(JOBS) = 1
        ELSEIF ( ICDTYP(JOBS) == NSHPCD ) THEN
          ILSOBS(JOBS) = 0
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDIF

!    -------------------------------------------------------------------
!*       2. S/L INTERPOLATOR.
!           ----------------

!*       2.1  Interpolation

ZOBSST(:)=0.0_JPRB
CALL SLINT(KPROMB,YDSL,ILSOBS,ZLAT,ZLON,PB1,ZBF,ZOBSST)

!*       2.2  Convert u and v in geographical axes

IF ( NSTTYP > 1 .OR. LELAM ) THEN
  ZEPS=1.E-8_JPRB
  DO JOBS = 1 , KPROMB
    ZRAY=SQRT(ZBF(JOBS,YOBB1%MPTRDL)*ZBF(JOBS,YOBB1%MPTRDL) &
     & +ZBF(JOBS,YOBB1%MPTRDM)*ZBF(JOBS,YOBB1%MPTRDM))
    IF (ZRAY < ZEPS*SQRT(2.0_JPRB)) THEN
      ZBF(JOBS,YOBB1%MPTRDL)=SIGN(ZEPS,ZBF(JOBS,YOBB1%MPTRDL))
      ZBF(JOBS,YOBB1%MPTRDM)=SIGN(ZEPS,ZBF(JOBS,YOBB1%MPTRDM))
    ENDIF
    ZRAY=MAX(ZRAY,ZEPS*SQRT(2.0_JPRB))
    ZBF(JOBS,YOBB1%MPTRDL)=ZBF(JOBS,YOBB1%MPTRDL)/ZRAY
    ZBF(JOBS,YOBB1%MPTRDM)=ZBF(JOBS,YOBB1%MPTRDM)/ZRAY
  ENDDO
  DO JLEV = 1 , NFLEVG
    DO JOBS = 1 , KPROMB
      ZDL2=ZBF(JOBS,YOBB1%MPTRU+JLEV-1)*ZBF(JOBS,YOBB1%MPTRDM) &
       & -ZBF(JOBS,YOBB1%MPTRV+JLEV-1)*ZBF(JOBS,YOBB1%MPTRDL)
      ZDM2=ZBF(JOBS,YOBB1%MPTRU+JLEV-1)*ZBF(JOBS,YOBB1%MPTRDL) &
       & +ZBF(JOBS,YOBB1%MPTRV+JLEV-1)*ZBF(JOBS,YOBB1%MPTRDM)
      ZBF(JOBS,YOBB1%MPTRU+JLEV-1)=ZDL2
      ZBF(JOBS,YOBB1%MPTRV+JLEV-1)=ZDM2
    ENDDO
  ENDDO
ENDIF

!    -------------------------------------------------------------------
!*        3. INSERT INTERPOLATED VARIABLES IN GOMU ETC.
!            ------------------------------------------

! No worries : We quarantee at least one element allocation for IOB*() in OBSHOR_CACHE_MIX !
CALL MPOBSEQ_PACK(KPROMB,KPROMBMP,IOBTYP,IOBNUM,IOBNUMA,LDMVO5,&
 & ZBF,ZOBSST,YDG,YDGOM,YDECVAR)
CALL GSTATS(43,1)
IF(.NOT. YDG%LPREMPOBS) THEN
  CALL GSTATS(93,0)
  CALL MPOBSEQ(LDMVO5, YDGOM, YDECVAR)
  CALL GSTATS(93,1)
ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHOR',1,ZHOOK_HANDLE)
END SUBROUTINE OBSHOR
