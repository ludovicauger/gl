SUBROUTINE OBSHORTL(YDSL,LDMVO5,KPROMB,KPROMBMP,PB1,YDG,YDGOM,YDECVAR)

!     *OBSHORTL* - Horizontal interpolation of the model variables
!                from grid points to observation points.

!     Purpose.
!     -------
!        To prepare use of interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHORTL(...)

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
!     G.Mozdzynski (Jan 2011)

!     Modifications.
!     -------------
!    G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!    J.Hague      21-Mar-2011 YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NFLEVG
USE YOMSC2   , ONLY : NFLDOBB1_TLAD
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
USE EINT_MOD , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
LOGICAL           ,INTENT(IN)    :: LDMVO5 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMBMP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1_TLAD)
TYPE(TGLOBS)      ,INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(IN)    :: YDECVAR

!    -------------------------------------------------------------------

REAL(KIND=JPRB) :: ZBF(KPROMB,NFLDOBB1_TLAD)
REAL(KIND=JPRB) :: ZOBSST(KPROMB)
REAL(KIND=JPRB) :: ZLON(KPROMB),ZLAT(KPROMB)

INTEGER(KIND=JPIM) :: ICDTYP(KPROMB),ILSOBS(KPROMB),ICDRET(KPROMB)
INTEGER(KIND=JPIM), POINTER :: IOBTYP(:),IOBNUM(:),IOBNUMA(:)

INTEGER(KIND=JPIM) :: IOFFTS, ITS, JOBS
INTEGER(KIND=JPIM) :: IRET, INFO(0)

REAL(KIND=JPRB) :: ZINFO(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "fcobs.h"
#include "qabitu.h"

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "mpobseqtl_pack.intfb.h"
#include "mpobseqtl.intfb.h"
#include "slinttl.intfb.h"

#include "openmp_obs.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHORTL',0,ZHOOK_HANDLE)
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
!ZBF=0.0_JPRB
CALL SLINTTL(KPROMB,YDSL,ZLAT,ZLON,PB1,ZBF)

!*       2.2  Convert u and v in geographical axes

IF ( NSTTYP > 1 .OR. LELAM ) THEN
  ! not yet coded.
  ! TL of part 2.2 of OBSHOR to be coded later.
  CALL ABOR1(' OBSHORTL: part 2.2 not yet coded')
ENDIF

!    -------------------------------------------------------------------
!*        3. INSERT INTERPOLATED VARIABLES IN GOMU ETC.
!            ------------------------------------------

! No worries : We quarantee at least one element allocation for IOB*() in OBSHOR_CACHE_MIX !
CALL MPOBSEQTL_PACK(KPROMB,KPROMBMP,IOBTYP,IOBNUM,IOBNUMA,LDMVO5,&
 & ZBF,ZOBSST,YDG,YDGOM,YDECVAR)
CALL GSTATS(43,1)
IF(.NOT. YDG%LPREMPOBS) THEN
  CALL GSTATS(93,0)
  CALL MPOBSEQTL(LDMVO5,YDGOM%YUA,YDGOM%YS,YDGOM%YUA_2D,YDGOM%YS_2D,YDG,YDGOM,YDECVAR)
  CALL GSTATS(93,1)
ENDIF

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHORTL',1,ZHOOK_HANDLE)
END SUBROUTINE OBSHORTL
