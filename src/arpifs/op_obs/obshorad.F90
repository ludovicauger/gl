SUBROUTINE OBSHORAD(YDSL,KPROMB,KPROMBMP,PB1,YDG,YDGOM,YDECVAR)

!     *OBSHORAD* - Horizontal interpolation of the model variables
!                  from grid points to observation points (adjoint part)

!     Purpose.
!     -------
!        To prepare use of interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHORAD(...)

!     Explicit arguments :
!     --------------------
!            YDSL     : SL_STRUCT definition
!            KPROMB   : Length of work.
!            KPROMBMP :
!            PB1      : Interpolation buffer.
!            YDG      :
!            YDGOM    :
!            YDECVAR  :

!     Externals.
!     ---------

!     Author
!     ------
!     90-05-19 Original by D. Vasiljevic

!     Modifications
!     -------------
!     02-06-19 S.Saarinen  : CALL GETDB to get ABNOB, MAPOMM & OBSTYPE
!     02-03-27 C. Fischer  : Modified correction of compas (adapted from P Moll)
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K. Yessad (Jan 2010): revised code (first draft)
!     09-12-04 H. Hersbach : 10-m neutral wind.
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     J.Hague      21-Mar-2011 YDGOM Derived type added
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NFLEVG
USE YOMSC2   , ONLY : NFLDOBB1_TLAD
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : LELAM    
USE YOMCST   , ONLY : RPI
USE YOMECTAB , ONLY : TECVAR
USE YOMGLOBS , ONLY : TGLOBS
USE YOMGEM   , ONLY : NSTTYP
USE YOMDB
USE GOMS_MIX   , ONLY : TYPE_GOMALL
USE OBSHOR_CACHE_MIX
USE EINT_MOD , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMBMP
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDOBB1_TLAD)
TYPE(TGLOBS)      ,INTENT(INOUT) :: YDG
TYPE(TYPE_GOMALL) ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(IN)    :: YDECVAR

!    -------------------------------------------------------------------

REAL(KIND=JPRB),TARGET  :: ZBF(NFLDOBB1_TLAD,KPROMB)
REAL(KIND=JPRB) :: ZLON(KPROMB,1),ZLAT(KPROMB,1)
INTEGER(KIND=JPIM), POINTER :: IOBTYP(:),IOBNUM(:),IOBNUMA(:)

INTEGER(KIND=JPIM) :: IOBS, IOFFTS,&
 & IPT, ITS, JOBS, IRET, INFO(0),J

REAL(KIND=JPRB) :: ZINFO(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "fcobs.h"

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "mpobseqad.intfb.h"
#include "mpobseqad_unpck.intfb.h"
#include "slintad.intfb.h"

#include "openmp_obs.h"

!    --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHORAD',0,ZHOOK_HANDLE)
!    --------------------------------------------------------------------

!*       1. PRESET.
!           ------

CALL GSTATS(44,0)

ITS = YDECVAR%NTSLOTNO

CALL GSTATS(1861,0)

!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS

IOFFTS = YDG%NSTARECVAD(1,ITS)
DO JOBS=1,KPROMB
  IOBS = YDG%NGLOBKEYAD(IOFFTS+JOBS)
  ZLAT(IOBS,1) = YDG%RLATRECVAD(IOFFTS+JOBS)
  ZLON(IOBS,1) = YDG%RLONRECVAD(IOFFTS+JOBS)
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

CALL OBSHOR_CACHE_ALLOC('OBSHORAD', ITS, KPROMBMP)
CALL GSTATS(1861,1)

IF (.NOT.OBSHOR_CACHE(ITS)%PROCESSED) THEN
  IRET = 0
  CALL GETDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0,   &! Get ROBSU
   & -1, ITS, -1, -1, -1, -1)  

  IF (IRET /= KPROMBMP) THEN
    WRITE(NULERR,*) '*** Error in OBSHORAD: INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'
    WRITE(NULERR,*) 'For timeslot=',ITS,' expecting =',KPROMBMP,', but got =',IRET
    CALL ABORTDB('OBSHORAD','INCONSISTENCIES FROM GETDB',IRET)
  ENDIF

  ! Note: Group needed for Rain Assimilation

  IF (KPROMBMP > 0) THEN
    DO JOBS=1,KPROMBMP
      OBSHOR_CACHE(ITS)%OBSTYPE(JOBS) = ROBSU(JOBS, MDBOTP)
      OBSHOR_CACHE(ITS)%MAPOMM(JOBS)  = ROBSU(JOBS, MDB_MAPOMM_AT_INDEX)
      OBSHOR_CACHE(ITS)%ABNOB(JOBS)   = ROBSU(JOBS, MDB_ABNOB_AT_INDEX)
    ENDDO
  ENDIF

  CALL PUTDB('OBSHOR', 0, IRET, INFO, 0, ZINFO, 0)

  OBSHOR_CACHE(ITS)%PROCESSED = .TRUE.
ENDIF

!-- Avoid copying, because this is timecritical
IOBTYP  => OBSHOR_CACHE(ITS)%OBSTYPE
IOBNUM  => OBSHOR_CACHE(ITS)%MAPOMM
IOBNUMA => OBSHOR_CACHE(ITS)%ABNOB

!    -------------------------------------------------------------------
!*       3. TAKE INTERPOLATED VARIABLES FROM GOMU ETC.
!           ------------------------------------------

! No worries : We quarantee at least one element allocation for IOB*() in OBSHOR_CACHE_MIX !

IF(.NOT. YDG%LPREMPOBS) THEN
  CALL GSTATS(44,2)
  CALL GSTATS(94,0)
  CALL MPOBSEQAD(YDG,YDGOM,YDECVAR)
  CALL GSTATS(94,1)
  CALL GSTATS(44,3)
ENDIF

ZBF=0.0_JPRB

CALL MPOBSEQAD_UNPCK(KPROMB,IOBTYP,IOBNUM,IOBNUMA,ZBF,YDG,YDGOM,YDECVAR)

!    -------------------------------------------------------------------
!*       2.  S/L INTERPOLATOR
!            ----------------

!*      2.2   Convert u and v from geographical to model grid

IF ( NSTTYP > 1 .OR. LELAM ) THEN
  ! not yet coded.
  ! AD of part 2.2 of OBSHOR to be coded later.
  CALL ABOR1(' OBSHORAD: part 2.2 not yet coded')
ENDIF

!*      2.1   Interpolation

IF(KPROMB > 0) THEN
  IPT=NFLEVG*(3+YDGOM%NGOMGFL)+3
  CALL SLINTAD(KPROMB,YDSL,NFLDOBB1_TLAD,ZLAT,ZLON,PB1,ZBF,YDGOM)  
ENDIF

CALL GSTATS(44,1)

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('OBSHORAD',1,ZHOOK_HANDLE)
END SUBROUTINE OBSHORAD
