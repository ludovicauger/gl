SUBROUTINE DIWRGRIDUNSCRAMBLE (YDGPIL, YDGPOL)

!**** *DIWRGRIDUNSCRAMBLE*  - Reorder data after DIWRGRIDALLTOALL

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 01-01-2011


!      Modifications :
!      P.Marguinaud : 18-Jun-2012 : Cleaning
!      P.Marguinaud : 11-Sep-2012 : Refactor using IOMULTIBUF_MOD
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!------------------------------------------------------------------------- 

USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMMPEXTRA, ONLY : NGPTOTSUMBYPROC, NGPTOTBYPROC
USE YOMMP0    , ONLY : NPRCIDS, NGPSET2PE, N_REGIONS, N_REGIONS_NS 
USE YOMMP     , ONLY : YRMP
USE YOMGEM,     ONLY : YRGEM
USE IOMULTIBUF_MOD, ONLY : IOMULTIBUF,          &
                         & IOMULTIBUF_SIZE_IDX, & 
                         & IOMULTIBUF_COMP_IDX


IMPLICIT NONE

TYPE (IOMULTIBUF),   INTENT (INOUT), TARGET :: YDGPIL (:)
TYPE (IOMULTIBUF),   INTENT (INOUT), TARGET :: YDGPOL (:)

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

INTEGER (KIND=JPIM) :: IGL1, IGL2, IGLOFF, ILAST, IOFF, IRCV
INTEGER (KIND=JPIM) :: JA, JB, JGL, J
INTEGER (KIND=JPIM) :: IFLDTOT, IFLD
INTEGER (KIND=JPIM) :: IPROC
INTEGER (KIND=JPIM) :: II, JLON, ILOFF
INTEGER (KIND=JPIM) :: IYI, JYI, IYO, JYO
INTEGER (KIND=JPIM) :: IFNUMI, IFNUMO

REAL (KIND=JPRB), POINTER :: ZTMP(:)

INTEGER (KIND=JPIM), ALLOCATABLE :: IIYI (:), IJYI (:), IIYO (:), IJYO (:)

REAL (KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NLOENG=>YRGEM%NLOENG, &
 & NSTA=>YRMP%NSTA, NFRSTLAT=>YRMP%NFRSTLAT, NONL=>YRMP%NONL, &
 & NPTRFRSTLAT=>YRMP%NPTRFRSTLAT, NLSTLAT=>YRMP%NLSTLAT)
IF (LHOOK) CALL DR_HOOK('DIWRGRIDUNSCRAMBLE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL IOMULTIBUF_SIZE_IDX (YDGPIL, IFNUMI)
CALL IOMULTIBUF_SIZE_IDX (YDGPOL, IFNUMO)

IF (IFNUMI /= IFNUMO) &
  & CALL ABOR1 ('DIWRGRIDUNSCRAMBLE: FIELD NUMBER MISMATCH')

IFLDTOT = IFNUMI

ALLOCATE (IIYI (IFLDTOT), IJYI (IFLDTOT), IIYO (IFLDTOT), IJYO (IFLDTOT))

CALL IOMULTIBUF_COMP_IDX (YDGPIL, IIYI, IJYI)
CALL IOMULTIBUF_COMP_IDX (YDGPOL, IIYO, IJYO)

DO JA = 1, N_REGIONS_NS

  IGLOFF = NPTRFRSTLAT (JA)
  IGL1   = NFRSTLAT (JA)
  IGL2   = NLSTLAT (JA)
  IOFF   = 0

  IF (JA > 1) THEN
    IF (NLSTLAT (JA-1) == NFRSTLAT (JA)) THEN
      ILAST = NLSTLAT (JA-1)-1
    ELSE
      ILAST = NLSTLAT (JA-1)
    ENDIF
    DO J = NFRSTLAT (1), ILAST
      IOFF = IOFF + NLOENG (J)
    ENDDO
  ENDIF

  DO JB = 1, N_REGIONS (JA)

    IRCV  = NGPSET2PE (JA, JB)
    IPROC = NPRCIDS (IRCV)

    DO IFLD = 1, IFLDTOT

      IYI = IIYI (IFLD)
      JYI = IJYI (IFLD)

      IYO = IIYO (IFLD)
      JYO = IJYO (IFLD)

      ZTMP => YDGPIL(IYI)%P (NGPTOTSUMBYPROC(IPROC)+1:NGPTOTSUMBYPROC(IPROC)+NGPTOTBYPROC(IPROC),JYI)

      II    = 0
      ILOFF = 0
      DO JGL = IGL1, IGL2
        DO JLON = 1, NONL (IGLOFF+JGL-IGL1, JB)
          YDGPOL(IYO)%P (IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1,JYO) = ZTMP (II+JLON)
        ENDDO
        II    = II + NONL (IGLOFF+JGL-IGL1,JB)
        ILOFF = ILOFF + NLOENG (JGL)
      ENDDO
  
    ENDDO

  ENDDO
  
ENDDO

DEALLOCATE (IIYI, IJYI, IIYO, IJYO)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIWRGRIDUNSCRAMBLE',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END ASSOCIATE
END SUBROUTINE DIWRGRIDUNSCRAMBLE
