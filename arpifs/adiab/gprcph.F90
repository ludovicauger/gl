SUBROUTINE GPRCPH(YDGEOMETRY,KST,KEND,PKAPF,PKAPH)

! GPRCPH - Computation of half level Kap=R/Cp from full level values.

! Purpose
! -------
!   Computation of half level Kap=R/Cp from full level values.

! Interface
! ---------
!   INPUT:
!    YDGEOMETRY     : structure containing geometry
!    KST            : start of work.
!    KEND           : end of work.
!    PKAPF          : full level kap=R/Cp.

!   OUTPUT:
!    PKAPH          : half level kap=R/Cp.

! Externals
! ---------

! Method
! ------

! Reference
! ---------

! Author
! ------
!   K. YESSAD (MF/CNRM/GMAP).
!   Original: March 2017

! Modifications
! -------------
! -----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK

! -----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)          ,INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KST
INTEGER(KIND=JPIM)      ,INTENT(IN)    :: KEND
REAL(KIND=JPRB)         ,INTENT(IN)    :: PKAPF(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)         ,INTENT(OUT)   :: PKAPH(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)

! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPRCPH',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,NPROMA=>YDGEOMETRY%YRDIM%NPROMA)

! -----------------------------------------------------------------------------

!*     1. HALF LEVEL Kap.
!      ------------------

DO JLEV=1,NFLEVG-1
  DO JROF=KST,KEND
    PKAPH(JROF,JLEV)=0.5_JPRB*(PKAPF(JROF,JLEV)+PKAPF(JROF,JLEV+1))
  ENDDO
ENDDO
DO JROF=KST,KEND
  PKAPH(JROF,0)=PKAPF(JROF,1)
  PKAPH(JROF,NFLEVG)=PKAPF(JROF,NFLEVG)
ENDDO

! -----------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPRCPH',1,ZHOOK_HANDLE)
END SUBROUTINE GPRCPH

