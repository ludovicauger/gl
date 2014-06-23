SUBROUTINE TRMFIXERS(LD_CALL_SL,KL0,PLSCAW,PB1,YDSL,PGMVS,PGMVT1S,PGFL, &
  &                  PGFLT1,PEXTRADYN)
!
!     Purpose.   INTERFACE SUBROUTINE FOR MASS FIXERS
!     --------   
!
!*   Interface.
!     ----------
!
!        *CALL* *TRMFIXERS(...)*
!
!     Explicit arguments :
!     --------------------
!
!
!!     INPUT:
!     -------------
!        LD_CALL_SL  : true if CALL_SL() subroutine has been called
!        KL0         : indices of the four western points of the 16 point
!                      interpolation grid
!        PLSCAW      : linear weights (distances) for interpolations.
!        PB1         : field to be interpolated
!        YDSL        : SL_STRUCT definition
!        PGMVS       : surface GMV variables at t and t-dt.
!        PGMVT1S     : surface GMV variables at t +dt 
!        PGFL        : GFL variables buffer t0 t1
!
!     OUTPUT:
!     -------
!        PGFLT1       : GFL variables buffer t + dt
!        PEXTRADYN    : mass fixer diagnostics (correction field)
!
!        Implicit arguments :  None.
!        --------------------
!
!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Michail Diamantakis   *ECMWF*

! Modifications
! -------------
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV   , ONLY : YRGMV
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSC2   , ONLY : NFLDSLB1
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMDPHY  , ONLY : YRDPHY
USE INTDYNSL_MOD,ONLY : YYTLSCAW

! ----------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,           INTENT(IN) :: LD_CALL_SL
INTEGER(KIND=JPIM),INTENT(IN) :: KL0(YRDIM%NPROMA,YRDIMV%NFLEVG,0:3,YRDIM%NGPBLKS)
TYPE(SL_STRUCT)   ,INTENT(IN) :: YDSL
REAL(KIND=JPRB)   ,INTENT(IN) :: PLSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTLSCAW%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(IN) :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN) :: PGMVS(YRDIM%NPROMA,YRGMV%NDIMGMVS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN) :: PGMVT1S(YRDIM%NPROMA,YRGMV%YT1%NDIMS,YRDIM%NGPBLKS) 
REAL(KIND=JPRB)   ,INTENT(IN) :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PEXTRADYN(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDPHY%NVEXTRDYN,YRDIM%NGPBLKS)

! ----------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "negfixer.intfb.h"
#include "qmfixer.intfb.h"
#include "qmfixer2.intfb.h"
#include "jmgfixer.intfb.h"
#include "tracmf.intfb.h"

ASSOCIATE(YT1=>YRGMV%YT1, &
 & NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEN=>YRDIMV%NFLEN, NFLSA=>YRDIMV%NFLSA, &
 & NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & LADVNEGFIX=>YGFL%LADVNEGFIX, LTRCMFMG=>YGFL%LTRCMFMG, &
 & LTRCMFPR=>YGFL%LTRCMFPR, LTRCMFIX=>YGFL%LTRCMFIX, YCOMP=>YGFL%YCOMP, &
 & LTRCMFBC=>YGFL%LTRCMFBC)
IF (LHOOK) CALL DR_HOOK('TRMFIXERS',0,ZHOOK_HANDLE)
! ----------------------------------------------------------------------------

! Apply simple negative fixer if required 
IF (LADVNEGFIX) CALL NEGFIXER(KL0,PB1,YDSL,PGMVS,PGMVT1S,PGFL,PGFLT1)

IF (LTRCMFIX) THEN
  IF (LTRCMFBC) THEN
    ! Bermejo-Conde mass fixer
    IF (.NOT.LD_CALL_SL) THEN
      CALL ABOR1(' TRMFIXERS: QMFIXER requires output of CALL_SL!')
    ENDIF
    CALL QMFIXER(KL0,PLSCAW,PB1,YDSL,PGMVS,PGMVT1S,PGFL,PGFLT1,PEXTRADYN)
  ELSEIF (LTRCMFPR) THEN
    ! Priestley mass fixer
    IF (.NOT.LD_CALL_SL) THEN
      CALL ABOR1(' TRMFIXERS: QMFIXER2 requires output of CALL_SL!')
    ENDIF
    CALL QMFIXER2(KL0,PLSCAW,PB1,YDSL,PGMVS,PGMVT1S,PGFL,PGFLT1,PEXTRADYN)
  ELSEIF (LTRCMFMG) THEN
    ! Mc Gregor's mass fixer
    IF (.NOT.LD_CALL_SL) THEN
      CALL ABOR1(' TRMFIXERS: JMGFIXER requires output of CALL_SL!')
    ENDIF
    CALL JMGFIXER(KL0,PB1,YDSL,PGMVS,PGMVT1S,PGFL,PGFLT1,PEXTRADYN)
  ELSE
    ! proportional, additive mass fixers
    CALL TRACMF (PGMVS, PGMVT1S, PGFL, PGFLT1 )
  ENDIF
ENDIF

!* END PART FOR  TRMFIXERS

! ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('TRMFIXERS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE TRMFIXERS
