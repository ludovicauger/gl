SUBROUTINE LATTE_STDDIS(YDGEOMETRY,YDGMV,KST,KPROF,PDT,LDCOMADH,LDCOMADV,PGMV,PB2)

!**** *LATTE_STDDIS* input for corrected SL scheme COMAD.
!                    Computation of the stretching/shrinking functions
!                    in the fluid (based on the derivative of the velocity,
!                    cf definition of the 1D divergence/deformation)
!                    Functions are stored in PB2 to be used later under CALL_SL.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LATTE_STDDIS(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST      - first element of work.
!          KPROF    - depth of work.
!          PDT      - time step 
!          LDCOMADH - COMAD for horizontal SL interpolations
!          LDCOMADV - COMAD for vertical   SL interpolations
!          PGMV     - variables at time t, only wind derivatives will be used in PGMV

!        INPUT/OUTPUT:
!          PB2      - "SLBUF2" buffer.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        Original (S.Malardel): november 2013

!     Modifications.
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     --------------

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PTRSLB2  , ONLY : YRPTRSLB2

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
LOGICAL           ,INTENT(IN)    :: LDCOMADH,LDCOMADV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2)
!     -------------------------------------------------------
INTEGER(KIND=JPIM) :: JLEV

! stretching/shrinking deformation along zonal direction
REAL(KIND=JPRB)    :: ZSTDDISU(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
! stretching/shrinking deformation along meridional direction
REAL(KIND=JPRB)    :: ZSTDDISV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
! stretching/shrinking deformation along vertical direction
REAL(KIND=JPRB)    :: ZSTDDISW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     -------------------------------------------------------

#include "gp_stddis.intfb.h"

!     -------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LATTE_STDDIS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NDIMGMV=>YDGMV%NDIMGMV, YT0=>YDGMV%YT0, &
 & MSLB2STDDISU=>YRPTRSLB2%MSLB2STDDISU, MSLB2STDDISV=>YRPTRSLB2%MSLB2STDDISV, &
 & MSLB2STDDISW=>YRPTRSLB2%MSLB2STDDISW, NFLDSLB2=>YRPTRSLB2%NFLDSLB2)
!     -------------------------------------------------------

!*       1.   Stretching functions computation

CALL GP_STDDIS(NPROMA,KST,KPROF,NFLEVG,PDT,&
 & LDCOMADH,LDCOMADV,&
 & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MDIV),&
 & ZSTDDISU,ZSTDDISV,ZSTDDISW)

!*       2.   Fill PB2 with functions

DO JLEV=1,NFLEVG
  PB2(KST:KPROF,MSLB2STDDISU+JLEV-1)=ZSTDDISU(KST:KPROF,JLEV)
  PB2(KST:KPROF,MSLB2STDDISV+JLEV-1)=ZSTDDISV(KST:KPROF,JLEV)
  PB2(KST:KPROF,MSLB2STDDISW+JLEV-1)=ZSTDDISW(KST:KPROF,JLEV)
ENDDO

!    --------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LATTE_STDDIS',1,ZHOOK_HANDLE)
END SUBROUTINE LATTE_STDDIS
