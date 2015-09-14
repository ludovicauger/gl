SUBROUTINE LADAD(YDGEOMETRY,YDGMV,KNUMB,YDSL,YDGSGEOM,YDCSGEOM,&
 & PB1,PB2,PGMVT1,PGMVT1S)

!**** *LADAD* - call ladinead
!               AD code of 2D shallow-water model.

!     Purpose.
!     --------
!           call ladinead (maintaining bit reproducibility)

!**   Interface.
!     ----------
!        *CALL* *LADAD(...)*

!        Explicit arguments :
!        --------------------
!        ASSOCIATED WITH INPUT IN LADAD:
!         KNUMB     : number of elements of arrays for which computations (I)
!                     are performed (used in message passing version).
!         YDSL      : SL_STRUCT definition.
!         YDGSGEOM  : grid point geometry.
!         YDCSGEOM  : computational sphere geometry.
!         PB1       : buffer for quantities to be interpolated.
!         PB2       : buffer for quantities at the arrival grid-point.    (O)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        George Mozdzynski  *ECMWF*

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE PTRSLB15 , ONLY : YRPTRSLB15
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS) 
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IST, IEND, IFLDX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ladinead.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LADAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & YT1=>YDGMV%YT1, &
 & MSLB1SP0=>YRPTRSLB1%MSLB1SP0, MSLB1SP9=>YRPTRSLB1%MSLB1SP9, &
 & MSLB1U0=>YRPTRSLB1%MSLB1U0, MSLB1U9=>YRPTRSLB1%MSLB1U9, &
 & MSLB1UR0=>YRPTRSLB1%MSLB1UR0, MSLB1V0=>YRPTRSLB1%MSLB1V0, &
 & MSLB1V9=>YRPTRSLB1%MSLB1V9, MSLB1VR0=>YRPTRSLB1%MSLB1VR0, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB1SP05=>YRPTRSLB15%MSLB1SP05, MSLB1SP95=>YRPTRSLB15%MSLB1SP95, &
 & MSLB1U05=>YRPTRSLB15%MSLB1U05, MSLB1U95=>YRPTRSLB15%MSLB1U95, &
 & MSLB1UR05=>YRPTRSLB15%MSLB1UR05, MSLB1V05=>YRPTRSLB15%MSLB1V05, &
 & MSLB1V95=>YRPTRSLB15%MSLB1V95, MSLB1VR05=>YRPTRSLB15%MSLB1VR05, &
 & MSLB2U15=>YRPTRSLB2%MSLB2U15, MSLB2URL=>YRPTRSLB2%MSLB2URL, &
 & MSLB2URL5=>YRPTRSLB2%MSLB2URL5, MSLB2USI=>YRPTRSLB2%MSLB2USI, &
 & MSLB2USI5=>YRPTRSLB2%MSLB2USI5, MSLB2V15=>YRPTRSLB2%MSLB2V15, &
 & MSLB2VRL=>YRPTRSLB2%MSLB2VRL, MSLB2VRL5=>YRPTRSLB2%MSLB2VRL5, &
 & MSLB2VSI=>YRPTRSLB2%MSLB2VSI, MSLB2VSI5=>YRPTRSLB2%MSLB2VSI5, &
 & NFLDSLB2=>YRPTRSLB2%NFLDSLB2)

!     ------------------------------------------------------------------

IST =1
IEND=KNUMB

IFLDX=NFLDSLB1

CALL LADINEAD(YDGEOMETRY%YRGEM,IST,IEND,YDSL,NPROMA,1,IFLDX,&
 & YDGSGEOM,YDCSGEOM,PB1,&
 & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),&
 & PB2(1,MSLB2URL)  ,PB2(1,MSLB2VRL),&
 & PB1(1,MSLB1U0) ,PB1(1,MSLB1V0),PB1(1,MSLB1SP0),&
 & PB1(1,MSLB1U9) ,PB1(1,MSLB1V9),PB1(1,MSLB1SP9),&
 & PB1(1,MSLB1UR05),PB1(1,MSLB1VR05),&
 & PB2(1,MSLB2URL5)  ,PB2(1,MSLB2VRL5),&
 & PB1(1,MSLB1U05) ,PB1(1,MSLB1V05),PB1(1,MSLB1SP05),&
 & PB1(1,MSLB1U95) ,PB1(1,MSLB1V95),PB1(1,MSLB1SP95),&
 & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),&
 & PB2(1,MSLB2USI5),PB2(1,MSLB2VSI5),&
 & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),&
 & PGMVT1S(1,YT1%MSP),&
 & PB2(1,MSLB2U15),PB2(1,MSLB2V15))  

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LADAD',1,ZHOOK_HANDLE)
END SUBROUTINE LADAD

