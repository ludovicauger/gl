SUBROUTINE LADAD(YDGEOMETRY,YDGMV,YDRIP,YDML_DYN,KNUMB,YDSL,KIBL,&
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
!         KIBL      : index into YRCSGEOM/YRGSGEOM  instances in YDGEOMETRY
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
! End Modifications
!     ------------------------------------------------------------------

USE MODEL_DYNAMICS_MOD , ONLY : MODEL_DYNAMICS_TYPE
USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV       , ONLY : TGMV
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE EINT_MOD     , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(MODEL_DYNAMICS_TYPE),INTENT(IN):: YDML_DYN
TYPE(TRIP)        ,INTENT(IN)    :: YDRIP
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
TYPE(SL_STRUCT)   ,INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,YDML_DYN%YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YDML_DYN%YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS) 
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IST, IEND, IFLDX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ladinead.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LADAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP,  YDHSLMER=>YDGEOMETRY%YRHSLMER, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, &
 & YDVSPLIP=>YDGEOMETRY%YRVSPLIP, &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE,  &
 & YDSTA=>YDGEOMETRY%YRSTA,  YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, YDVSLETA=>YDGEOMETRY%YRVSLETA,  &
 & YDSPGEOM=>YDGEOMETRY%YSPGEOM, YDPTRSLB1=>YDML_DYN%YRPTRSLB1, &
  & YDPTRSLB2=>YDML_DYN%YRPTRSLB2,YDPTRSLB15=>YDML_DYN%YRPTRSLB15)

ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & YT1=>YDGMV%YT1, &
 & MSLB1SP0=>YDPTRSLB1%MSLB1SP0, MSLB1SP9=>YDPTRSLB1%MSLB1SP9, &
 & MSLB1U0=>YDPTRSLB1%MSLB1U0, MSLB1U9=>YDPTRSLB1%MSLB1U9, &
 & MSLB1UR0=>YDPTRSLB1%MSLB1UR0, MSLB1V0=>YDPTRSLB1%MSLB1V0, &
 & MSLB1V9=>YDPTRSLB1%MSLB1V9, MSLB1VR0=>YDPTRSLB1%MSLB1VR0, &
 & NFLDSLB1=>YDPTRSLB1%NFLDSLB1, &
 & MSLB1SP05=>YDPTRSLB15%MSLB1SP05, MSLB1SP95=>YDPTRSLB15%MSLB1SP95, &
 & MSLB1U05=>YDPTRSLB15%MSLB1U05, MSLB1U95=>YDPTRSLB15%MSLB1U95, &
 & MSLB1UR05=>YDPTRSLB15%MSLB1UR05, MSLB1V05=>YDPTRSLB15%MSLB1V05, &
 & MSLB1V95=>YDPTRSLB15%MSLB1V95, MSLB1VR05=>YDPTRSLB15%MSLB1VR05, &
 & MSLB2U15=>YDPTRSLB2%MSLB2U15, MSLB2URL=>YDPTRSLB2%MSLB2URL, &
 & MSLB2URL5=>YDPTRSLB2%MSLB2URL5, MSLB2USI=>YDPTRSLB2%MSLB2USI, &
 & MSLB2USI5=>YDPTRSLB2%MSLB2USI5, MSLB2V15=>YDPTRSLB2%MSLB2V15, &
 & MSLB2VRL=>YDPTRSLB2%MSLB2VRL, MSLB2VRL5=>YDPTRSLB2%MSLB2VRL5, &
 & MSLB2VSI=>YDPTRSLB2%MSLB2VSI, MSLB2VSI5=>YDPTRSLB2%MSLB2VSI5, &
 & NFLDSLB2=>YDPTRSLB2%NFLDSLB2)
!     ------------------------------------------------------------------

IST =1
IEND=KNUMB

IFLDX=NFLDSLB1

CALL LADINEAD(YDGEOMETRY,YDRIP,YDML_DYN,IST,IEND,YDSL,NPROMA,1,IFLDX,&
 & KIBL,PB1,&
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

