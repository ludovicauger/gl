SUBROUTINE CPG2LAGTL(YDGEOMETRY,YDGMV,KNUMB,YDSL,KIBL,&
 & PB1,PB2,PGMV,PGMVS,&
 & PUT1,PVT1,PSPT1)  

!**** *CPG2LAGTL* - Grid point calculations 2D lagged part .(T.L.)

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part (tangent linear).

!**   Interface.
!     ----------
!        *CALL* *CPG2LAGTL(...)*

!        Explicit arguments :
!        --------------------

!        INPUT and INPUT-OUTPUT:
!         KNUMB     : number of elements of arrays for which computations
!                     are performed (used in message passing version)
!         YDSL      : SL_STRUCT definition.
!         KASLB1    : horizontal dimension for semi-Lagrangian buffer.
!         KIBL      : index into YRCSGEOM/YRGSGEOM instances in YDGEOMETRY
!         PB1       : buffer for quantities to be interpolated.
!         PB2       : buffer for quantities at the arrival grid-point.
!         PGMV      : "t-dt" and "t" upper air GMV variables.
!         PGMVS     : "t-dt" and "t" surface GMV variables.

!        OUTPUT:
!         PUT1      : t+dt U-wind.
!         PVT1      : t+dt V-wind.
!         PSPT1     : t+dt equivalent height.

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
!      Mats Hamrud  *ECMWF*
!      Original : 92-02-01

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
! End Modifications
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LSLAG
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE PTRSLB15  , ONLY : YRPTRSLB15
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(YDSL%NASLB1,YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,1,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(YDGEOMETRY%YRDIM%NPROMA) 
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IEND, IFLDX, IST, JROF
REAL(KIND=JPRB)    :: ZDUMARR(1,1,1)
LOGICAL   :: LLLSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gptf1.intfb.h"
#include "ladinetl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG2LAGTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA,  &
 & YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA, YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP,  &
 & YDVSPLIP=>YDGEOMETRY%YRVSPLIP, &
  & YDVSLETA=>YDGEOMETRY%YRVSLETA, YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL),  &
  & YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, &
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

!*       1.    PRELIMINARY COMPUTATIONS.
!              -------------------------

IST =1
IEND=KNUMB
IF(NSTEP < NSTOP2) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

!     ------------------------------------------------------------------

!*       2.   LAGGED PART OF GRIDPOINT COMPUTATIONS
!             -------------------------------------

!*       2.1  LAGGED SEMI-LAGRANGIAN CALCULATIONS

IF(LSLAG) THEN

  IFLDX=NFLDSLB1
  CALL LADINETL(YDGEOMETRY,IST,IEND,YDSL,NPROMA,1,IFLDX,&
   & KIBL,&
   & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),&
   & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),&
   & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1SP0),&
   & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1SP9),&
   & PB1(1,MSLB1UR05),PB1(1,MSLB1VR05),&
   & PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5),&
   & PB1(1,MSLB1U05),PB1(1,MSLB1V05),PB1(1,MSLB1SP05),&
   & PB1(1,MSLB1U95),PB1(1,MSLB1V95),PB1(1,MSLB1SP95),&
   & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),&
   & PB2(1,MSLB2USI5),PB2(1,MSLB2VSI5),&
   & PUT1,PVT1,PSPT1,&
   & PB2(1,MSLB2U15),PB2(1,MSLB2V15))

ENDIF

CALL GPTF1(YDGEOMETRY,YDGMV,.TRUE.,IST,IEND,LLLSTEP,PGMV,PGMVS,ZDUMARR)
 
!*       2.4  DIVIDE BY MAP FACTOR

DO JROF=IST,IEND
  PUT1(JROF)=PUT1(JROF)/YDGSGEOM%GM(JROF)
  PVT1(JROF)=PVT1(JROF)/YDGSGEOM%GM(JROF)
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG2LAGTL',1,ZHOOK_HANDLE)
END SUBROUTINE CPG2LAGTL
