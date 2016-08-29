SUBROUTINE CPG2LAG(YDGEOMETRY,YDGMV,KNUMB,YDSL,KIBL,&
 & PB1,PB2,PGMV,PGMVS,&
 & PUT1,PVT1,PSPT1)  

!**** *CPG2LAG* - Grid point calculations 2D lagged part .

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPG2LAG(...)*

!        Explicit arguments :
!        --------------------

!        INPUT and INPUT-OUTPUT:
!         KNUMB     : number of elements of arrays for which computations
!                     are performed (used in message passing version)
!         YDSL      : SL_STRUCT definition.
!         KASLB1    : horizontal dimension for semi-Lagrangian buffer.
!         KIBL      : index into YRGSGEOM/YRCSGEOM instances in YDGEOMETRY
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
!      01-Oct-2003 M. Hamrud   CY28 Cleaning
!      30-Jul-2008 J. Masek    Dataflow for new SLHD interpolators.
!      G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TCSGEOM
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
! End Modifications
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LSLAG
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE EINT_MOD , ONLY : SL_STRUCT

!-------------------------------------------------------------------------------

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
#include "ladine.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG2LAG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDVSPLIP=>YDGEOMETRY%YRVSPLIP,  &
 & YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDSTA=>YDGEOMETRY%YRSTA,  &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, YDLAP=>YDGEOMETRY%YRLAP, &
  & YDVSLETA=>YDGEOMETRY%YRVSLETA, YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL),  &
  & YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, &
 & MSLB1SP0=>YRPTRSLB1%MSLB1SP0, MSLB1SP9=>YRPTRSLB1%MSLB1SP9, &
 & MSLB1U0=>YRPTRSLB1%MSLB1U0, MSLB1U9=>YRPTRSLB1%MSLB1U9, &
 & MSLB1UR0=>YRPTRSLB1%MSLB1UR0, MSLB1V0=>YRPTRSLB1%MSLB1V0, &
 & MSLB1V9=>YRPTRSLB1%MSLB1V9, MSLB1VR0=>YRPTRSLB1%MSLB1VR0, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB2URL=>YRPTRSLB2%MSLB2URL, MSLB2USI=>YRPTRSLB2%MSLB2USI, &
 & MSLB2VRL=>YRPTRSLB2%MSLB2VRL, MSLB2VSI=>YRPTRSLB2%MSLB2VSI, &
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
  CALL LADINE(YDGEOMETRY,IST,IEND,YDSL,NPROMA,1,IFLDX,&
   & KIBL,&
   & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),&
   & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),&
   & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1SP0),&
   & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1SP9),&
   & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),&
   & PUT1,PVT1,PSPT1)

ENDIF

CALL GPTF1(YDGEOMETRY,YDGMV,.TRUE.,IST,IEND,LLLSTEP,PGMV,PGMVS,ZDUMARR)
 
!*       2.4  DIVIDE BY MAP FACTOR

DO JROF=IST,IEND
  PUT1(JROF)=PUT1(JROF)/YDGSGEOM%GM(JROF)
  PVT1(JROF)=PVT1(JROF)/YDGSGEOM%GM(JROF)
ENDDO

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG2LAG',1,ZHOOK_HANDLE)
END SUBROUTINE CPG2LAG
