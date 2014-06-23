SUBROUTINE LADAD(KNUMB,YDSL,YDGSGEOM,YDCSGEOM,&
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
! End Modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMSC2   , ONLY : NFLDSLB1, NFLDSLB2
USE PTRSLB2  , ONLY : MSLB2URL, MSLB2VRL, MSLB2URL5, MSLB2VRL5, &
 & MSLB2USI, MSLB2VSI, MSLB2USI5, MSLB2VSI5, MSLB2U15, MSLB2V15  
USE PTRSLB1  , ONLY : MSLB1U9, MSLB1V9, MSLB1SP9, MSLB1U0, MSLB1V0, &
 & MSLB1SP0, MSLB1UR0, MSLB1VR0  
USE PTRSLB15 , ONLY : MSLB1U95, MSLB1V95, MSLB1SP95, MSLB1U05, MSLB1V05, &
 & MSLB1SP05, MSLB1UR05, MSLB1VR05  
USE YOMGMV   , ONLY : YRGMV
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDSL%NASLB1,NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YRDIM%NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGMVT1S(YRDIM%NPROMA,YRGMV%YT1%NDIMS) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IST, IEND, IFLDX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ladinead.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(YT1=>YRGMV%YT1, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NPROMA=>YRDIM%NPROMA)
IF (LHOOK) CALL DR_HOOK('LADAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IST =1
IEND=KNUMB

IFLDX=NFLDSLB1

CALL LADINEAD(IST,IEND,YDSL,NPROMA,1,IFLDX,&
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
IF (LHOOK) CALL DR_HOOK('LADAD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE LADAD

