SUBROUTINE CVARU2IAD(YDGEOMETRY,YD_JB_STRUCT)

!**** *CVARU2I*    - INVERSE TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM T, ln Ps to P - Inverse

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU2I*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MXMAOP*- matrix multiplication

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      P Courtier, E Andersson and W Heckley *ECMWF*
!      Original: 07:06:93

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLAP   , ONLY : YRLAP
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMMP0   , ONLY : MYSETN

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)          :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) :: IN, JSP

REAL(KIND=JPRB) :: ZTPS(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSPTG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V), ZSPSPG(YDGEOMETRY%YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSP(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2IAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NVALUE=>YRLAP%NVALUE, &
 & NPSP=>YDMP%NPSP, NPTRSV=>YDMP%NPTRSV, NSPEC2V=>YDMP%NSPEC2V)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

IF (NPSP==1) ZSP=YD_JB_STRUCT%JB_DATA%SPJB%SP
CALL TRMTOS(YDGEOMETRY,PSPT =YD_JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP,&
 &          PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZSPTG(1:NFLEVG,JSP) = 0.0_JPRB

  ZTPS(NFLEVG+1) = ZSPSPG(JSP)
  ZSPSPG(JSP) = 0.0_JPRB

  CALL MXMAOP(YD_JB_STRUCT%JB_DATA%FP2TPS(:,:,IN),NFLEVG+1,1,&
   & ZTPS,1,NFLEVG+1,ZSPTG(1,JSP),1,NFLEVG,&
   & NFLEVG,NFLEVG+1,1)  

ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(YDGEOMETRY,PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 &          PSPT =YD_JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP)
IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP=ZSP

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVARU2IAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVARU2IAD
