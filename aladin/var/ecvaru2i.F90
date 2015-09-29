SUBROUTINE ECVARU2I(YDGEOMETRY)

!**** *ECVARU2I*    - INVERSE TRANSFORMATION OF MODEL FIELDS

!     PURPOSE.
!     --------

!        TRANSFORM FROM T, ln Ps to P - Inverse

!**   INTERFACE.
!     ----------

!        *CALL* *ECVARU2I*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MATMUL*- Fortran 90 intrinsic

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      S. ISSARA         *CNRM/GMAP/EXT*   (based on CVARU2I)
!      Original: 97:05:15

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Janousek: 2005-05-20 TRMTOS,TRSTOM call with all agrs optional
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!                               O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLAP   , ONLY : YRLAP 
USE YEMLAP   , ONLY : YRLEP
USE YOMJG    , ONLY : JB_STRUCT  ! FP2TPS, JB_DATA%SPJB
USE YOMMP0    , ONLY : MYSETN
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP

REAL(KIND=JPRB) :: ZTPS(YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSPTG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V), ZSPSPG(YDGEOMETRY%YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSP(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "fkstar.func.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECVARU2I',0,ZHOOK_HANDLE)

ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, &
 & NPSP=>YDGEOMETRY%YRMP%NPSP, NSPEC2V=>YDGEOMETRY%YRMP%NSPEC2V, NPTRSV=>YDGEOMETRY%YRMP%NPTRSV)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

IF (NPSP==1) ZSP=JB_STRUCT%JB_DATA%SPJB%SP
CALL TRMTOS(&
 & YDGEOMETRY,PSPT=JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP,&
 & PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=YRLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YRLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!EA     ZTPS(1:NFLEVG+1)=
!EA  &  MATMUL(JB_STRUCT%JB_DATA%FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))
  CALL MXMAOP(JB_STRUCT%JB_DATA%FP2TPS(:,:,IKSTAR),1,NFLEVG+1,&
   & ZSPTG(1,JSP),1,NFLEVG,ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,NFLEVG,1)  

  ZSPTG(1:NFLEVG,JSP) = ZTPS(1:NFLEVG)
  ZSPSPG(JSP) = ZTPS(NFLEVG+1)
ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(&
 & YDGEOMETRY,PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 & PSPT=JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP)

IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP=ZSP

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECVARU2I',1,ZHOOK_HANDLE)
END SUBROUTINE ECVARU2I
