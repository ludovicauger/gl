SUBROUTINE CVARU2I

!**** *CVARU2I*    - INVERSE TRANSFORMATION OF MODEL FIELDS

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : YRLAP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : YRMP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IN, JSP

REAL(KIND=JPRB) :: ZTPS(YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSPTG(YRDIMV%NFLEVG,YRMP%NSPEC2V), ZSPSPG(YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSP(YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2I',0,ZHOOK_HANDLE)
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NVALUE=>YRLAP%NVALUE, &
 & NPSP=>YRMP%NPSP, NPTRSV=>YRMP%NPTRSV, NSPEC2V=>YRMP%NSPEC2V)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

IF (NPSP==1) ZSP=JB_STRUCT%JB_DATA%SPJB%SP
CALL TRMTOS(PSPT =JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP,&
 &          PSPTG=ZSPTG,PSPSPG=ZSPSPG)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

  CALL MXMAOP(JB_STRUCT%JB_DATA%FP2TPS(:,:,IN),1,NFLEVG+1,&
   & ZSPTG(1,JSP),1,NFLEVG,ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,NFLEVG,1)  

  ZSPTG(1:NFLEVG,JSP) = ZTPS(1:NFLEVG)
  ZSPSPG(JSP) = ZTPS(NFLEVG+1)
ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
 &          PSPT =JB_STRUCT%JB_DATA%SPJB%T,PSPSP=ZSP)
IF (NPSP==1) JB_STRUCT%JB_DATA%SPJB%SP=ZSP

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVARU2I',1,ZHOOK_HANDLE)
END SUBROUTINE CVARU2I
