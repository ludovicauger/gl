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
!             *MATMUL*- Fortran 90 intrinsic

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        P Courtier, E Andersson and W Heckley *ECMWF*

!     MODIFICATIONS.
!     --------------
!        Original: 07:06:93
!     E Andersson  06:07:93  - Non-separable structure functions
!     L Isaksen    06:06:95  - Reordering of spectral arrays
!     F.Veerse     13:10:95  - NFLEV/NFLSUR bug correction
!     M.Hamrud     15:12:95  - Removed NOT LNONSEP
!     L Isaksen    05:05:96  - Adapted for Message Passing
!     E Holm       20:08:97  - Call to trmtos/trstom includes ozone
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        K. Yessad     08-Feb-2005 NH in ARPEGE

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSPEC2
USE YOMLAP   , ONLY : NVALUE
USE YOMSP    , ONLY : SPT      ,SPSP
USE YOMJG    , ONLY : FP2TPS
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IN, JSP

REAL(KIND=JPRB) :: ZTPS(NFLEVG+1)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZDUMG3(NFLEVG,NSPEC2V,1), ZDUML3(NFLSUR,NSPEC2,1)

REAL(KIND=JPRB) :: ZDUML_SPD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVDAUX(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUMG_SPD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVDAUX(NFLEVG,NSPEC2V)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2I',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

CALL TRMTOS(&
 & ZDUML,ZDUML,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,ZDUML3,SPSP,&
 & ZDUMG,ZDUMG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZDUMG3,ZSPSPG,&
 & 2,.FALSE.)  

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))
  CALL MXMAOP(FP2TPS(1,1,IN),1,NFLEVG+1,&
   & ZSPTG(1,JSP),1,NFLEVG,ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,NFLEVG,1)  

  ZSPTG(1:NFLEVG,JSP) = ZTPS(1:NFLEVG)
  ZSPSPG(JSP) = ZTPS(NFLEVG+1)
ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(&
 & ZDUMG,ZDUMG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZDUMG3,ZSPSPG,&
 & ZDUML,ZDUML,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,ZDUML3,SPSP,&
 & 2,.FALSE.,.FALSE.)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVARU2I',1,ZHOOK_HANDLE)
END SUBROUTINE CVARU2I
