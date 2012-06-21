SUBROUTINE ECVARU2IAD

#ifdef DOC
!**** *ECVARU2IAD*    - INVERSE TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM T, ln Ps to P - Inverse

!**   INTERFACE.
!     ----------

!        *CALL* *ECVARU2IAD*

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

!        S. ISSARA          *CNRM/GMAP/EXT*  (based on CVARU2IAD)

!     MODIFICATIONS.
!     --------------
!        Original: 97:05:15
!        Modified: 97:11:13  A. Horanyi : phasing with ARPEGE
!        Modified: 98:07:08  C. Soci    : phasing with cy19 of ARPEGE
!        Modified: 98:12:10  C.Fischer - phasing with cy20 (mysetb -> mysetn)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSPEC2   ,NSMAX    ,NMSMAX
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMSP    , ONLY : SPT      ,SPSP
USE YOMJG    , ONLY : FP2TPS
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP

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
#include "fkstar.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECVARU2IAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

! ky: has to be changed by CALL ETRMTOS in the future!!
CALL TRMTOS(&
 & ZDUML,ZDUML,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,ZDUML3,SPSP,&
 & ZDUMG,ZDUMG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZDUMG3,ZSPSPG,&
 & 2,.FALSE.)  

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZSPTG(1:NFLEVG,JSP) = 0.0_JPRB

  ZTPS(NFLEVG+1) = ZSPSPG(JSP)
  ZSPSPG(JSP) = 0.0_JPRB

!EA     ZSPTG(1:NFLEVG,JSP) =
!EA  &    MATMUL(ZTPS(1:NFLEVG+1),FP2TPS(1:NFLEVG+1,1:NFLEVG,IN))
  CALL MXMAOP(FP2TPS(1,1,IKSTAR),NFLEVG+1,1,&
   & ZTPS,1,NFLEVG+1,ZSPTG(1,JSP),1,NFLEVG,&
   & NFLEVG,NFLEVG+1,1)  

ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

! ky: has to be changed by CALL ETRSTOM in the future!!
CALL TRSTOM(&
 & ZDUMG,ZDUMG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZDUMG3,ZSPSPG,&
 & ZDUML,ZDUML,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,ZDUML3,SPSP,&
 & 2,.FALSE.,.FALSE.)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ECVARU2IAD',1,ZHOOK_HANDLE)
END SUBROUTINE ECVARU2IAD
