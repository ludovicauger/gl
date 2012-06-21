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
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,NSMAX    ,NMSMAX
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMSP    , ONLY : SPT      ,SPSP     ,SPO3
USE YOMJG    , ONLY : FP2TPS
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IKSTAR, IM, IN, JSP



INTERFACE
#include "trmtos.h"
#include "trstom.h"
END INTERFACE
#include "fkstar.h"

REAL_B :: ZTPS(NFLEVG+1)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL_B :: ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
REAL_B :: ZSPO3G(NFLEVG,NSPEC2V)
!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

IBUFLEN=MAX((NFLSUR+1)*NSPEC2,(NFLEVG+1)*NSPEC2V)

CALL TRMTOS(ZDUML,ZDUML,SPT,ZDUML,SPO3,SPSP,ZDUMG,ZDUMG,&
            &ZSPTG,ZDUMG,ZSPO3G,ZSPSPG,IBUFLEN,2,.FALSE.)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZSPTG(1:NFLEVG,JSP) = _ZERO_

  ZTPS(NFLEVG+1) = ZSPSPG(JSP)
  ZSPSPG(JSP) = _ZERO_

!EA     ZSPTG(1:NFLEVG,JSP) =
!EA  &    MATMUL(ZTPS(1:NFLEVG+1),FP2TPS(1:NFLEVG+1,1:NFLEVG,IN))
  CALL MXMAOP(FP2TPS(1,1,IKSTAR),NFLEVG+1,1,&
   &ZTPS,1,NFLEVG+1,ZSPTG(1,JSP),1,NFLEVG,&
   &NFLEVG,NFLEVG+1,1)

ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(ZDUMG,ZDUMG,ZSPTG,ZDUMG,ZSPO3G,ZSPSPG,ZDUML,ZDUML,&
            &SPT,ZDUML,SPO3,SPSP,IBUFLEN,2,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ECVARU2IAD
