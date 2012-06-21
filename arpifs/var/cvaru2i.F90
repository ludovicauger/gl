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

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2
USE YOMLAP   , ONLY : NVALUE
USE YOMSP    , ONLY : SPT      ,SPSP
USE YOMJG    , ONLY : FP2TPS
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JSP



INTERFACE
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

REAL_B :: ZTPS(NFLEVG+1)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL_B :: ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
REAL_B :: ZDUMG3(NFLEVG,NSPEC2V,1), ZDUML3(NFLSUR,NSPEC2,1)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

CALL TRMTOS(ZDUML,ZDUML,SPT,ZDUML3,SPSP,&
            &ZDUMG,ZDUMG,ZSPTG,ZDUMG3,ZSPSPG,&
            &2,.FALSE.)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))
  CALL MXMAOP(FP2TPS(1,1,IN),1,NFLEVG+1,&
   &ZSPTG(1,JSP),1,NFLEVG,ZTPS,1,NFLEVG+1,&
   &NFLEVG+1,NFLEVG,1)

  ZSPTG(1:NFLEVG,JSP) = ZTPS(1:NFLEVG)
  ZSPSPG(JSP) = ZTPS(NFLEVG+1)
ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(ZDUMG,ZDUMG,ZSPTG,ZDUMG3,ZSPSPG,&
            &ZDUML,ZDUML,SPT,ZDUML3,SPSP,&
            &2,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CVARU2I
