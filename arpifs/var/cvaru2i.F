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

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2
      USE YOMLAP   , ONLY : NVALUE
      USE YOMSP    , ONLY : SPT      ,SPSP
      USE YOMJG    , ONLY : FP2TPS
      USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V

      IMPLICIT LOGICAL(L)


      INTERFACE
#include "trmtos.h"
#include "trstom.h"
      END INTERFACE

      REAL ZTPS(NFLEVG+1)
      REAL ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
      REAL ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)

!     ------------------------------------------------------------------

!*    1.    Transpose data to vertical columns
!           ----------------------------------

      IBUFLEN=MAX((NFLSUR+1)*NSPEC2,(NFLEVG+1)*NSPEC2V)

      CALL TRMTOS(ZDUML,ZDUML,SPT,ZDUML,ZDUML,SPSP,
     &            ZDUMG,ZDUMG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &            IBUFLEN,2,.FALSE.)

!*    2.    Convert from P to T and ln(Ps)
!           ------------------------------

      DO JSP=1,NSPEC2V
        IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))

!EA     ZTPS(1:NFLEVG+1)=
!EA  &      MATMUL(FP2TPS(1:NFLEVG+1,1:NFLEVG,IN),ZSPTG(1:NFLEVG,JSP))
        CALL MXMAOP(FP2TPS(1,1,IN),1,NFLEVG+1,
     &              ZSPTG(1,JSP),1,NFLEVG,ZTPS,1,NFLEVG+1,
     &              NFLEVG+1,NFLEVG,1)

        ZSPTG(1:NFLEVG,JSP) = ZTPS(1:NFLEVG)
        ZSPSPG(JSP) = ZTPS(NFLEVG+1)
      ENDDO

!*    3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

      CALL TRSTOM(ZDUMG,ZDUMG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &            ZDUML,ZDUML,SPT,ZDUML,ZDUML,SPSP,
     &            IBUFLEN,2,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVARU2I
