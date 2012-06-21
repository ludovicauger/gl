      SUBROUTINE CVARU2AD

!**** *CVARU2AD*    - TRANSFORMATION OF MODEL FIELDS  *ADJOINT*

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL VARIABLES FROM T, ln Ps TO P

!**   INTERFACE.
!     ----------

!        *CALL* *CVARU2AD*

!        INPUT:

!        OUTPUT:

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *CVARU2AD* - convert T, ln(Ps) to mass field P


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL 07:06:93
!      L Isaksen  06:06:95  - Reordering of spectral arrays
!      L Isaksen  05:05:96  - Adapted for Message Passing
!      E Holm     20:08:97  - Call to trmtos/trstom includes ozone
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2
      USE YOMSP    , ONLY : SPT      ,SPSP
      USE YOMMP    , ONLY : NSPEC2V

      IMPLICIT LOGICAL(L)


      INTERFACE
#include "trmtos.h"
#include "trstom.h"
      END INTERFACE

      REAL ZSPTG(NFLEVG,NSPEC2V), ZSPSPG (NSPEC2V)
      REAL ZSPG(NFLEVG,NSPEC2V)
      REAL ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)

!     ------------------------------------------------------------------

!*    1.    TRANSPOSE TEMPERATURE AND PRESSURE TO VERTICAL COLUMNS
!           ------------------------------------------------------

      IBUFLEN=MAX((NFLSUR+1)*NSPEC2,(NFLEVG+1)*NSPEC2V)

      CALL TRMTOS(ZDUML,ZDUML,SPT,ZDUML,ZDUML,SPSP,
     &            ZDUMG,ZDUMG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &            IBUFLEN,2,.FALSE.)

!*    2.    CONVERT FROM TEMPERATURE AND ln(Ps) TO P
!           ----------------------------------------

      ZSPG(:,:) = ZSPTG(:,:)
      ZSPTG(:,:) = 0.
      ZSPSPG(:) = 0.
      CALL SIGAMAD(1,NFLEVG,ZSPG,ZSPTG,ZSPSPG,NSPEC2V)

!*    3.    TRANSPOSE TEMPERATURE AND PRESSURE BACK TO LEVEL STRUCTURE
!           ----------------------------------------------------------

      CALL TRSTOM(ZDUMG,ZDUMG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &            ZDUML,ZDUML,SPT,ZDUML,ZDUML,SPSP,
     &            IBUFLEN,2,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVARU2AD
