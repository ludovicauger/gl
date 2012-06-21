      SUBROUTINE BALVERTIAD(PSPZZP)

!      BALVERTIAD - Recombine balanced and unbalanced fields, adjoint

!     Purpose. transform from full fields to unbal div and unbal (T,ps),adjoint
!     --------

!     Arguments. 
!     ----------
!       Output : PSPZZP(NFLEV,NSPEC2) - balanced P values for BALSTAT

!     Externals. TRMTOS MXMAOP TRSTOM
!     ----------

!     Method. (The inversion relies on block matrix algebra)
!     -------
!       Solve statistical balance equation in spectral space
!       to convert vorticity into geopotential(P) and divergence.
!            (total = balanced + unbalanced )
!         The balance leads from correlation space :
!            (total Vor, unbal Div, unbal T/ps)
!         To model space :
!            (total Vor, total Div, total T/ps)
!         In 2 steps :

!       (1)     [P]tot = [A].[Vor]tot  (A=tridiag matrix for each m)
!                                      (Pt=total mass)

!       (2)  [T,ps]tot = [T,ps]unbal + [B].[P]tot + [C].[Div]unbal
!            [Div]tot  = [Div]unbal  + [D].[P]tot

!               (B,C,D=full vertical matrices for each n)

!        This routine is adjoint of step 2. Step 1 is adjointed in BALSTAT.


!     Author. Francois Bouttier *ECMWF*
!     -------

!     Modifications.
!     --------------
!        F. Bouttier   96-12-13 write original
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2
      USE YOMLAP   , ONLY : NVALUE
      USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPSP
      USE YOMJG    , ONLY : STPS     ,SDIV
      USE YOMMP    , ONLY : MYSETB   ,NPTRSV   ,NSPEC2V

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "trmtos.h"
#include "trstom.h"
      END INTERFACE

      REAL,INTENT(OUT) :: PSPZZP(NFLSUR,NSPEC2)
      REAL ZTPS(NFLEVG+1),ZIN(2*NFLEVG),ZDIV(NFLEVG),ZBUF(NFLEVG)
      REAL ZSZPG(NFLEVG,NSPEC2V)
      REAL ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
      REAL ZSDIVG(NFLEVG,NSPEC2V)
      REAL ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)

!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

      IBUFLEN=MAX((4*NFLSUR+1)*NSPEC2,(4*NFLEVG+1)*NSPEC2V)
      ZDUML=0.
      CALL TRMTOS(ZDUML,SPDIV,SPT,ZDUML,SPSP,
     &            ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZSPSPG,IBUFLEN,1,.FALSE.)

!     2.    Convert from P to T and ln(Ps)
!           ------------------------------

      DO JSP=1,NSPEC2V
        IN=NVALUE(JSP+NPTRSV(MYSETB)-1)

        ZTPS(1:NFLEVG) = -ZSPTG(1:NFLEVG,JSP)
        ZTPS(NFLEVG+1) = -ZSPSPG(JSP)
        CALL MXMAOP(STPS(1,1,IN),NFLEVG+1,1,
     &              ZTPS,1,NFLEVG+1,ZIN,1,2*NFLEVG,
     &              2*NFLEVG,NFLEVG+1,1)
        ZSZPG(1:NFLEVG,JSP)  = ZIN(1:NFLEVG)
        ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)
     &                                +ZIN(NFLEVG+1:2*NFLEVG)

        ZDIV(1:NFLEVG) = -ZSDIVG(1:NFLEVG,JSP)
        CALL MXMAOP(SDIV(1,1,IN),NFLEVG,1,
     &       ZDIV,1,NFLEVG,ZBUF,1,NFLEVG,
     &       NFLEVG,NFLEVG,1)
        ZSZPG(1:NFLEVG,JSP) = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)

      ENDDO

!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

      CALL TRSTOM(ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZSPSPG,
     &            PSPZZP,SPDIV,SPT,ZDUML,SPSP,IBUFLEN,1,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE BALVERTIAD
