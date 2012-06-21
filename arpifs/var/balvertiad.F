      SUBROUTINE BALVERTIAD(PSPZZP)
 
!      BALVERTIAD - Recombine balanced and unbalanced fields, adjoint of inverse

 
!     Purpose. Transform from full fields to unbal div, unbal (T,ps) and
!              unbal O3, adjoint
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
!            (total Vor, unbal Div, unbal T/ps, unbal O3)
!         To model space :
!            (total Vor, total Div, total T/ps, total O3)
!         In 2 steps :
 
!       (1)     [P]tot = [A].[Vor]tot  (A=tridiag matrix for each m)
!                                      (Pt=total mass)
 
!       (2)  [T,ps]tot = [T,ps]unbal + [B].[P]tot + [C].[Div]unbal
!            [Div]tot  = [Div]unbal  + [D].[P]tot
!            [O3]tot   = [O3]unbal   + [E].[P]tot
 
!               (B,C,D,E=full vertical matrices for each n)
 
!        This routine is adjoint of step 2. Step 1 is adjointed in BALSTAT.
 
 
!     Author. Francois Bouttier *ECMWF*
!     -------
 
!     Modifications.
!     --------------
!        F. Bouttier   96-12-13 write original
!        E. Holm       97-10-01 include ozone balance
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,LSPO3
      USE YOMLAP   , ONLY : NVALUE
      USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPO3     ,SPSP
      USE YOMJG    , ONLY : STPS     ,SDIV     ,SO3
      USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "trmtos.h"
#include "trstom.h"
      END INTERFACE

      REAL,INTENT(OUT) :: PSPZZP(NFLSUR,NSPEC2)
      REAL ZIN(2*NFLEVG),ZBUF(NFLEVG)
      REAL ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZO3(NFLEVG)
      REAL ZSZPG(NFLEVG,NSPEC2V), ZSDIVG(NFLEVG,NSPEC2V)
      REAL ZSPTG(NFLEVG,NSPEC2V), ZSO3G(NFLEVG,NSPEC2V)
      REAL ZSPSPG(NSPEC2V)
      REAL ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
!     ------------------------------------------------------------------
 
!     1.    Transpose data to vertical columns
!           ----------------------------------
 
      IBUFLEN=MAX((5*NFLSUR+1)*NSPEC2,(5*NFLEVG+1)*NSPEC2V)
      ZDUML=0.
      IF (LSPO3) THEN
        CALL TRMTOS(ZDUML,SPDIV, SPT,  ZDUML,SPO3, SPSP,
     &              ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZSO3G,ZSPSPG,
     &              IBUFLEN,1,.FALSE.)
      ELSE
        CALL TRMTOS(ZDUML,SPDIV, SPT,  ZDUML,ZDUML,SPSP,
     &              ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &              IBUFLEN,1,.FALSE.)
      ENDIF
 
!     2.    Convert from full fields to P and unbalanced fields
!           ---------------------------------------------------
 
!           2.3 Ozone
 
      IF (LSPO3) THEN
        DO JSP=1,NSPEC2V
          IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
          ZO3(1:NFLEVG) = -ZSO3G(1:NFLEVG,JSP)
          CALL MXMAOP(SO3(1,1,IN),NFLEVG,1,
     &         ZO3,1,NFLEVG,ZBUF,1,NFLEVG,
     &         NFLEVG,NFLEVG,1)
          ZSZPG(1:NFLEVG,JSP) = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)
        ENDDO
      ENDIF

      DO JSP=1,NSPEC2V
        IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
 
!           2.2 (T,ps)
 
        ZTPS(1:NFLEVG) = -ZSPTG(1:NFLEVG,JSP)
        ZTPS(NFLEVG+1) = -ZSPSPG(JSP)
        CALL MXMAOP(STPS(1,1,IN),NFLEVG+1,1,
     &              ZTPS,1,NFLEVG+1,ZIN,1,2*NFLEVG,
     &              2*NFLEVG,NFLEVG+1,1)
        ZSZPG(1:NFLEVG,JSP)  = ZSZPG(1:NFLEVG,JSP) + ZIN(1:NFLEVG)
        ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)
     &                        +ZIN(NFLEVG+1:2*NFLEVG)
 
!           2.1 Divergence
 
        ZDIV(1:NFLEVG) = -ZSDIVG(1:NFLEVG,JSP)
        CALL MXMAOP(SDIV(1,1,IN),NFLEVG,1,
     &       ZDIV,1,NFLEVG,ZBUF,1,NFLEVG,
     &       NFLEVG,NFLEVG,1)
        ZSZPG(1:NFLEVG,JSP) = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)
 
      ENDDO
 
!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------
 
      IF (LSPO3) THEN
        CALL TRSTOM(ZSZPG, ZSDIVG,ZSPTG,ZDUMG,ZSO3G,ZSPSPG,
     &              PSPZZP,SPDIV, SPT,  ZDUML,SPO3, SPSP,
     &              IBUFLEN,1,.FALSE.,.FALSE.)
      ELSE
        CALL TRSTOM(ZSZPG, ZSDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,
     &              PSPZZP,SPDIV, SPT,  ZDUML,ZDUML,SPSP,
     &              IBUFLEN,1,.FALSE.,.FALSE.)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE BALVERTIAD
