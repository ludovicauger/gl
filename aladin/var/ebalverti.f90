      SUBROUTINE EBALVERTI(PSPZZP)

!      EBALVERTI - Recombine balanced and unbalanced fields, inverse

!     Purpose. transform from full fields to unbal div and unbal (T,ps)
!     --------

!     Arguments. 
!     ----------
!        Input : PSPZZP(NFLEV,NSPEC2) - balanced P values from EBALSTAT

!     Externals. TRMTOS MXMAOP TRSTOM
!     ----------

!     Method.   (The inversion relies on block matrix algebra)
!     -------
!       Solve statistical balance equation in spectral space
!       to convert vorticity into geopotential(P), divergence and spec. hum. 
!            (total = balanced + unbalanced )
!         The balance leads from correlation space :
!            (total Vor, unbal Div, unbal T/ps, unbal q)
!         To model space :
!            (total Vor, total Div, total T/ps, total q)
!         In 2 steps :

!       (1)     [P]tot = [A].[Vor]tot  (A=diag matrix for each m)
!                                      (Pt=total mass)

!       (2)  [T,ps]tot = [T,ps]unbal + [B].[P]tot + [C].[Div]unbal
!            [Div]tot  = [Div]unbal  + [D].[P]tot
!            [q]tot  = [q]unbal + [E].[P]tot + [F].[Div]unbal + [G].[T,ps]unbal

!               (B,C,D,E,F,G=full vertical matrices for each n)

!        This routine solves step 2. Step 1 is solved in EBALSTAT.


!     Author. Maria SIROKA (based on balverti, ecvaru2i + L. Berre's
!     -------               documentation)

!     Modifications.
!     --------------
!        Original : 98-04-20 M. Siroka           
!        Modified : 98-06-22 M. Siroka : change call of TRMTOS, TRSTOM
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2  ,
     &                      NSMAX    ,NMSMAX
      USE YOMLAP   , ONLY : NVALUE
      USE YEMLAP   , ONLY : MVALUE
      USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPSP    ,SPQ
      USE YOMJG    , ONLY : STPS     ,SDIV     ,SHUM
      USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V

      IMPLICIT LOGICAL(L)

      INTERFACE
#include "trmtos.h"
#include "trstom.h"
      END INTERFACE
#include "fkstar.h"

      REAL,INTENT(IN) :: PSPZZP(NFLSUR,NSPEC2)
      REAL ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZHUM(NFLEVG)
      REAL ZBUF(NFLEVG),ZIN(2*NFLEVG),ZIH(3*NFLEVG+1)
      REAL ZSZPG(NFLEVG,NSPEC2V)
      REAL ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
      REAL ZSDIVG(NFLEVG,NSPEC2V),ZSHUMG(NFLEVG,NSPEC2V)
      REAL ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

      IBUFLEN=MAX((5*NFLSUR+1)*NSPEC2,(5*NFLEVG+1)*NSPEC2V)
      ZDUML=0.
      CALL TRMTOS(PSPZZP,SPDIV, SPT,  SPQ,   ZDUML,SPSP,
     &            ZSZPG, ZSDIVG,ZSPTG,ZSHUMG,ZDUMG,ZSPSPG,
     &            IBUFLEN,1,.FALSE.)
!
!  2.  Convert from P and unbalanced fields to full fields
!      ---------------------------------------------------

      DO JSP=1,NSPEC2V
        IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
        IM=MVALUE(JSP+NPTRSV(MYSETN)-1)
        IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)
!
!  2.1  divergence
!
        ZBUF(1:NFLEVG)=ZSZPG(1:NFLEVG,JSP)
        CALL MXMAOP(SDIV(1,1,IKSTAR),1,NFLEVG,
     &              ZBUF,1,NFLEVG,
     &              ZDIV,1,NFLEVG,
     &              NFLEVG,NFLEVG,1)
        ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)-ZDIV(1:NFLEVG)
!
!  2.2  T,ps
!
        ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
        ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
        CALL MXMAOP(STPS(1,1,IKSTAR),1,NFLEVG+1,
     &              ZIN,1,2*NFLEVG,
     &              ZTPS,1,NFLEVG+1,
     &              NFLEVG+1,2*NFLEVG,1)
        ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)-ZTPS(1:NFLEVG)
        ZSPSPG(JSP)         = ZSPSPG(JSP)-ZTPS(NFLEVG+1)
!
!  2.3  humidity
!
        ZIH(1:NFLEVG)            = ZSZPG(1:NFLEVG,JSP)
        ZIH(NFLEVG+1:2*NFLEVG)   = ZSDIVG(1:NFLEVG,JSP)
        ZIH(2*NFLEVG+1:3*NFLEVG) = ZSPTG(1:NFLEVG,JSP)
        ZIH(3*NFLEVG+1)          = ZSPSPG(JSP)
        CALL MXMAOP(SHUM(1,1,IKSTAR),1,NFLEVG,
     &              ZIH,1,3*NFLEVG+1,
     &              ZHUM,1,NFLEVG,
     &              NFLEVG,3*NFLEVG+1,1)
        ZSHUMG(1:NFLEVG,JSP) = ZSHUMG(1:NFLEVG,JSP)-ZHUM(1:NFLEVG)
!
      ENDDO
!
!  3.  Transpose data from vertical columns back to level structure
!      ------------------------------------------------------------

      CALL TRSTOM(ZSZPG,ZSDIVG,ZSPTG,ZSHUMG,ZDUMG,ZSPSPG,
     &            ZDUML,SPDIV, SPT,  SPQ,   ZDUML,SPSP,
     &            IBUFLEN,1,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EBALVERTI
