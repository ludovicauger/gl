SUBROUTINE BALVERTI(PSPZZP)

!      BALVERTI - Recombine balanced and unbalanced fields, inverse

!     Purpose. transform from full fields to unbal div, unbal (T,ps) and
!              unbal O3
!     --------

!     Arguments.
!     ----------
!        Input : PSPZZP(NFLEVG,NSPEC2) - balanced P values from BALSTAT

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

!        This routine solves step 2. Step 1 is solved in BALSTAT.

!     Author. Francois Bouttier *ECMWF*
!     -------

!     Modifications.
!     --------------
!        F. Bouttier   96-12-13 write original
!        E. Holm       97-10-01 include ozone balance
!        M.Hamrud      03-08-01 GFL introduction
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2 
USE YOMLAP   , ONLY : NVALUE
USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPSP   ,SPGFL
USE YOMJG    , ONLY : STPS     ,SDIV     ,SO3
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V
USE YOM_YGFL , ONLY : YGFL     ,YO3


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JSP


INTERFACE
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

REAL_B,INTENT(IN) :: PSPZZP(NFLSUR,NSPEC2)
REAL_B :: ZIN(2*NFLEVG),ZBUF(NFLEVG)
REAL_B :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZO3(NFLEVG)
REAL_B :: ZSZPG(NFLEVG,NSPEC2V), ZSDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V), ZSGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL_B :: ZSPSPG(NSPEC2V)
REAL_B :: ZDUML(NFLSUR,NSPEC2)
!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

CALL TRMTOS(PSPZZP,SPDIV, SPT, SPGFL, SPSP,&
 &ZSZPG, ZSDIVG,ZSPTG,ZSGFLG,ZSPSPG,&
 &1,.FALSE.)

!     2.    Convert from full fields to P and unbalanced fields
!           ---------------------------------------------------

DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!           2.1 Divergence

  ZBUF(1:NFLEVG)=ZSZPG(1:NFLEVG,JSP)
  CALL MXMAOP(SDIV(1,1,IN),1,NFLEVG,&
   &ZBUF,1,NFLEVG,ZDIV,1,NFLEVG,&
   &NFLEVG,NFLEVG,1)
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)-ZDIV(1:NFLEVG)

!           2.2 (T,ps)

  ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
  ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(STPS(1,1,IN),1,NFLEVG+1,&
   &ZIN,1,2*NFLEVG,ZTPS,1,NFLEVG+1,&
   &NFLEVG+1,2*NFLEVG,1)
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)-ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)-ZTPS(NFLEVG+1)

ENDDO

!           2.3 Ozone

IF (YO3%LSP) THEN
  DO JSP=1,NSPEC2V
    IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
    ZBUF(1:NFLEVG)=ZSZPG(1:NFLEVG,JSP)
    CALL MXMAOP(SO3(1,1,IN),1,NFLEVG,&
     &ZBUF,1,NFLEVG,ZO3,1,NFLEVG,&
     &NFLEVG,NFLEVG,1)
    ZSGFLG(1:NFLEVG,JSP,YO3%MPSP) = ZSGFLG(1:NFLEVG,JSP,YO3%MPSP)-ZO3(1:NFLEVG)
  ENDDO
ENDIF

!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(ZSZPG,ZSDIVG,ZSPTG,ZSGFLG,ZSPSPG,&
 &ZDUML,SPDIV, SPT,  SPGFL, SPSP,&
 &1,.FALSE.,.FALSE.)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BALVERTI
