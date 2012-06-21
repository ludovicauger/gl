SUBROUTINE BALVERTAD(PSPZZP)

!      BALVERTAD - Recombine balanced and unbalanced fields, adjoint

!     Purpose. transform from unbal div, unbal (T,ps) and unbal O3 to full fields,adjoint
!     --------

!     Arguments.
!     ----------
!       Output : PSPZZP(NFLEVG,NSPEC2) - balanced P values for BALSTAT

!     Externals. TRMTOS MXMAOP TRSTOM
!     ----------

!     Method.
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


!     Author. John Derber *ECMWF*
!     -------

!     Modifications.
!     --------------
!        J. Derber     96-10-07 write original
!        F. Bouttier   96-12-13 cleaning
!        E. Holm       97-10-01 include ozone balance
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,LSPO3
USE YOMLAP   , ONLY : NVALUE
USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPO3     ,SPSP
USE YOMJG    , ONLY : STPS     ,SDIV     ,SO3
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JSP


INTERFACE
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

REAL_B,INTENT(OUT) :: PSPZZP(NFLSUR,NSPEC2)
REAL_B :: ZIN(2*NFLEVG),ZBUF(NFLEVG)
REAL_B :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZO3(NFLEVG)
REAL_B :: ZSZPG(NFLEVG,NSPEC2V), ZSDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V), ZSO3G(NFLEVG,NSPEC2V)
REAL_B :: ZSPSPG(NSPEC2V)
REAL_B :: ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

ZDUML(:,:)=_ZERO_
IF (LSPO3) THEN
  CALL TRMTOS(ZDUML,SPDIV, SPT,  ZDUML,SPO3, SPSP,&
   &ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZSO3G,ZSPSPG,&
   &1,.FALSE.)
ELSE
  CALL TRMTOS(ZDUML,SPDIV, SPT,  ZDUML,ZDUML,SPSP,&
   &ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
   &1,.FALSE.)
ENDIF

!     2.    Convert from P and unbalanced fields to full fields
!           ---------------------------------------------------

!           2.3 Ozone

CALL GSTATS(1092,0)
IF (LSPO3) THEN
!$OMP PARALLEL DO PRIVATE(JSP,IN,ZO3,ZBUF)
  DO JSP=1,NSPEC2V
    IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
    ZO3(1:NFLEVG) = ZSO3G(1:NFLEVG,JSP)
    CALL MXMAOP(SO3(1,1,IN),NFLEVG,1,&
     &ZO3,1,NFLEVG,ZBUF,1,NFLEVG,&
     &NFLEVG,NFLEVG,1)
    ZSZPG(1:NFLEVG,JSP) = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!$OMP PARALLEL DO PRIVATE(JSP,IN,ZDIV,ZBUF,ZTPS,ZIN)
DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!           2.2 Divergence

  ZDIV(1:NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(SDIV(1,1,IN),NFLEVG,1,&
   &ZDIV,1,NFLEVG,ZBUF,1,NFLEVG,&
   &NFLEVG,NFLEVG,1)
  ZSZPG(1:NFLEVG,JSP)  = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)

!           2.1 (T,ps)

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZTPS(NFLEVG+1) = ZSPSPG(JSP)
  CALL MXMAOP(STPS(1,1,IN),NFLEVG+1,1,&
   &ZTPS,1,NFLEVG+1,ZIN,1,2*NFLEVG,&
   &2*NFLEVG,NFLEVG+1,1)
  ZSZPG(1:NFLEVG,JSP)  = ZSZPG(1:NFLEVG,JSP)+ZIN(1:NFLEVG)
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)+ZIN(NFLEVG+1:2*NFLEVG)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1092,1)

!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

IF (LSPO3) THEN
  CALL TRSTOM(ZSZPG, ZSDIVG,ZSPTG,ZDUMG,ZSO3G,ZSPSPG,&
   &PSPZZP,SPDIV, SPT,  ZDUML,SPO3, SPSP,&
   &1,.FALSE.,.FALSE.)
ELSE
  CALL TRSTOM(ZSZPG, ZSDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
   &PSPZZP,SPDIV, SPT,  ZDUML,ZDUML,SPSP,&
   &1,.FALSE.,.FALSE.)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BALVERTAD
