SUBROUTINE BALVERT(PSPZZP)

!      BALVERT - Recombine balanced and unbalanced fields

!     Purpose. transform from unbal div, unbal (T,ps) and unbal O3 to full fields
!     --------

!     Arguments. 
!     ----------
!        Input : PSPZZP(NFLEVG,NSPEC2) - balanced P values from BALSTAT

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


!       (2)  [T,ps]tot = [T,ps]unbal + [B].[P]tot + [C].[Div]unbal
!            [Div]tot  = [Div]unbal  + [D].[P]tot
!            [O3]tot   = [O3]unbal   + [E].[P]tot

!               (B,C,D,E=full vertical matrices for each n)

!        This routine solves step 2. Step 1 is solved in BALSTAT.


!     Author. John Derber *ECMWF*
!     -------

!     Modifications.
!     --------------
!        J. Derber     96-10-07 write original
!        F. Bouttier   96-12-13 cleaning
!        E. Holm       97-09-29 include ozone balance
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2  ,LSPO3
USE YOMLAP   , ONLY : NVALUE
USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPO3    ,SPSP
USE YOMJG    , ONLY : STPS     ,SDIV     ,SO3
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JSP


INTERFACE
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

REAL_B,INTENT(IN) :: PSPZZP(NFLSUR,NSPEC2)
REAL_B :: ZIN(2*NFLEVG)
REAL_B :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZO3(NFLEVG)
REAL_B :: ZSZPG(NFLEVG,NSPEC2V), ZSDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V), ZSO3G(NFLEVG,NSPEC2V)
REAL_B :: ZSPSPG(NSPEC2V)
REAL_B :: ZDUMG(NFLEVG,NSPEC2V), ZDUML(NFLSUR,NSPEC2)
!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

ZDUML=_ZERO_
IF (LSPO3) THEN
  CALL TRMTOS(PSPZZP,SPDIV, SPT,  ZDUML,SPO3, SPSP,&
   &ZSZPG, ZSDIVG,ZSPTG,ZDUMG,ZSO3G,ZSPSPG,&
   &1,.FALSE.)
ELSE
  CALL TRMTOS(PSPZZP,SPDIV, SPT,  ZDUML,ZDUML,SPSP,&
   &ZSZPG, ZSDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
   &1,.FALSE.)
ENDIF


!     2.    Convert from P and unbalanced fields to full fields
!           ---------------------------------------------------
CALL GSTATS(1090,0)
!$OMP PARALLEL DO PRIVATE(JSP,IN,ZIN,ZTPS,ZDIV)
DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!           2.1 (T,ps)

  ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
  ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(STPS(1,1,IN),1,NFLEVG+1,&
   &ZIN,1,2*NFLEVG,ZTPS,1,NFLEVG+1,&
   &NFLEVG+1,2*NFLEVG,1)
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)+ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)+ZTPS(NFLEVG+1)

!           2.2 Divergence

  CALL MXMAOP(SDIV(1,1,IN),1,NFLEVG,&
   &ZSZPG(1,JSP),1,NFLEVG,ZDIV,1,NFLEVG,&
   &NFLEVG,NFLEVG,1)
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)+ZDIV(1:NFLEVG)
ENDDO
!$OMP END PARALLEL DO

!           2.3 Ozone

IF (LSPO3) THEN
!$OMP PARALLEL DO PRIVATE(JSP,IN,ZO3)
  DO JSP=1,NSPEC2V
    IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
    CALL MXMAOP(SO3(1,1,IN),1,NFLEVG,&
     &ZSZPG(1,JSP),1,NFLEVG,ZO3,1,NFLEVG,&
     &NFLEVG,NFLEVG,1)
    ZSO3G(1:NFLEVG,JSP) = ZSO3G(1:NFLEVG,JSP)+ZO3(1:NFLEVG)
  ENDDO
!$OMP END PARALLEL DO
ENDIF
CALL GSTATS(1090,1)

!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

IF (LSPO3) THEN
  CALL TRSTOM(ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZSO3G,ZSPSPG,&
   &ZDUML,SPDIV, SPT,  ZDUML,SPO3, SPSP,&
   &1,.FALSE.,.FALSE.)
ELSE
  CALL TRSTOM(ZSZPG,ZSDIVG,ZSPTG,ZDUMG,ZDUMG,ZSPSPG,&
   &ZDUML,SPDIV, SPT,  ZDUML,ZDUML,SPSP,&
   &1,.FALSE.,.FALSE.)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BALVERT
