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
!        M.Hamrud      03-08-01 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        K. Yessad     08-Feb-2005 NH in ARPEGE
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSPEC2
USE YOMLAP   , ONLY : NVALUE
USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPSP   ,SPGFL
USE YOMJG    , ONLY : STPS     ,SDIV     ,SO3
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V
USE YOM_YGFL , ONLY : YGFL     ,YO3

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPZZP(NFLSUR,NSPEC2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IN, JSP

REAL(KIND=JPRB) :: ZIN(2*NFLEVG),ZBUF(NFLEVG)
REAL(KIND=JPRB) :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZO3(NFLEVG)
REAL(KIND=JPRB) :: ZSZPG(NFLEVG,NSPEC2V), ZSDIVG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) :: ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZDUML(NFLSUR,NSPEC2)

REAL(KIND=JPRB) :: ZDUML_SPD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVDAUX(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUMG_SPD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVDAUX(NFLEVG,NSPEC2V)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BALVERTAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

ZDUML(:,:)=0.0_JPRB
CALL TRMTOS(&
 & ZDUML,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
 & ZSZPG,ZSDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSGFLG,ZSPSPG,&
 & 1,.FALSE.)  

!     2.    Convert from P and unbalanced fields to full fields
!           ---------------------------------------------------

!           2.3 Ozone

CALL GSTATS(1092,0)
IF (YO3%LSP) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,ZO3,ZBUF)
  DO JSP=1,NSPEC2V
    IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
    ZO3(1:NFLEVG) = ZSGFLG(1:NFLEVG,JSP,YO3%MPSP)
    CALL MXMAOP(SO3(1,1,IN),NFLEVG,1,&
     & ZO3,1,NFLEVG,ZBUF,1,NFLEVG,&
     & NFLEVG,NFLEVG,1)  
    ZSZPG(1:NFLEVG,JSP) = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,ZDIV,ZBUF,ZTPS,ZIN)
DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)

!           2.2 Divergence

  ZDIV(1:NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(SDIV(1,1,IN),NFLEVG,1,&
   & ZDIV,1,NFLEVG,ZBUF,1,NFLEVG,&
   & NFLEVG,NFLEVG,1)  
  ZSZPG(1:NFLEVG,JSP)  = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)

!           2.1 (T,ps)

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZTPS(NFLEVG+1) = ZSPSPG(JSP)
  CALL MXMAOP(STPS(1,1,IN),NFLEVG+1,1,&
   & ZTPS,1,NFLEVG+1,ZIN,1,2*NFLEVG,&
   & 2*NFLEVG,NFLEVG+1,1)  
  ZSZPG(1:NFLEVG,JSP)  = ZSZPG(1:NFLEVG,JSP)+ZIN(1:NFLEVG)
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)+ZIN(NFLEVG+1:2*NFLEVG)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1092,1)

!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM(&
 & ZSZPG,ZSDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSGFLG,ZSPSPG,&
 & PSPZZP,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
 & 1,.FALSE.,.FALSE.)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BALVERTAD',1,ZHOOK_HANDLE)
END SUBROUTINE BALVERTAD
