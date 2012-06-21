SUBROUTINE EBALVERT(PSPZZP)

!      EBALVERT - Recombine balanced and unbalanced fields

!     Purpose. transform from unbal div and unbal (T,ps) to full fields
!     --------

!     Arguments.
!     ----------
!        Input : PSPZZP(NFLEVG,NSPEC2) - balanced P values from EBALSTAT

!     Externals. TRMTOS MXMAOP TRSTOM
!     ----------

!     Method.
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

!     Author. Maria SIROKA (based on balvert, ecvaru2i + L. Berre's
!     -------               documentation)

!     Modifications.
!     --------------
!        Original : 98-04-20 M. Siroka
!        Modified : 98-06-22 M. Siroka : change call of TRMTOS, TRSTOM
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        M.Hamrud      03-08-01 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFLSUR   ,NSPEC2  ,NSMAX    ,NMSMAX
USE YOMLAP   , ONLY : NVALUE
USE YEMLAP   , ONLY : MVALUE
USE YOMSP    , ONLY : SPDIV    ,SPT      ,SPSP    ,SPGFL
USE YOMJG    , ONLY : STPS     ,SDIV     ,SHUM
USE YOMMP    , ONLY : MYSETN   ,NPTRSV   ,NSPEC2V
USE YOM_YGFL , ONLY : YGFL     ,YQ

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPZZP(NFLSUR,NSPEC2) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP
REAL(KIND=JPRB) :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZHUM(NFLEVG)
REAL(KIND=JPRB) :: ZIN(2*NFLEVG),ZIH(3*NFLEVG+1)
REAL(KIND=JPRB) :: ZSZPG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(NFLEVG,NSPEC2V), ZSGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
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

#include "fkstar.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBALVERT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------

ZDUML=0.0_JPRB

! ky: has to be changed by CALL ETRMTOS in the future!!
CALL TRMTOS(&
 & PSPZZP,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
 & ZSZPG,ZSDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSGFLG,ZSPSPG,&
 & 1,.FALSE.)  

!  2.    Convert from P and unbalanced fields to full fields
!        ---------------------------------------------------
CALL GSTATS(1090,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,IM,IKSTAR,ZIH,ZHUM,ZIN,ZTPS,ZDIV)
DO JSP=1,NSPEC2V
  IN=NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  humidity

  ZIH(1:NFLEVG)            = ZSZPG(1:NFLEVG,JSP)
  ZIH(NFLEVG+1:2*NFLEVG)   = ZSDIVG(1:NFLEVG,JSP)
  ZIH(2*NFLEVG+1:3*NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZIH(3*NFLEVG+1)          = ZSPSPG(JSP)
  CALL MXMAOP(SHUM(1,1,IKSTAR),1,NFLEVG,&
   & ZIH,1,3*NFLEVG+1,&
   & ZHUM,1,NFLEVG,&
   & NFLEVG,3*NFLEVG+1,1)  
  ZSGFLG(1:NFLEVG,JSP,YQ%MPSP) = ZSGFLG(1:NFLEVG,JSP,YQ%MPSP)+ZHUM(1:NFLEVG)

!  2.2  T,ps

  ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
  ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(STPS(1,1,IKSTAR),1,NFLEVG+1,&
   & ZIN,1,2*NFLEVG,&
   & ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,2*NFLEVG,1)  
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)+ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)+ZTPS(NFLEVG+1)

!  2.3  divergence

  CALL MXMAOP(SDIV(1,1,IKSTAR),1,NFLEVG,&
   & ZSZPG(1,JSP),1,NFLEVG,&
   & ZDIV,1,NFLEVG,&
   & NFLEVG,NFLEVG,1)  
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)+ZDIV(1:NFLEVG)

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1090,1)

!  3.   Transpose data from vertical columns back to level structure
!       ------------------------------------------------------------

! ky: has to be changed by CALL ETRSTOM in the future!!
CALL TRSTOM(&
 & ZSZPG,ZSDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSGFLG,ZSPSPG,&
 & ZDUML,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
 & 1,.FALSE.,.FALSE.)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBALVERT',1,ZHOOK_HANDLE)
END SUBROUTINE EBALVERT
