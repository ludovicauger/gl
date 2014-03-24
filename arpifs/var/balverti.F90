SUBROUTINE BALVERTI(YDLAP,PSPZZP,YDSPEC)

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

!     Author.
!     -------
!        F. Bouttier   96-12-13 write original

!     Modifications.
!     --------------
!        M.Hamrud      03-08-01 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Fisher      08-Jun-2005 Generalize Jb for GEMS
!        M.Fisher      15-Feb-2013 CVA_DATA
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : TLAP
USE YOMJG    , ONLY : JB_STRUCT
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : YRMP
USE YOMGRIB  , ONLY : NGRBO3
USE YOMCVA   , ONLY : CVA_DATA
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLAP)          ,INTENT(IN)    :: YDLAP
REAL(KIND=JPRB)     ,INTENT(IN)    :: PSPZZP(YRDIMV%NFLSUR,YRDIM%NSPEC2) 
TYPE(SPECTRAL_FIELD),INTENT(INOUT) :: YDSPEC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IN, JSP

REAL(KIND=JPRB) :: ZIN(2*YRDIMV%NFLEVG),ZBUF(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZTPS(YRDIMV%NFLEVG+1),ZDIV(YRDIMV%NFLEVG),ZO3(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSZPG(YRDIMV%NFLEVG,YRMP%NSPEC2V), ZSDIVG(YRDIMV%NFLEVG,YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(YRDIMV%NFLEVG,YRMP%NSPEC2V)
REAL(KIND=JPRB), ALLOCATABLE :: ZSO3G(:,:,:)
REAL(KIND=JPRB) :: ZSP(YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSPSPG(YRMP%NSPEC2V)
LOGICAL         :: LLSELECT3D(CVA_DATA%NVA3D)
INTEGER(KIND=JPIM) :: JFIELD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

ASSOCIATE(NFLSUR=>YRDIMV%NFLSUR, NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NPSP=>YRMP%NPSP, NSPEC2V=>YRMP%NSPEC2V, NPTRSV=>YRMP%NPTRSV)
IF (LHOOK) CALL DR_HOOK('BALVERTI',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     1.    Transpose data to vertical columns
!           ----------------------------------


LLSELECT3D(:)=.FALSE.
DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
    LLSELECT3D(JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB)=.TRUE.
  ENDIF
ENDDO

ALLOCATE(ZSO3G(NFLEVG,NSPEC2V,COUNT(LLSELECT3D)))
IF (NPSP==1) ZSP=YDSPEC%SP

CALL TRMTOS (PSPVOR=PSPZZP,PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%T, &
           & PSPSEL3D=YDSPEC%SP3D,PSPSP=ZSP,&
           & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPSEL3DG=ZSO3G, &
           & PSPSPG=ZSPSPG, LDSELECT3D=LLSELECT3D)

!     2.    Convert from full fields to P and unbalanced fields
!           ---------------------------------------------------

DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)

!           2.1 Divergence

  ZBUF(1:NFLEVG)=ZSZPG(1:NFLEVG,JSP)
  CALL MXMAOP(JB_STRUCT%JB_DATA%SDIV(:,:,IN),1,NFLEVG,&
   & ZBUF,1,NFLEVG,ZDIV,1,NFLEVG,&
   & NFLEVG,NFLEVG,1)  
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)-ZDIV(1:NFLEVG)

!           2.2 (T,ps)

  ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
  ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(JB_STRUCT%JB_DATA%STPS(:,:,IN),1,NFLEVG+1,&
   & ZIN,1,2*NFLEVG,ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,2*NFLEVG,1)  
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)-ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)-ZTPS(NFLEVG+1)

ENDDO

!           2.3 Ozone

IF (ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3)) THEN
  DO JSP=1,NSPEC2V
    IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
    ZBUF(1:NFLEVG)=ZSZPG(1:NFLEVG,JSP)
    CALL MXMAOP(JB_STRUCT%JB_DATA%SO3(:,:,IN),1,NFLEVG,&
     & ZBUF,1,NFLEVG,ZO3,1,NFLEVG,&
     & NFLEVG,NFLEVG,1)  
    ZSO3G(1:NFLEVG,JSP,1) = ZSO3G(1:NFLEVG,JSP,1)-ZO3(1:NFLEVG)
  ENDDO
ENDIF

!     3.    Transpose data from vertical columns back to level structure
!           ------------------------------------------------------------

CALL TRSTOM (PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPSEL3DG=ZSO3G,PSPSPG=ZSPSPG,&
           & PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%T,PSPSEL3D=YDSPEC%SP3D, &
           & PSPSP=ZSP, LDSELECT3D=LLSELECT3D)

!     ------------------------------------------------------------------

IF (NPSP==1) YDSPEC%SP=ZSP
DEALLOCATE(ZSO3G)

IF (LHOOK) CALL DR_HOOK('BALVERTI',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE BALVERTI
