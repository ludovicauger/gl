SUBROUTINE EBALVERTI(YDLAP,YDLEP,PSPZZP,YDSPEC)

!      EBALVERTI - Recombine balanced and unbalanced fields, inverse

!     Purpose. transform from full fields to unbal div and unbal (T,ps)
!     --------

!     Arguments.
!     ----------
!        Input : PSPZZP(NFLEVG,NSPEC2) - balanced P values from EBALSTAT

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
!      Original : 98-04-20 M. Siroka

!     Modifications.
!     --------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      M.Hamrud      03-08-01 GFL introduction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Janousek: 2005-05-20 TRMTOS,TRSTOM call with all agrs optional
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!      T. Moene (January 2014) : corrected 2nd dimension of ZGFL from NSPEC2V to NSPEC2
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : TLAP 
USE YEMLAP   , ONLY : TLEP
USE YOMJG    , ONLY : JB_STRUCT  ! STPS     ,SDIV     ,SHUM
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : YRMP
USE SPECTRAL_FIELDS_MOD , ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLEP)      ,INTENT(IN)     :: YDLEP
TYPE(TLAP)      ,INTENT(IN)     :: YDLAP
REAL(KIND=JPRB)     ,INTENT(IN)     :: PSPZZP(YRDIMV%NFLSUR,YRDIM%NSPEC2) 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP, IRANKQ

REAL(KIND=JPRB) :: ZTPS(YRDIMV%NFLEVG+1),ZDIV(YRDIMV%NFLEVG),ZHUM(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZBUF(YRDIMV%NFLEVG),ZIN(2*YRDIMV%NFLEVG),ZIH(3*YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSP(YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSZPG(YRDIMV%NFLEVG,YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(YRDIMV%NFLEVG,YRMP%NSPEC2V), ZSPSPG(YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(YRDIMV%NFLEVG,YRMP%NSPEC2V), &
                 & ZSGFLG(YRDIMV%NFLEVG,YRMP%NSPEC2V,1), &
                 & ZGFL(YRDIMV%NFLEVG,YRDIM%NSPEC2,1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "fkstar.func.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE( NSPEC2=>YRDIM%NSPEC2, NSMAX=>YRDIM%NSMAX, NMSMAX=>YRDIM%NMSMAX, &
  & NFLEVG=>YRDIMV%NFLEVG, NFLSUR=>YRDIMV%NFLSUR, NPTRSV=>YRMP%NPTRSV, &
  & NSPEC2V=>YRMP%NSPEC2V, NPSP=>YRMP%NPSP )
IF (LHOOK) CALL DR_HOOK('EBALVERTI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IRANKQ=1 ! rank of Q among GFL

ZGFL(:,:,IRANKQ)=YDSPEC%HUM(:,:)

!     1.    Transpose data to vertical columns
!           ----------------------------------

! bc! only q in gfl, to modify if it were not the case any more
IF (NPSP==1) ZSP=YDSPEC%SPR
CALL TRMTOS (PSPVOR=PSPZZP,PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%TEM, &
           & PSPGFL=ZGFL,PSPSP=ZSP,&
 & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG)

!  2.  Convert from P and unbalanced fields to full fields
!      ---------------------------------------------------

DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YDLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  divergence

  ZBUF(1:NFLEVG)=ZSZPG(1:NFLEVG,JSP)
  CALL MXMAOP(JB_STRUCT%JB_DATA%SDIV(:,:,IKSTAR),1,NFLEVG,&
   & ZBUF,1,NFLEVG,&
   & ZDIV,1,NFLEVG,&
   & NFLEVG,NFLEVG,1)  
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)-ZDIV(1:NFLEVG)

!  2.2  T,ps

  ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
  ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(JB_STRUCT%JB_DATA%STPS(:,:,IKSTAR),1,NFLEVG+1,&
   & ZIN,1,2*NFLEVG,&
   & ZTPS,1,NFLEVG+1,&
   & NFLEVG+1,2*NFLEVG,1)  
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)-ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)-ZTPS(NFLEVG+1)

!  2.3  humidity

  ZIH(1:NFLEVG)            = ZSZPG(1:NFLEVG,JSP)
  ZIH(NFLEVG+1:2*NFLEVG)   = ZSDIVG(1:NFLEVG,JSP)
  ZIH(2*NFLEVG+1:3*NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZIH(3*NFLEVG+1)          = ZSPSPG(JSP)
  CALL MXMAOP(JB_STRUCT%JB_DATA%SHUM(:,:,IKSTAR),1,NFLEVG,&
   & ZIH,1,3*NFLEVG+1,&
   & ZHUM,1,NFLEVG,&
   & NFLEVG,3*NFLEVG+1,1)  
  ZSGFLG(1:NFLEVG,JSP,IRANKQ) = ZSGFLG(1:NFLEVG,JSP,IRANKQ)-ZHUM(1:NFLEVG)

ENDDO

!  3.  Transpose data from vertical columns back to level structure
!      ------------------------------------------------------------

! bc: only q in gfl, to modify if it were not the case any more
CALL TRSTOM(&
 & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG,&
 & PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%TEM,PSPGFL=ZGFL,PSPSP=ZSP)
YDSPEC%HUM(:,:)=ZGFL(:,:,IRANKQ)
IF (NPSP==1) YDSPEC%SPR=ZSP

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALVERTI',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE EBALVERTI
