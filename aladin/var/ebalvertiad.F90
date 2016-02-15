SUBROUTINE EBALVERTIAD(YDGEOMETRY,YD_JB_STRUCT,YDLAP,YDLEP,PSPZZP,YDSPEC)

!      EBALVERTIAD - Recombine balanced and unbalanced fields, adjoint

!     Purpose. transform from full fields to unbal div and unbal (T,ps),adjoint
!     --------

!     Arguments.
!     ----------
!       Output : PSPZZP(NFLEVG,NSPEC2) - balanced P values for EBALSTAT

!     Externals. TRMTOS MXMAOP TRSTOM
!     ----------

!     Method. (The inversion relies on block matrix algebra)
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

!        This routine is adjoint of step 2. Step 1 is adjointed in EBALSTAT.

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLAP   , ONLY : TLAP 
USE YEMLAP   , ONLY : TLEP
USE YOMJG , ONLY : TYPE_JB_STRUCT
USE YOMMP0   , ONLY : MYSETN
USE SPECTRAL_FIELDS_MOD , ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(TYPE_JB_STRUCT), INTENT(IN) :: YD_JB_STRUCT
TYPE(TLEP)      ,INTENT(IN)     :: YDLEP
TYPE(TLAP)      ,INTENT(IN)     :: YDLAP
REAL(KIND=JPRB)     ,INTENT(OUT)    :: PSPZZP(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2) 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP, IRANKQ

REAL(KIND=JPRB) :: ZTPS(YDGEOMETRY%YRDIMV%NFLEVG+1),ZDIV(YDGEOMETRY%YRDIMV%NFLEVG),ZHUM(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZBUF(YDGEOMETRY%YRDIMV%NFLEVG),ZIN(2*YDGEOMETRY%YRDIMV%NFLEVG),ZIH(3*YDGEOMETRY%YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZSP(YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSZPG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V), ZSPSPG(YDGEOMETRY%YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V),&
                 & ZSGFLG(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRMP%NSPEC2V,1),&
                 & ZGFL(YDGEOMETRY%YRDIMV%NFLEVG,YDGEOMETRY%YRDIM%NSPEC2,1)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "fkstar.func.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALVERTIAD',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NMSMAX=>YDGEOMETRY%YRDIM%NSMAX, &
  & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, NFLSUR=>YDGEOMETRY%YRDIMV%NFLSUR,  NPTRSV=>YDGEOMETRY%YRMP% NPTRSV, &
  & NSPEC2V=>YDGEOMETRY%YRMP%NSPEC2V, NPSP=>YDGEOMETRY%YRMP%NPSP )
!     ------------------------------------------------------------------

IRANKQ=1 ! rank of q among gfl fields of jb
ZGFL(:,:,IRANKQ)=YDSPEC%Q(:,:)

!     1.    Transpose data to vertical columns
!           ----------------------------------

! bc: q only gfl field in jb, mofify if this were to change. 
IF (NPSP==1) ZSP=YDSPEC%SP

CALL TRMTOS(&
 & YDGEOMETRY,PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%T,PSPGFL=ZGFL,PSPSP=ZSP,&
 & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG)

!  2.  Convert from P and unbalanced fields to full fields
!      ---------------------------------------------------

DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YDLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  humidity

  ZHUM(1:NFLEVG) = -ZSGFLG(1:NFLEVG,JSP,IRANKQ)
  CALL MXMAOP(YD_JB_STRUCT%JB_DATA%SHUM(:,:,IKSTAR),NFLEVG,1,&
   & ZHUM,1,NFLEVG,&
   & ZIH,1,3*NFLEVG+1,&
   & 3*NFLEVG+1,NFLEVG,1)  
  ZSZPG(1:NFLEVG,JSP)  = ZSZPG(1:NFLEVG,JSP) + ZIH(1:NFLEVG)
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP) +ZIH(NFLEVG+1:2*NFLEVG)
  ZSPTG(1:NFLEVG,JSP)  = ZSPTG(1:NFLEVG,JSP) +ZIH(2*NFLEVG+1:3*NFLEVG)
  ZSPSPG(JSP)          = ZSPSPG(JSP) + ZIH(3*NFLEVG+1)

!  2.2  T,ps

  ZTPS(1:NFLEVG) = -ZSPTG(1:NFLEVG,JSP)
  ZTPS(NFLEVG+1) = -ZSPSPG(JSP)
  CALL MXMAOP(YD_JB_STRUCT%JB_DATA%STPS(:,:,IN),NFLEVG+1,1,&
   & ZTPS,1,NFLEVG+1,ZIN,1,2*NFLEVG,&
   & 2*NFLEVG,NFLEVG+1,1)  
  ZSZPG(1:NFLEVG,JSP)  = ZIN(1:NFLEVG)
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)+ZIN(NFLEVG+1:2*NFLEVG)

!  2.3  divergence

  ZDIV(1:NFLEVG) = -ZSDIVG(1:NFLEVG,JSP)
  CALL MXMAOP(YD_JB_STRUCT%JB_DATA%SDIV(:,:,IN),NFLEVG,1,&
   & ZDIV,1,NFLEVG,ZBUF,1,NFLEVG,&
   & NFLEVG,NFLEVG,1)  
  ZSZPG(1:NFLEVG,JSP) = ZSZPG(1:NFLEVG,JSP)+ZBUF(1:NFLEVG)

ENDDO

!  3.  Transpose data from vertical columns back to level structure
!      ------------------------------------------------------------

CALL TRSTOM(&
 & YDGEOMETRY,PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG,&
 & PSPVOR=PSPZZP,PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%T,PSPGFL=ZGFL,PSPSP=ZSP)
YDSPEC%Q(:,:)=ZGFL(:,:,IRANKQ)

IF (NPSP==1) YDSPEC%SP=ZSP

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EBALVERTIAD',1,ZHOOK_HANDLE)
END SUBROUTINE EBALVERTIAD
