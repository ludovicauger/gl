SUBROUTINE EBALVERTAD(YDLAP,YDLEP,PSPZZP,YDSPEC, LXCNTBAL)

!      EBALVERTAD - Recombine balanced and unbalanced fields, adjoint

!     Purpose. transform from unbal div and unbal (T,ps) to full fields,adjoint
!     --------

!     Arguments.
!     ----------
!       Output : PSPZZP(NFLEVG,NSPEC2) - balanced P values for EBALSTAT

!     Externals. TRMTOS MXMAOP TRSTOM
!     ----------

!     Method.
!     -------
!       Solve statistical balance equation in spectral space
!       to convert vorticity into geopotential(P), divergence and spec. hum.
!            (total = balanced + unbalanced )
!         The balance leads from correlation space :
!            (total Vor, unbal Div, unbal T/ps, unba l q)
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

!     Author. Maria SIROKA (based on balvert, ecvaru2i + L. Berre's
!     -------               documentation)
!      Original : 98-04-20 M. Siroka

!     Modifications.
!     --------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      M.Hamrud      03-08-01 GFL introduction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Janousek: 2005-05-20 TRMTOS,TRSTOM call with all agrs optional
!      R. El Khatib : 2009-08-28 Optimizations. Inlining of MXMAOP
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!      T. Moene (January 2014) : corrected 2nd dimension of ZGFL from NSPEC2V to NSPEC2
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT

USE YOMDIM   , ONLY : NSPEC2  ,NSMAX    ,NMSMAX
USE YOMDIMV  , ONLY : NFLEVG   ,NFLSUR
USE YOMLAP   , ONLY : TYPE_LAP 
USE YEMLAP   , ONLY : TYPE_LEP
USE YOMJG    , ONLY : JB_STRUCT  ! STPS, SDIV, SHUM
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : NPTRSV   ,NSPEC2V ,NPSP
USE YEMVARGP , ONLY : LSTBALB,LSTBALC,LSTBALD,LSTBALF,LSTBALE,LSTBALG
USE SPECTRAL_FIELDS_MOD , ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_LEP)      ,INTENT(IN)     :: YDLEP
TYPE(TYPE_LAP)      ,INTENT(IN)     :: YDLAP
REAL(KIND=JPRB)   ,INTENT(OUT)      :: PSPZZP(NFLSUR,NSPEC2) 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
LOGICAL  , OPTIONAL, INTENT(IN)   :: LXCNTBAL

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP, IRANKQ, I, J
REAL(KIND=JPRB) :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZHUM(NFLEVG)
REAL(KIND=JPRB) :: ZIN(2*NFLEVG),ZIH(3*NFLEVG+1)
REAL(KIND=JPRB) :: ZSP(NSPEC2)
REAL(KIND=JPRB) :: ZSZPG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(NFLEVG,NSPEC2V), ZSGFLG(NFLEVG,NSPEC2V,1), ZGFL(NFLEVG,NSPEC2,1)

REAL(KIND=JPRB) :: ZVARPB(NFLEVG,NFLEVG),ZVARDIV(NFLEVG,NFLEVG), &
     & ZPSPB(NFLEVG,1), ZPSDIV(NFLEVG,1), ZVARTEM(NFLEVG,NFLEVG),ZHPS(1,NFLEVG)
REAL(KIND=JPRB) :: ZVAR1(NFLEVG),ZVAR2(NFLEVG), ZVAR3(NFLEVG), ZM

LOGICAL         :: LLCNTBAL
INTEGER(KIND=JPIM) :: INDBAL(6), INDB,INDC,INDD,INDF,INDE,INDG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "fkstar.func.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALVERTAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(PRESENT(LXCNTBAL)) THEN
  LLCNTBAL = LXCNTBAL
ELSE
  LLCNTBAL = .FALSE.
ENDIF

INDBAL(:) = 1

INDB=1
INDC=2
INDD=3
INDF=4
INDE=5
INDG=6


IF (LLCNTBAL) THEN
 INDBAL(:) = 0
 IF (LSTBALB) INDBAL(INDB) = 1
 IF (LSTBALC) INDBAL(INDC) = 1
 IF (LSTBALD) INDBAL(INDD) = 1
 IF (LSTBALF) INDBAL(INDF) = 1
 IF (LSTBALE) INDBAL(INDE) = 1
 IF (LSTBALG) INDBAL(INDG) = 1
ENDIF
write(NULOUT,*) 'EBALVERTAD:INDBAL ', LLCNTBAL, INDBAL(:)

IRANKQ=1 !rand of q among gfl
ZGFL(:,:,IRANKQ)=YDSPEC%HUM(:,:) !pseudo gfl field

!     1.    Transpose data to vertical columns
!           ----------------------------------

IF (NPSP==1) ZSP=YDSPEC%SPR

CALL TRMTOS(&
 & PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%TEM,PSPGFL=ZGFL,PSPSP=ZSP,&
 & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG)

!  2.    Convert from P and unbalanced fields to full fields
!        ---------------------------------------------------

CALL GSTATS(1092,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,IM,IKSTAR,ZDIV,ZTPS,ZIN,ZHUM,ZIH)
DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YDLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  divergence

  ZDIV(1:NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  
  DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%SDIV((I-1)*NFLEVG+J,1,IKSTAR)
   ENDDO
  ENDDO

  DO I = 1,NFLEVG
   ZVAR1(I) = 0.
    DO J=1, NFLEVG
     ZVAR1(I) = ZVAR1(I) + ZVARPB(I,J)*ZDIV(J)
    ENDDO
!   ZSZPG(I,JSP) = ZSZPG(I,JSP) + INDBAL(INDD)*ZVAR1(I)
    ZSZPG(I,JSP) = INDBAL(INDD)*ZVAR1(I)
  ENDDO

   

!  2.2  Tps

  ZTPS(1:NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZTPS(NFLEVG+1) = ZSPSPG(JSP)

  DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%STPS((I-1)*(NFLEVG+1)+J,1,IKSTAR)
      ZVARDIV(I,J)=JB_STRUCT%JB_DATA%STPS((I-1+NFLEVG)*(NFLEVG+1)+J,1,IKSTAR)
   ENDDO
  ENDDO

  DO I = 1, NFLEVG
      ZPSPB(I,1)=JB_STRUCT%JB_DATA%STPS((I-1)*(NFLEVG+1)+NFLEVG+1,1,IKSTAR)
      ZPSDIV(I,1)=JB_STRUCT%JB_DATA%&
        & STPS((I-1+NFLEVG)*(NFLEVG+1)+NFLEVG+1,1,IKSTAR)
   ENDDO

  DO I = 1,NFLEVG
   ZVAR1(I) = 0.
   ZVAR2(I) = 0. 
    DO J=1, NFLEVG
     ZVAR1(I) = ZVAR1(I) + ZVARPB(I,J)*ZTPS(J)
     ZVAR2(I) = ZVAR2(I) + ZVARDIV(I,J)*ZTPS(J)
    ENDDO
   ZSZPG(I,JSP) = ZSZPG(I,JSP) + INDBAL(INDB)*ZVAR1(I)
   ZSDIVG(I,JSP) = ZSDIVG(I,JSP) + INDBAL(INDC)*ZVAR2(I)
   ZSZPG(I,JSP) = ZSZPG(I,JSP) + INDBAL(INDB)*ZPSPB(I,1)*ZTPS(NFLEVG+1)
   ZSDIVG(I,JSP)= ZSDIVG(I,JSP)+INDBAL(INDC)*ZPSDIV(I,1)*ZTPS(NFLEVG+1)
  ENDDO
  
  

!  2.3  humidity

  ZHUM(1:NFLEVG) = ZSGFLG(1:NFLEVG,JSP,IRANKQ)

  DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%SHUM((I-1)*NFLEVG+J,1,IKSTAR)
      ZVARDIV(I,J)=JB_STRUCT%JB_DATA%SHUM((I-1+NFLEVG)*NFLEVG+J,1,IKSTAR)
      ZVARTEM(I,J)=JB_STRUCT%JB_DATA%SHUM((I-1+2*NFLEVG)*NFLEVG+J,1,IKSTAR)
   ENDDO
   ZHPS(1,J)=JB_STRUCT%JB_DATA%SHUM(3*NFLEVG*NFLEVG+J,1,IKSTAR)
  ENDDO

  DO I = 1,NFLEVG
   ZVAR1(I) = 0.
   ZVAR2(I) = 0.
   ZVAR3(I) = 0.
    DO J=1, NFLEVG
     ZVAR1(I) = ZVAR1(I) + ZVARPB(I,J)*ZHUM(J)
     ZVAR2(I) = ZVAR2(I) + ZVARDIV(I,J)*ZHUM(J)
     ZVAR3(I) = ZVAR3(I) + ZVARTEM(i,J)*ZHUM(J)
    ENDDO
   ZSZPG(I,JSP) = ZSZPG(I,JSP) + INDBAL(INDE)*ZVAR1(I)
   ZSDIVG(I,JSP) = ZSDIVG(I,JSP) + INDBAL(INDF)*ZVAR2(I)
   ZSPTG(I,JSP) = ZSPTG(I,JSP) + INDBAL(INDG)*ZVAR3(I) 
  ENDDO
  
  ZM=0.
  DO J=1,NFLEVG
   ZM=ZM+ZHPS(1,J)*ZHUM(J)
  ENDDO
  ZSPSPG(JSP)=ZSPSPG(JSP) + INDBAL(INDG)*ZM


ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1092,1)

!  3.  Transpose data from vertical columns back to level structure
!      ------------------------------------------------------------

CALL TRSTOM(&
 & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG,&
 & PSPVOR=PSPZZP,PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%TEM,PSPGFL=ZGFL,PSPSP=ZSP)
YDSPEC%HUM(:,:)=ZGFL(:,:,IRANKQ)

IF (NPSP==1) YDSPEC%SPR=ZSP

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALVERTAD',1,ZHOOK_HANDLE)
END SUBROUTINE EBALVERTAD
