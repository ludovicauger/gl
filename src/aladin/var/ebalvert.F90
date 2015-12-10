SUBROUTINE EBALVERT(YDLAP,YDLEP,PSPZZP,YDSPEC,LDJBBAL,PSPDIV,PSPT,PSPSP)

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
!      Original : 98-04-20 M. Siroka

!     Modifications.
!     --------------
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      M.Hamrud      03-08-01 GFL introduction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Janousek: 2005-05-20 TRMTOS,TRSTOM call with all agrs optional
!      R. El Kathib : 2009-08-28  Optimizations. Inlining of MXPAOP
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!      T. Moene (January 2014) : corrected 2nd dimension of ZGFL from NSPEC2V to NSPEC2
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT 

USE YOMDIM   , ONLY : NSPEC2  ,NSMAX    ,NMSMAX
USE YOMDIMV  , ONLY : NFLEVG  ,NFLSUR
USE YOMLAP   , ONLY : TYPE_LAP
USE YEMLAP   , ONLY : TYPE_LEP
USE YOMJG    , ONLY : JB_STRUCT  ! STPS, SDIV, SHUM
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : NPTRSV   ,NSPEC2V, NPSP
USE SPECTRAL_FIELDS_MOD , ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TYPE_LEP)      ,INTENT(IN)              :: YDLEP
TYPE(TYPE_LAP)      ,INTENT(IN)              :: YDLAP
REAL(KIND=JPRB)     ,INTENT(IN)              :: PSPZZP(NFLSUR,NSPEC2) 
TYPE(SPECTRAL_FIELD),OPTIONAL, INTENT(INOUT) :: YDSPEC
LOGICAL             ,OPTIONAL, INTENT(IN)    :: LDJBBAL
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(OUT)   :: PSPDIV(NFLSUR,NSPEC2)
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(OUT)   :: PSPT(NFLSUR,NSPEC2)
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(OUT)   :: PSPSP(NSPEC2)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP , IRANKQ, I, J
REAL(KIND=JPRB) :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZHUM(NFLEVG)
REAL(KIND=JPRB) :: ZIN(2*NFLEVG),ZIH(3*NFLEVG+1)
REAL(KIND=JPRB) :: ZSP(NSPEC2)
REAL(KIND=JPRB) :: ZSZPG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(NFLEVG,NSPEC2V), ZSGFLG(NFLEVG,NSPEC2V,1), ZGFL(NFLEVG,NSPEC2,1)
REAL(KIND=JPRB) :: ZHUMMAT(NFLEVG,3*NFLEVG+1), ZTPSMAT(NFLEVG+1,2*NFLEVG), ZDIVMAT(NFLEVG,NFLEVG)
REAL(KIND=JPRB) :: ZVARPB(NFLEVG,NFLEVG), ZVARDIV(NFLEVG,NFLEVG), &
      & ZVARTEM(NFLEVG,NFLEVG), ZVARPS(NFLEVG,1), ZPSPB(1,NFLEVG), &
      & ZPSDIV(1,NFLEVG) 
REAL(KIND=JPRB) :: ZHUM1(NFLEVG), ZHUM2(NFLEVG), ZHUM3(NFLEVG), ZHUM4(NFLEVG)
LOGICAL         :: LLJBBAL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "trmtos.intfb.h"
#include "trstom.intfb.h"

#include "fkstar.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALVERT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(PRESENT(LDJBBAL)) THEN
  LLJBBAL=LDJBBAL
ELSE
  LLJBBAL=.TRUE.
ENDIF


IF (.NOT.LLJBBAL .AND. .NOT.(PRESENT(PSPDIV) .AND. PRESENT(PSPT) .AND. PRESENT(PSPSP)) ) THEN
  CALL ABOR1('EBALVERT: OUTPUT ARRAYS PSPDIV, PSPT AND PSPSP REQUIRED FOR SPBS')
ENDIF

IRANKQ=1 !rank of Q among GFL, old YQ%MPSPJB
ZGFL(:,:,IRANKQ)=YDSPEC%HUM
IF (LLJBBAL) THEN
  IF (NPSP==1) ZSP=YDSPEC%SPR

!     1.    Transpose data to vertical columns
!           ----------------------------------

! bc only Q in gfl, to be modified if this changes. (see for trstom at the end too)
  CALL TRMTOS (PSPVOR=PSPZZP,PSPDIV=YDSPEC%DIV, PSPT=YDSPEC%TEM, &
           & PSPGFL=ZGFL, PSPSP=ZSP, &
   & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG)
ELSE
  CALL TRMTOS (PSPVOR=PSPZZP, PSPVORG=ZSZPG)
  ZSDIVG(:,:)=0.0_JPRB
  ZSPTG(:,:)=0.0_JPRB
  ZSPSPG(:)=0.0_JPRB
ENDIF
!  2.    Convert from P and unbalanced fields to full fields
!        ---------------------------------------------------
CALL GSTATS(1090,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,IM,IKSTAR,ZIH,ZHUM,ZIN,ZTPS,ZDIV)
DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YDLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  humidity

  ZIH(1:NFLEVG)            = ZSZPG(1:NFLEVG,JSP)
  ZIH(NFLEVG+1:2*NFLEVG)   = ZSDIVG(1:NFLEVG,JSP)
  ZIH(2*NFLEVG+1:3*NFLEVG) = ZSPTG(1:NFLEVG,JSP)
  ZIH(3*NFLEVG+1)          = ZSPSPG(JSP)
  DO J=1,3*NFLEVG+1
    DO I=1,NFLEVG
      ZHUMMAT(I,J)=JB_STRUCT%JB_DATA%SHUM(I,J,IKSTAR)
    ENDDO
  ENDDO
  DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%SHUM(I,J,IKSTAR)
      ZVARDIV(I,J)=JB_STRUCT%JB_DATA%SHUM(I,NFLEVG+J,IKSTAR)
      ZVARTEM(I,J)=JB_STRUCT%JB_DATA%SHUM(I,2*NFLEVG+J,IKSTAR)
      ZVARPS(I,1)=JB_STRUCT%JB_DATA%SHUM(I,3*NFLEVG+1,IKSTAR)
   ENDDO
  ENDDO

  DO I = 1,NFLEVG
    ZHUM1(I) = 0.
    ZHUM2(I) = 0.
    ZHUM3(I) = 0.
    ZHUM4(I) = 0.
    DO J = 1, NFLEVG
      ZHUM1(I) = ZHUM1(I) + ZVARPB(I,J)*ZSZPG(J,JSP)
      ZHUM2(I) = ZHUM2(I) + ZVARDIV(I,J)*ZSDIVG(J,JSP)
      ZHUM3(I) = ZHUM3(I) + ZVARTEM(I,J)*ZSPTG(J,JSP)
    ENDDO
    ZHUM4(I) = ZVARPS(I,1)*ZSPSPG(JSP) 
    ZHUM(I) = ZHUM1(I) + ZHUM2(I) + ZHUM3(I) + ZHUM4(I)
  ENDDO
  write(NULOUT,*) 'debug:ebalvert:dim', NFLEVG, JSP, NSPEC2V
  write(NULOUT,*) 'debug:ebalvert:ZHUM1', ZHUM1
  write(NULOUT,*) 'debug:ebalvert:ZHUM2', ZHUM2
  write(NULOUT,*) 'debug:ebalvert:ZHUM3', ZHUM3
  write(NULOUT,*) 'debug:ebalvert:ZHUM4', ZHUM4
  write(NULOUT,*) 'debug:ebalvert:ZHUM', ZHUM
  
  ZHUM(1:NFLEVG)=MATMUL(ZHUMMAT,ZIH(1:3*NFLEVG+1))
  write(NULOUT,*) 'debug:ebalvert:ZHUM0', ZHUM
  write(NULOUT,*) 'debug:ebalvert:ZGFL', (ZSGFLG(I,JSP,IRANKQ), I=1,NFLEVG)


  ZSGFLG(1:NFLEVG,JSP,IRANKQ) = ZSGFLG(1:NFLEVG,JSP,IRANKQ)+ZHUM(1:NFLEVG)
!   ZSGFLG(1:NFLEVG,JSP,IRANKQ) = ZSGFLG(1:NFLEVG,JSP,IRANKQ)

!  write(NULOUT,*) 'debug:ebalvert:total', (ZSGFLG(I,JSP,IRANKQ), I=1,NFLEVG) 

!  2.2  T,ps

  ZIN(1:NFLEVG)          = ZSZPG(1:NFLEVG,JSP)
  ZIN(NFLEVG+1:2*NFLEVG) = ZSDIVG(1:NFLEVG,JSP)
  DO J=1,2*NFLEVG
    DO I=1,NFLEVG+1
      ZTPSMAT(I,J)=JB_STRUCT%JB_DATA%STPS(I+(J-1)*(NFLEVG+1),1,IKSTAR)
    ENDDO
  ENDDO
  ZTPS(1:NFLEVG+1)=MATMUL(ZTPSMAT,ZIN(1:2*NFLEVG))
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)+ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)+ZTPS(NFLEVG+1)

!  2.3  divergence

  DO J=1,NFLEVG
    DO I=1,NFLEVG
      ZDIVMAT(I,J)=JB_STRUCT%JB_DATA%SDIV(I+(J-1)*NFLEVG,1,IKSTAR)
    ENDDO
  ENDDO
  ZDIV(1:NFLEVG)=MATMUL(ZDIVMAT,ZSZPG(1:NFLEVG,JSP))
  ZSDIVG(1:NFLEVG,JSP) = ZSDIVG(1:NFLEVG,JSP)+ZDIV(1:NFLEVG)

ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1090,1)

!  3.   Transpose data from vertical columns back to level structure
!       ------------------------------------------------------------

!  bc, in this case, only Q is in gfl.
IF (LLJBBAL) THEN
  CALL TRSTOM(&
   & PSPVORG=ZSZPG,PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPGFLG=ZSGFLG,PSPSPG=ZSPSPG,&
   & PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%TEM,PSPGFL=ZGFL,PSPSP=ZSP)

  YDSPEC%HUM(:,:)=ZGFL(:,:,IRANKQ)
  IF (NPSP==1) YDSPEC%SPR=ZSP
ELSE
  CALL TRSTOM (PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
             & PSPDIV=PSPDIV,PSPT=PSPT, PSPSP=PSPSP)
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EBALVERT',1,ZHOOK_HANDLE)
END SUBROUTINE EBALVERT
