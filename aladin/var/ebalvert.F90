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
!      LF. Meunier 05-03-2015 OpenMP bugfix and optimisation
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLAP   , ONLY : TLAP
USE YEMLAP   , ONLY : TLEP
USE YOMJG    , ONLY : JB_STRUCT  ! STPS, SDIV, SHUM
USE YOMMP0   , ONLY : MYSETN
USE YOMMP    , ONLY : YRMP
USE SPECTRAL_FIELDS_MOD , ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLEP)      ,INTENT(IN)                  :: YDLEP
TYPE(TLAP)      ,INTENT(IN)                  :: YDLAP
REAL(KIND=JPRB)     ,INTENT(IN)              :: PSPZZP(YRDIMV%NFLSUR,YRDIM%NSPEC2) 
TYPE(SPECTRAL_FIELD),OPTIONAL, INTENT(INOUT) :: YDSPEC
LOGICAL             ,OPTIONAL, INTENT(IN)    :: LDJBBAL 
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(OUT)   :: PSPDIV(YRDIMV%NFLSUR,YRDIM%NSPEC2)
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(OUT)   :: PSPT(YRDIMV%NFLSUR,YRDIM%NSPEC2)
REAL(KIND=JPRB)     ,OPTIONAL, INTENT(OUT)   :: PSPSP(YRDIM%NSPEC2)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP, IRANKQ, I, J, IOFF1, IOFF2, IOFF3
REAL(KIND=JPRB) :: ZTPS(YRDIMV%NFLEVG+1),ZDIV(YRDIMV%NFLEVG),ZHUM(YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSP(YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZSZPG(YRDIMV%NFLEVG,YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(YRDIMV%NFLEVG,YRMP%NSPEC2V), ZSPSPG(YRMP%NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(YRDIMV%NFLEVG,YRMP%NSPEC2V), ZSGFLG(YRDIMV%NFLEVG,YRMP%NSPEC2V,1), &
                 & ZGFL(YRDIMV%NFLEVG,YRDIM%NSPEC2,1)
LOGICAL         :: LLJBBAL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.h"

#include "trmtos.intfb.h"
#include "trstom.intfb.h"

#include "fkstar.func.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBALVERT',0,ZHOOK_HANDLE)

ASSOCIATE( NSPEC2=>YRDIM%NSPEC2, NSMAX=>YRDIM%NSMAX, NMSMAX=>YRDIM%NMSMAX, &
  & NFLEVG=>YRDIMV%NFLEVG, NFLSUR=>YRDIMV%NFLSUR, NPTRSV=>YRMP%NPTRSV, &
  & NSPEC2V=>YRMP%NSPEC2V, NPSP=>YRMP%NPSP )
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
ZGFL(:,:,IRANKQ)=YDSPEC%Q
IF (LLJBBAL) THEN
  IF (NPSP==1) ZSP=YDSPEC%SP

!     1.    Transpose data to vertical columns
!           ----------------------------------

! bc only Q in gfl, to be modified if this changes. (see for trstom at the end too)
  CALL TRMTOS (PSPVOR=PSPZZP,PSPDIV=YDSPEC%DIV, PSPT=YDSPEC%T, &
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
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,IM,IKSTAR,I,J,ZHUM,ZTPS,ZDIV,IOFF1,IOFF2,IOFF3)
DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YDLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  humidity

  ZHUM(:) = 0._JPRB
  DO J=1,NFLEVG
    IOFF1=(J-1)*NFLEVG
    IOFF2=(NFLEVG+J-1)*NFLEVG
    IOFF3=(2*NFLEVG+J-1)*NFLEVG
    !DIR$ IVDEP
    DO I=1,NFLEVG
      ZHUM(I) = ZHUM(I) + &
              & JB_STRUCT%JB_DATA%SHUM(I + IOFF1,1,IKSTAR) * ZSZPG(J,JSP) + &
              & JB_STRUCT%JB_DATA%SHUM(I + IOFF2,1,IKSTAR) * ZSDIVG(J,JSP) + &
              & JB_STRUCT%JB_DATA%SHUM(I + IOFF3,1,IKSTAR) * ZSPTG(J,JSP)
    ENDDO
  ENDDO
  IOFF1=3*NFLEVG*NFLEVG
  !DIR$ IVDEP
  DO I=1,NFLEVG
    ZHUM(I) = ZHUM(I) + &
            & JB_STRUCT%JB_DATA%SHUM(I+IOFF1,1,IKSTAR) * ZSPSPG(JSP)
    ZSGFLG(I,JSP,IRANKQ) = ZSGFLG(I,JSP,IRANKQ) + ZHUM(I)
  ENDDO

!  2.2  T,ps

  ZTPS(:) = 0._JPRB
  DO J=1,NFLEVG
    IOFF1=(J-1)*(NFLEVG+1)
    IOFF2=(NFLEVG+J-1)*(NFLEVG+1)
    !DIR$ IVDEP
    DO I=1,NFLEVG+1
      ZTPS(I) = ZTPS(I) + &
              & JB_STRUCT%JB_DATA%STPS(I + IOFF1,1,IKSTAR) * ZSZPG(J,JSP) + &
              & JB_STRUCT%JB_DATA%STPS(I + IOFF2,1,IKSTAR) * ZSDIVG(J,JSP)
    ENDDO
  ENDDO
  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)+ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)+ZTPS(NFLEVG+1)

!  2.3  divergence

  ZDIV(:) = 0._JPRB
  DO J=1,NFLEVG
    IOFF1=(J-1)*NFLEVG
    !DIR$ IVDEP
    DO I=1,NFLEVG
      ZDIV(I) = ZDIV(I) + &
              & JB_STRUCT%JB_DATA%SDIV(I + IOFF1,1,IKSTAR) * ZSZPG(J,JSP)
    ENDDO
  ENDDO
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
   & PSPDIV=YDSPEC%DIV,PSPT=YDSPEC%T,PSPGFL=ZGFL,PSPSP=ZSP)

  YDSPEC%Q(:,:)=ZGFL(:,:,IRANKQ)
  IF (NPSP==1) YDSPEC%SP=ZSP
ELSE
  CALL TRSTOM (PSPDIVG=ZSDIVG,PSPTG=ZSPTG,PSPSPG=ZSPSPG,&
             & PSPDIV=PSPDIV,PSPT=PSPT, PSPSP=PSPSP)
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('EBALVERT',1,ZHOOK_HANDLE)
END SUBROUTINE EBALVERT
