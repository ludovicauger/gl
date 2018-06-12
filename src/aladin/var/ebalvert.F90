SUBROUTINE EBALVERT(YDLAP,YDLEP,PSPZZP,YDSPEC,LDJBBAL,PSPDIV,PSPT,PSPSP,&
      & LXCNTBAL)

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
USE YEMVARGP , ONLY : LSTBALB,LSTBALC,LSTBALD,LSTBALF,LSTBALE,LSTBALG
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
LOGICAL  , OPTIONAL, INTENT(IN)   :: LXCNTBAL

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKSTAR, IM, IN, JSP , IRANKQ, I, J
REAL(KIND=JPRB) :: ZTPS(NFLEVG+1),ZDIV(NFLEVG),ZHUM(NFLEVG)
REAL(KIND=JPRB) :: ZSP(NSPEC2)
REAL(KIND=JPRB) :: ZSZPG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V), ZSPSPG(NSPEC2V)
REAL(KIND=JPRB) :: ZSDIVG(NFLEVG,NSPEC2V), ZSGFLG(NFLEVG,NSPEC2V,1), ZGFL(NFLEVG,NSPEC2,1)
REAL(KIND=JPRB) :: ZVARPB(NFLEVG,NFLEVG), ZVARDIV(NFLEVG,NFLEVG), &
      & ZVARTEM(NFLEVG,NFLEVG), ZVARPS(NFLEVG,1), ZPSPB(1,NFLEVG), &
      & ZPSDIV(1,NFLEVG) 
REAL(KIND=JPRB) :: ZVAR1(NFLEVG), ZVAR2(NFLEVG), ZVAR3(NFLEVG), ZVAR4(NFLEVG), &
      & ZM1,ZM2
LOGICAL         :: LLJBBAL, LLCNTBAL
INTEGER(KIND=JPIM) :: INDBAL(6), INDB,INDC,INDD,INDF,INDE,INDG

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
write(NULOUT,*) 'EBALVERT:INDBAL ', LLCNTBAL, INDBAL(:)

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
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSP,IN,IM,IKSTAR,ZHUM,ZTPS,ZDIV)
DO JSP=1,NSPEC2V
  IN=YDLAP%NVALUE(JSP+NPTRSV(MYSETN)-1)
  IM=YDLEP%MVALUE(JSP+NPTRSV(MYSETN)-1)
  IKSTAR=FKSTAR(IN,IM,NSMAX,NMSMAX)

!  2.1  humidity

  DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%SHUM(I,J,IKSTAR)
      ZVARDIV(I,J)=JB_STRUCT%JB_DATA%SHUM(I,NFLEVG+J,IKSTAR)
      ZVARTEM(I,J)=JB_STRUCT%JB_DATA%SHUM(I,2*NFLEVG+J,IKSTAR)
      ZVARPS(I,1)=JB_STRUCT%JB_DATA%SHUM(I,3*NFLEVG+1,IKSTAR)
   ENDDO
  ENDDO

  DO I = 1,NFLEVG
    ZVAR1(I) = 0.
    ZVAR2(I) = 0.
    ZVAR3(I) = 0.
    ZVAR4(I) = 0.
    DO J = 1, NFLEVG
      ZVAR1(I) = ZVAR1(I) + INDBAL(INDF)*ZVARPB(I,J)*ZSZPG(J,JSP)
      ZVAR2(I) = ZVAR2(I) + INDBAL(INDE)*ZVARDIV(I,J)*ZSDIVG(J,JSP)
      ZVAR3(I) = ZVAR3(I) + INDBAL(INDG)*ZVARTEM(I,J)*ZSPTG(J,JSP)
    ENDDO
    ZVAR4(I) = INDBAL(INDG)*ZVARPS(I,1)*ZSPSPG(JSP) 
    ZHUM(I) = ZVAR1(I) + ZVAR2(I) + ZVAR3(I) + ZVAR4(I)
  ENDDO
  


  ZSGFLG(1:NFLEVG,JSP,IRANKQ) = ZSGFLG(1:NFLEVG,JSP,IRANKQ)+ZHUM(1:NFLEVG)


!  2.2  T,ps

  DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%STPS(I,J,IKSTAR)
      ZVARDIV(I,J)=JB_STRUCT%JB_DATA%STPS(I,NFLEVG+J,IKSTAR)
   ENDDO
   ZPSPB(1,J) = JB_STRUCT%JB_DATA%STPS(NFLEVG+1,J,IKSTAR)
   ZPSDIV(1,J) = JB_STRUCT%JB_DATA%STPS(NFLEVG+1,NFLEVG+J,IKSTAR)
  ENDDO

  DO I = 1,NFLEVG
  ZVAR1(I) = 0.
  ZVAR2(I) = 0.
   DO J=1, NFLEVG
    ZVAR1(I) = ZVAR1(I) + INDBAL(INDB)*ZVARPB(I,J)*ZSZPG(J,JSP)
    ZVAR2(I) = ZVAR2(I) + INDBAL(INDC)*ZVARDIV(i,J)*ZSDIVG(J,JSP)
   ENDDO
   ZTPS(I) = ZVAR1(I) + ZVAR2(I)
  ENDDO
  ZM1 = 0.
  ZM2 = 0.
  DO J=1,NFLEVG
   ZM1 = ZM1 + INDBAL(INDB)*ZPSPB(1,J)*ZSZPG(J,JSP)
   ZM2 = ZM2 + INDBAL(INDC)*ZPSDIV(1,J)*ZSDIVG(J,JSP)
  ENDDO
  ZTPS(NFLEVG+1) = ZM1 + ZM2

  ZSPTG(1:NFLEVG,JSP) = ZSPTG(1:NFLEVG,JSP)+ZTPS(1:NFLEVG)
  ZSPSPG(JSP)         = ZSPSPG(JSP)+ZTPS(NFLEVG+1)

!  2.3  divergence

 DO J = 1,NFLEVG
   DO I = 1, NFLEVG
      ZVARPB(I,J)=JB_STRUCT%JB_DATA%SDIV(I,J,IKSTAR)
   ENDDO
  ENDDO

  DO I = 1,NFLEVG
  ZVAR1(I) = 0.
   DO J=1, NFLEVG
    ZVAR1(I) = ZVAR1(I) + INDBAL(INDD)*ZVARPB(I,J)*ZSZPG(J,JSP)
   ENDDO
   ZDIV(I) = ZVAR1(I)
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
