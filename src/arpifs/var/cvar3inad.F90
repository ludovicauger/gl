SUBROUTINE CVAR3INAD(YDCV,YDSPEC,PGP3,PGP2)

!     Purpose:
!     --------
!       Adjoint of "Apply SQRT(B) matrix to control vector".
!       Remark: content of this routine was in sqrtbinad.F90 until CY31.


!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       05-03-03: Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Pass a control vector rather than an array
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!        R. El khatib  04-08-05 Simplified interface to ebalbetaad
!        G. Faure      20-Jan-2006 Non linear and omega balances for LELAM
!        Elias Holm    08-10-20   Add jbchvariad call for variable              
!                                 transform (normalized humidity etc). 
!                                 Move Jb coordinate transform besides
!                                 fc-error denormalization in cvargpad.
!        Y.Tremolet    27-Nov-2008 Option for no balance in stratosphere 
!        David Tan     07-Dec-2009 Correct zu for balance in stratosphere 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMJG    , ONLY : JB_STRUCT ! LJBENER ,RAMENER  ,BFACT1   ,BFACT2   ,BFACT,
                                !,LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE
                                !,LJBBALBETA, LJB_UNIVARIATE, LBALSTRATO
                                !,NLEVBAL0, NLEVBAL1, LJB_NONLINEAR_CVHUM
                                !,LJB_NONLINEAR_CVO3
USE YOMSPJB  , ONLY : SP7VOR, SP7T
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2, NFLEVG
USE YOMMP    , ONLY : MYLEVS
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, DEALLOCATE_SPEC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB), INTENT(INOUT) :: PGP3(:,:,:),PGP2(:,:,:)

!     ------------------------------------------------------------------

TYPE(SPECTRAL_FIELD) :: YLUNBAL
INTEGER(KIND=JPIM) :: il, jl
REAL(KIND=JPRB) :: zb,zu
REAL(KIND=JPRB) :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "balnonlinad.intfb.h"
#include "balomegaad.intfb.h"
#include "balstatad.intfb.h"
#include "balvertad.intfb.h"
#include "sqrtbinad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertad.intfb.h"
#include "ebalnonlinad.intfb.h"
#include "ebalomegaad.intfb.h"
#include "jbchvariad.intfb.h"
#include "sualspajb.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR3INAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     1.    Gridpoint variable 'balance' transform and normalization
!           --------------------------------------------------------

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM .OR. &
  & JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3) THEN
  CALL JBCHVARIAD(YDSPEC%TEM,PGP3)
ENDIF

!     ------------------------------------------------------------------

! Switch off balance in stratosphere

IF (.NOT.JB_STRUCT%CONFIG%LBALSTRATO) THEN
  CALL SUALSPAJB(YLUNBAL)

  DO jl=1,NFLEVL
    il=MYLEVS(jl)
    IF (il<=JB_STRUCT%CONFIG%NLEVBAL0) THEN
      YLUNBAL%SP3D(jl,:,:) = YDSPEC%SP3D(jl,:,:)
      YDSPEC%SP3D(jl,:,:) = 0.0_JPRB
    ELSEIF (il<JB_STRUCT%CONFIG%NLEVBAL1) THEN
      zb=SQRT(REAL(il-JB_STRUCT%CONFIG%NLEVBAL0)/ &
        & REAL(JB_STRUCT%CONFIG%NLEVBAL1-JB_STRUCT%CONFIG%NLEVBAL0))
      zu=1.0_JPRB-zb*zb
      YLUNBAL%SP3D(jl,:,:) = zu * YDSPEC%SP3D(jl,:,:)
      YDSPEC%SP3D(jl,:,:) = zb * YDSPEC%SP3D(jl,:,:)
    ENDIF
  ENDDO
ENDIF

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.JB_STRUCT%CONFIG%LJB_UNIVARIATE .AND. &
  & .NOT.(JB_STRUCT%CONFIG%LJBENER.OR.(JB_STRUCT%CONFIG%RAMENER >= 0))) THEN
!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    IF (JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = YDSPEC%DIV(:,:)
      CALL EBALOMEGAAD (YDSPEC%VOR,YDSPEC%TEM,SP7VOR,SP7T,ZDIV)
    ENDIF
    CALL EBALVERTAD(ZZP,YDSPEC)
    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      CALL EBALNONLINAD (YDSPEC%VOR,SP7VOR,ZZP)
    ELSEIF (JB_STRUCT%CONFIG%LJBBALBETA) THEN
      CALL EBALBETAAD(YDSPEC%VOR,ZZP)
    ELSE
      CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,YDSPEC%VOR,ZZP, &
          &           JB_STRUCT%JB_DATA%BFACT)
    ENDIF
  ELSE
    IF (JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = YDSPEC%DIV(:,:)
      CALL BALOMEGAAD (YDSPEC%VOR,YDSPEC%TEM,SP7VOR,SP7T,ZDIV)
    ENDIF
    CALL BALVERTAD(ZZP,YDSPEC)
    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD (YDSPEC%VOR,SP7VOR,ZZP)
    ELSE
      CALL BALSTATAD (NFLEVL,NSMAX,NASM0,NSPEC2,YDSPEC%VOR,YDSPEC%DIV, &
                    & ZZP,JB_STRUCT%JB_DATA%BFACT1,JB_STRUCT%JB_DATA%BFACT2)
    ENDIF
  ENDIF
ENDIF

! Switch off balance in stratosphere
 
IF (.NOT.JB_STRUCT%CONFIG%LBALSTRATO) THEN
  DO jl=1,NFLEVL
    il=MYLEVS(jl)
    IF (il<=JB_STRUCT%CONFIG%NLEVBAL0) THEN
      YDSPEC%SP3D(jl,:,:) = 0.0_JPRB
    ELSEIF (il<JB_STRUCT%CONFIG%NLEVBAL1) THEN
      zb=SQRT(REAL(il-JB_STRUCT%CONFIG%NLEVBAL0)/ &
        & REAL(JB_STRUCT%CONFIG%NLEVBAL1-JB_STRUCT%CONFIG%NLEVBAL0))
      YDSPEC%SP3D(jl,:,:) = zb*YDSPEC%SP3D(jl,:,:)
    ENDIF
  ENDDO

  DO jl=1,NFLEVL
    il=MYLEVS(jl)
    IF (il<=JB_STRUCT%CONFIG%NLEVBAL1) THEN
      YDSPEC%SP3D(jl,:,:) = YDSPEC%SP3D(jl,:,:) + YLUNBAL%SP3D(jl,:,:)
    ENDIF
  ENDDO

  CALL DEALLOCATE_SPEC(YLUNBAL)
ENDIF

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------

CALL SQRTBINAD(YDCV,YDSPEC,PGP3,PGP2)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR3INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR3INAD
