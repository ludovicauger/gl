!OPTIONS XOPT(NOEVAL)
SUBROUTINE HLCLDIAG ( nhor, nlev , kstart , kstop, t    ,  &
    &                 q   , cw   , pf     , dpf  , hybf ,  &
    &                 locw,                                &
!   -- OUTPUT --
    &                 clq , cice , totcov)

!     Purpose:
!     --------
!     *HLCLDIAG* :  Provides cloud information to the radiation scheme.

!     Interface:
!     ----------
!     variable        type         content
!     ========        ====         =======
!     nhor            input        Number of horizontal grid points pro-
!                                  cessed at a time.
!     nlev            input        Number of vertical levels
!     kstart          input        Starting index for horizontal loops
!     kstop           input        Ending index for horizontal loops
!     t               input        Layer temperature (K)

!     q               input        Layer specific humidity (kg/kg)
!     cw              input        Layer specific cloud cond. (lq+ice). (kg/kg)
!     pf              input        Pressure (Pa) at model full levels.
!     dpf             input        Pressure difference between model
!                                  half levels.

!     locw            input        Switch for cloud water availabilty
!                                  condensation.
!     hybf            input        Hybrid levels (full)
!     ----------------------------------------------------------------
!     clq             output       Layer specific cloud water (liquid).(kg/kg)
!     cice            output       Layer specific cloud ice.(kg/kg)
!     totcov          output       Fractional cloud cover for each
!                                  model layer
!     ----------------------------------------------------------------
!     csusa(1:NLEV)  work Constant array involved in estimating
!                         layer integrated cloud water, when cloud water is not
!                         an explicit forecast variable.

!     Externals:
!     ----------

!     Modules YHLCONST, YHLCOND

!     Method:
!     -------
!     This subroutine combines the routine CLOUD.f and
!     cloud diagnostics from RADIA.f  

!       I) If combined cloud condensate is available
!      ---> Split it into liquid and ice by using probability
!           for ice (from YHLCOND).
!      II) Cloud condensate unavailable.
!      ---> Diagnose cloud condenstate by using q.
!      ---> Split it in liquid and ice parts (see II).
!      ---> Diagnose the total cloud cover (former CLOUD.f).
!     III) If cloud liquid and ice is available --> Do not call.


!     Reference:
!     ----------

!     Author:
!     -------

!     Modifications:
!     --------------
!     04-Oct-2005    S.Niemela, FMI   Original version for HIRLAM and
!                                     ARPEGE/IFS/ALADIN
!     End modifications
!     --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YHLCONST  ,ONLY : TMELT, EPSILO
USE YHLCOND   ,ONLY : PRBICE, DTTABL

IMPLICIT NONE

! INPUT AND OUTPUT VARIABLES
INTEGER(KIND=JPIM), INTENT(IN)    :: nhor
INTEGER(KIND=JPIM), INTENT(IN)    :: nlev
INTEGER(KIND=JPIM), INTENT(IN)    :: kstart
INTEGER(KIND=JPIM), INTENT(IN)    :: kstop

REAL(KIND=JPRB),    INTENT(IN)    :: t(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: q(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: cw(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: pf(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: dpf(nhor,nlev)
REAL(KIND=JPRB),    INTENT(IN)    :: hybf(nlev)

LOGICAL,            INTENT(IN)    :: locw

REAL(KIND=JPRB),    INTENT(OUT)   :: clq(nhor,nlev)
REAL(KIND=JPRB),    INTENT(OUT)   :: cice(nhor,nlev)
REAL(KIND=JPRB),    INTENT(OUT)   :: totcov(nhor,nlev)


! OTHER VARIABLES
INTEGER(KIND=JPIM) :: jk, jl, jintt

REAL(KIND=JPRB)    :: fice
REAL(KIND=JPRB)    :: csusa
REAL(KIND=JPRB)    :: zcw1(nhor,nlev)
REAL(KIND=JPRB)    :: zq(nhor,nlev)

REAL(KIND=JPRB)    :: zcons,acrit,zrelh,zrelhc,zrelhi,zcl

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "hlesat.h"
! -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HLCLDIAG',0,ZHOOK_HANDLE)

! ------------------------------
! definition of local constants.
! ------------------------------
acrit=1._JPRB
zcons=epsilo*acrit
zrelhc=0.9_JPRB
zrelhi=1._JPRB/(1._JPRB-zrelhc)

! Initialize output arrays
DO jk=1,nlev
  DO jl=kstart,kstop
    clq(jl,jk)    = 0.0_JPRB
    cice(jl,jk)   = 0.0_JPRB
    totcov(jl,jk) = 0.0_JPRB
  ENDDO
ENDDO


IF ( locw ) THEN

  DO jk=1,nlev
    DO jl=kstart,kstop

      zcw1(jl,jk) = cw(jl,jk)

    ENDDO
  ENDDO


ELSE ! .NOT.locw

!     -----------------------------------------------------------------
!     Security check for negative humidity.
!     -----------------------------------------------------------------
  DO jk=1,nlev
    DO jl=kstart,kstop

      zq(jl,jk)=MAX(q(jl,jk),0._JPRB)

    ENDDO
  ENDDO

  DO jk=1,nlev
!   -----------------------------------------------------
!   Constant array "csusa(jk)" involved in estimating
!   layer integrated cloud water, when cloud water is not
!   an explicit forecast variable.
!   -----------------------------------------------------
    csusa = 0.10_JPRB -0.05_JPRB*hybf(jk)

    DO jl=kstart,kstop
      zcw1(jl,jk) = csusa * zq(jl,jk)

!     ------------------------------------------------------
!     determination of cloud cover 'totcov(jl,jk)'.
!     ------------------------------------------------------
!     zrelh=relative humidity/acrit= "effective" relative humidity

      zrelh = zq(jl,jk)*pf(jl,jk)/(esat(t(jl,jk))*zcons)
      zcl = ( zrelh-zrelhc ) * zrelhi

!     note that totcov(jl,1)=0., since pf(jl,1)=0. => zrelh=0.
      totcov(jl,jk)=(MIN(MAX(zcl,0._JPRB),1._JPRB))**2

    ENDDO

  ENDDO

ENDIF 


DO jk=1,nlev
  DO jl=kstart,kstop

!lr ice probability prbice given in SUHLCOND (module YHLCOND)
    jintt = MAX(1_JPIM,1_JPIM + INT((tmelt - t(jl,jk))/dttabl))
    jintt = MIN(jintt, 1750_JPIM)
    fice  = prbice(jintt)

    cice(jl,jk) = fice*zcw1(jl,jk)
    clq(jl,jk)  = (1.0_JPRB-fice)*zcw1(jl,jk)
 
  ENDDO
ENDDO


IF (LHOOK) CALL DR_HOOK('HLCLDIAG',1,ZHOOK_HANDLE)
END SUBROUTINE HLCLDIAG
