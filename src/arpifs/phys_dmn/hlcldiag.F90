! Library:phys $Id: hlcldiag.F90 5126 2007-05-11 16:21:54Z towil $
!
!OPTIONS XOPT(NOEVAL)
SUBROUTINE HLCLDIAG ( nhor   , nlev  , kstart , kstop, t    ,  &
    &                 q      , cw    , pf     , dpf  , hybf ,  &
    &                 locw   , ldcov , loci   ,                &
!   -- IN-/OUTPUT --
    &                 totcov , cice  ,                         &
!   -- OUTPUT --
    &                 clq    )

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
!     ldcov           input        Switch for total cloud cover availabilty
!     loci            input        Switch for cloud ice availabilty
!     hybf            input        Hybrid levels (full)
!     ----------------------------------------------------------------
!     totcov          in-/output   Fractional cloud cover for each
!                                  model layer
!     cice            in-/output   Layer specific cloud ice.(kg/kg)
!     clq             output       Layer specific cloud water (liquid).(kg/kg)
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

!       I) If combined cloud condensate is available (locw = .TRUE.)
!      ---> Split it into liquid and ice by using probability
!           for ice (from YHLCOND) or use cloud ice (loci = .TRUE.)
!      II) Cloud condensate unavailable (locw = .FALSE.).
!      ---> Diagnose cloud condenstate by using q.
!      ---> Split it in liquid and ice parts (see II).
!      III)If totcov not available from condensation (ldcov = .FALSE.) 
!      ---> Diagnose the total cloud cover (former CLOUD.f).


!     Reference:
!     ----------

!     Author:
!     -------

!     Modifications:
!     --------------
!     04-Oct-2005    S.Niemela, FMI   Original version for HIRLAM and
!                                     ARPEGE/IFS/ALADIN
!     19-Oct-2005    S.Niemela        ldcov added as input parameter.
!     10-Sep-2006    L.Rontu, FMI     allow for input cloud ice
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
LOGICAL,            INTENT(IN)    :: loci
LOGICAL,            INTENT(IN)    :: ldcov

REAL(KIND=JPRB),    INTENT(INOUT) :: totcov(nhor,nlev)
REAL(KIND=JPRB),    INTENT(OUT)   :: clq(nhor,nlev)
REAL(KIND=JPRB),    INTENT(OUT)   :: cice(nhor,nlev)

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
!   -----------------------------------------------------------------
!   Security check for negative humidity.
!   -----------------------------------------------------------------
    zq(jl,jk)=MAX(q(jl,jk),0._JPRB)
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
    ENDDO

  ENDDO

ENDIF 

! Split the cloud condensate to liquid and ice.
IF (.not.loci) then

  DO jk=1,nlev
    DO jl=kstart,kstop

      ! Ice probability prbice given in SUHLCOND (module YHLCOND)

       jintt = MAX(1_JPIM,1_JPIM + INT((tmelt - t(jl,jk))/dttabl))
       jintt = MIN(jintt, 1750_JPIM)
       fice  = prbice(jintt)

       cice(jl,jk) = fice*zcw1(jl,jk)
       clq(jl,jk)  = (1.0_JPRB-fice)*zcw1(jl,jk)
       
    ENDDO
 ENDDO

ELSE

! input = total cloud condensate and cloud ice, output = liquid and ice

  DO jk=1,nlev
    DO jl=kstart,kstop
      clq(jl,jk)= zcw1(jl,jk)-cice(jl,jk)
   ENDDO
ENDDO
    
ENDIF ! cloud ice and liquid split 

IF (.NOT.ldcov) THEN
  DO jk=1,nlev
    DO jl=kstart,kstop
!       ------------------------------------------------------
!       determination of cloud cover 'totcov(jl,jk)'.
!       ------------------------------------------------------
!       zrelh=relative humidity/acrit= "effective" relative humidity

        zrelh = zq(jl,jk)*pf(jl,jk)/(esat(t(jl,jk))*zcons)
        zcl = ( zrelh-zrelhc ) * zrelhi

!       note that totcov(jl,1)=0., since pf(jl,1)=0. => zrelh=0.

        totcov(jl,jk)=(MIN(MAX(zcl,0._JPRB),1._JPRB))**2
    ENDDO
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('HLCLDIAG',1,ZHOOK_HANDLE)

END SUBROUTINE HLCLDIAG
