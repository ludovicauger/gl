  SUBROUTINE AER_REFL_TL( KDLEN  , KLEN  , KMXCOUNT, &
 &   PQF, PTF, PPRESH, PPRESF, &
 &   YDGEMSPROF, &
 &   PQF5, PTF5, PPRESH5, PPRESF5, &
 &   YDGEMSPROF5, &
 &   PSOLANG5, PVIEANG5, PDIFFANG5, & 
 &   PAERREFL ) 

!**** AER_REFL_TL *** TANGENT LINEAR OF OBSERVATION OPERATOR FOR AEROSOL REFLECTANCE

!     INTERFACE
!     ---------
!           MAIN CALLING ROUTINE THAT COMPUTES AEROSOL OPTICAL PROPERTIES AND CALLS 6S (RT6S_GEMS_TL)

!          *AER_REFL_TL* IS CALLED FROM *HOPTL*.

!     CALL AER_REFL_TL(KDLEN,ILEN,IMXCOUNT,ZQF5, ZTF5, ZPRESH5, ZPRESF5, ZGEMSPROF5, 
!                   &  ZDIFFANG5, ZSOLANG5, ZVIEANG5, & 
!                   &  ZQF, ZTF, ZPRESH, ZPRESF, ZGEMSPROF, ZXPP )
!     WHERE KDLEN      = First dimension: Max number of observations, this set (INPUT)
!           KLEN       = Number of aerosol reflectance obs (INPUT)
!           IMXCOUNT   = Number of channels (INPUT)
!           ZQF       =  Pert in Specific humidity at observation points, model levels (INPUT)
!           ZTF       =  Pert in Temperature at observation points, model levels (INPUT)
!           ZPRESH,ZPRESF =  Pert in  Half/Full level pressure values at obs points, model levels (INPUT)
!           ZGEMSPROF = Pert in GEMS variables (INPUT)
!           ZQF5       =  Traj. Specific humidity at observation points, model levels (INPUT)
!           ZTF5       =  Traj. Temperature at observation points, model levels (INPUT)
!           ZPRESH5,ZPRESF5 = Traj.   Half/Full level pressure values at obs points, model levels (INPUT)
!           ZGEMSPROF5 = Traj. GEMS variables (INPUT)
!           ZSOLANG5  = Traj. SOLAR ZENITH ANGLE (INPUT) - degrees
!           ZVIEANG5  = Traj. VIEWING ZENTIH ANGLE (INOUT) - degrees
!           ZDIFFANG5 = Traj. difference in azimuthal angle (radiants) (viewing minus solar azimuthal angle).
!           ZXPP     = Aerosol reflectance at different wavelengths (OUTPUT)


!     EXTERNALS
!     ---------
!           AER_OPT_PROP_TL - tangent linear of routine that computes and returns the aerosol optical 
!                             properties (extinction, single scattering albedo and asymmetry parameter)
!           RT6S_GEMS_TL     - tangent linear of routine that performs radiative transfer calculations. 
!                             For now, this is tuned to the MODIS instrument but it can be made more general.   


!     AUTHOR 
!     -------------
!          A.BENEDETTI - ECMWF 12.08.2008

!     MODIFICATIONS.
!     -------------

!      F. Vana  05-Mar-2015  Support for single precision

!--------------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL
USE RT6SVALUES, ONLY: KLON, KWL, KLEV, KNBMU, ZPI
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF

IMPLICIT NONE 

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN, KLEN  !NUMBER OF OBS POINTS
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXCOUNT     !NUMBER OF CHANNELS (WAVELENGTHS) 

REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PPRESH(KDLEN,0:YRDIMV%NFLEVG) ! PRESSURE ON HALF LEVELS PERTURBATION
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PPRESF(KDLEN,YRDIMV%NFLEVG)   ! PRESSURE ON FULL LEVELS PERTURBATION
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PTF(KDLEN,0:YRDIMV%NFLEVG)    ! temperature PERTURBATION
REAL(KIND=JPRB)   ,INTENT(INOUT)    :: PQF(KDLEN,0:YRDIMV%NFLEVG)    ! specific humidity PERTURBATION

TYPE (TYPE_GEMSPROF)   ,INTENT(INOUT) :: YDGEMSPROF(KDLEN,YGFL%NGEMS) ! GEMS VARIABLE PERTURBATION

REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESH5(KDLEN,0:YRDIMV%NFLEVG) ! PRESSURE ON HALF LEVELS FROM TRAJ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PPRESF5(KDLEN,YRDIMV%NFLEVG)   ! PRESSURE ON FULL LEVELS FROM TRAJ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTF5(KDLEN,0:YRDIMV%NFLEVG)    ! temperature FROM TRAJ
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQF5(KDLEN,0:YRDIMV%NFLEVG)    ! specific humidity FROM TRAJ

TYPE (TYPE_GEMSPROF)   ,INTENT(IN) :: YDGEMSPROF5(KDLEN,YGFL%NGEMS) ! GEMS VARIABLES FROM TRAJ

REAL(KIND=JPRB), INTENT(IN) :: PDIFFANG5(KDLEN), PSOLANG5(KDLEN), PVIEANG5(KDLEN)

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAERREFL(KDLEN,KMXCOUNT) ! AEROSOL REFLECTANCE PERTURBATION
                                                           !(FUNCTION OF HORIZONTAL POSITION AND CHANNEL #)

! LOCAL VARIABLES 
! Main driver

INTEGER(KIND=JPIM) :: JJ 
INTEGER(KIND=JPIM), PARAMETER :: IWAVLMX=7 ! Max number of MODIS channels
REAL(KIND=JPRB), DIMENSION(IWAVLMX) :: ZWAVL=(/0.469e-06, .550e-06, 0.167e-06, 0.865e-06,  &
     &                                         1.240e-06, 1.640e-06, 2.130e-06 /) ! MODIS wavelengths

REAL(KIND=JPRB) :: ZAUX, ZAUX5


! For AER_OPT_PROP_TL 

REAL(KIND=JPRB) :: ZAEREXT5(KDLEN,YRDIMV%NFLEVG,KMXCOUNT), ZAEROM5(KDLEN,YRDIMV%NFLEVG,KMXCOUNT), & 
     &             ZAERASY5(KDLEN,YRDIMV%NFLEVG,KMXCOUNT)  ! Trajectory

REAL(KIND=JPRB) :: ZAEREXT(KDLEN,YRDIMV%NFLEVG,KMXCOUNT), ZAEROM(KDLEN,YRDIMV%NFLEVG,KMXCOUNT), &
     &             ZAERASY(KDLEN,YRDIMV%NFLEVG,KMXCOUNT)   ! Perturbations

! For RT6S_GEMS 

INTEGER(KIND=JPIM) :: JLEV, JMU, JLEN

! Trajectory
REAL(KIND=JPRB) :: ZPROC5(KLON,KWL)           ! Auxiliary surface reflectance
REAL(KIND=JPRB) :: ZWL5(KWL)                  ! Channel wavelength
REAL(KIND=JPRB) :: ZZDIFFANG5(KLON), ZZSOLANG5(KLON), ZZVIEANG5(KLON) ! Satellite and solar viewing angles
REAL(KIND=JPRB) :: ZTRAY550_VERTIN5(KLON,0:KLEV),ZTAER_VERTIN5(KLON,0:KLEV,KWL)
REAL(KIND=JPRB) :: ZPHASEL_IN5(KLON,0:KLEV,KWL,KNBMU),ZPIZ_IN5(KLON,0:KLEV,KWL)
REAL(KIND=JPRB) :: ZREFLET5(KLON,KWL)

! Perturbations
REAL(KIND=JPRB) :: ZTAER_VERTIN(KLON,0:KLEV,KWL)
REAL(KIND=JPRB) :: ZPHASEL_IN(KLON,0:KLEV,KWL,KNBMU),ZPIZ_IN(KLON,0:KLEV,KWL)
REAL(KIND=JPRB) :: ZREFLET(KLON,KWL)

REAL(KIND=JPRB) :: ZHEYGR, ZHEYGR5, ZSTEP, ZANGLE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aer_opt_prop_tl.intfb.h"
#include "rt6s_gems_tl.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_REFL_TL',0,ZHOOK_HANDLE)
ASSOCIATE(NGEMS=>YGFL%NGEMS, &
 & NFLEVG=>YRDIMV%NFLEVG)


! Call tangent linear of aerosol optical depth routine
        CALL AER_OPT_PROP_TL( KDLEN  , KLEN  , KMXCOUNT, &
 &   PQF, PTF, PPRESH, PPRESF, &
 &   YDGEMSPROF, &
 &   ZAEREXT,ZAEROM, ZAERASY, &
 &   PQF5, PTF5, PPRESH5, PPRESF5, &
 &   YDGEMSPROF5, &
 &   ZAEREXT5,ZAEROM5, ZAERASY5 )


DO JJ=1,KMXCOUNT

ZWL5(1)=ZWAVL(JJ) ! Select JJ=2 for 550 nm 

 DO JLEN =1,KDLEN ! loop on number of observations 

    ZPROC5(1,1)=0.5  ! Surface reflectance - for now constant, but should be a function of wavelenght and
                    ! horizontal position such this:  ZPROC(1,1)= ZSURFREFL(JJ,JLEN) - this could be read
                    ! from a file or calculated from other model inputs: ask JEAN-JACQUES!!!

! Solar and satellite viewing angles 

    ZZDIFFANG5(1) = PDIFFANG5(JLEN)  ! For testing purposes this could be fixed to PI/2. 
    ZZSOLANG5(1)  = PSOLANG5(JLEN)   ! For testing purposes this could be fixed to =0.2   
    ZZVIEANG5(1)  = PVIEANG5(JLEN)   ! For testing purposes this could be fixed to =0.3

! Profile of aerosol extinction from aer_opt_prop
 ZTAER_VERTIN(1,1:KLEV,1) = ZAEREXT(JLEN, 1:KLEV, JJ)
 ZTAER_VERTIN(1,0,1)      = ZAEREXT(JLEN, 1, JJ) ! level 0 value is set equal to value for level 1

 ZTAER_VERTIN5(1,1:KLEV,1) = ZAEREXT5(JLEN, 1:KLEV, JJ) + 0.001
 ZTAER_VERTIN5(1,0,1)      = ZAEREXT5(JLEN, 1, JJ) ! level 0 value is set equal to value for level 1

! Rayleigh optical depth from Dutton et al. (1994)
 DO JLEV= 0, NFLEVG
  ZTRAY550_VERTIN5(1,JLEV) = (PPRESH5(JLEN,JLEV)/101325._JPRB) * 0.00877_JPRB * (ZWL5(1)*1.E06)** (-4.05_JPRB)
 ENDDO

 ZPIZ_IN(1,1:KLEV,1) = ZAEROM(JLEN, 1:KLEV, JJ)    ! For convenience this could be set to 0.98
 ZPIZ_IN(1,0,1)      = ZAEROM(JLEN, 1, JJ) ! level 0 value is set equal to value for level 1
 
 ZPIZ_IN5(1,1:KLEV,1) = ZAEROM5(JLEN, 1:KLEV, JJ)    ! For convenience this could be set to 0.98
 ZPIZ_IN5(1,0,1)      = ZAEROM5(JLEN, 1, JJ) ! level 0 value is set equal to value for level 1

! Phase function calculations using Heyney-Greenstein

   ZHEYGR = 0.0_JPRB
   ZHEYGR5 = 0.0_JPRB
   ZSTEP = 0.037

   DO JLEV = 1,NFLEVG
! BEN - Heyney-Greenstein phase function based on the asymmetry parameter g (ZAERASY)

    ZAUX  = ZAERASY(JLEN,JLEV,JJ)
    ZAUX5 = ZAERASY5(JLEN,JLEV,JJ)   

    ZANGLE = 3.034
     DO JMU = 2, KNBMU
      ZANGLE = ZANGLE - ZSTEP
  
      ZHEYGR5 = (1.-ZAUX5**2)/ &
        &       (1. + ZAUX5**2 - 2.0_JPRB * ZAUX5 * COS(ZANGLE) )**(3./2.)

      ZHEYGR = - ( 2.0_JPRB * ZAUX5 * ZAUX* (1+ZAUX5**2 -2.0_JPRB * ZAUX5 * COS(ZANGLE) )**(3./2.)  & 
      &     + (1.0_JPRB - ZAUX5**2) * (3._JPRB/2._JPRB)    &
      &     * ( 2._JPRB * ZAUX5 - 2._JPRB * COS(ZANGLE) )**(1./2.)*ZAUX  ) &
      &     / (1. + ZAUX5**2 - 2.0_JPRB * ZAUX5 * COS(ZANGLE) )**3

      ZPHASEL_IN5(1,JLEV,1,JMU) = ZHEYGR5
      ZPHASEL_IN(1,JLEV,1,JMU) = ZHEYGR
     ENDDO

! Phase function at scattering angle of 180 degrees
    ZPHASEL_IN5(1,JLEV,1,1) = (1.-ZAUX5**2)  / (1. + ZAUX5**2 - 2._JPRB * ZAUX5* COS(ZPI) )**(3./2.)

    ZPHASEL_IN(1,JLEV,1,1) = -( 2.0_JPRB *ZAUX5*ZAUX*(1+ZAUX5**2 -2.0_JPRB*ZAUX5*COS(ZPI) )**(3./2.)  &
      &     + (1.0_JPRB - ZAUX5**2) * (3._JPRB/2._JPRB)   &
      &     * ( 2._JPRB * ZAUX5 - 2._JPRB * COS(ZPI) )**(1./2.) * ZAUX  ) &
      &     / (1. + ZAUX5**2 - 2.0_JPRB * ZAUX5 * COS(ZPI) )**3

   ENDDO

 ZPHASEL_IN (:,0,:,:) = ZPHASEL_IN (:,1,:,:) ! level 0 value is set equal to value for level 1
 ZPHASEL_IN5 (:,0,:,:) = ZPHASEL_IN5 (:,1,:,:) ! level 0 value is set equal to value for level 1


 WRITE(NULOUT,*)'CALLING TANGENT LINEAT OF RT6S_GEMS '
  CALL RT6S_GEMS_TL(ZZDIFFANG5,ZZSOLANG5,ZZVIEANG5,ZWL5,ZPHASEL_IN5,ZPHASEL_IN,ZPIZ_IN5, ZPIZ_IN, &
      &            ZTRAY550_VERTIN5,ZTAER_VERTIN5,ZTAER_VERTIN,ZPROC5, &
      &            ZREFLET5, ZREFLET)
 WRITE(NULOUT,*) 'END OF TANGENT LINEAR OF RT6S_GEMS'

! BEN - Save reflectance perturbation

  PAERREFL(JLEN,JJ)  = ZREFLET(1,1) 

 ENDDO ! LOOP ON HORIZONTAL POINTS (JLEN) 
ENDDO ! LOOP ON CHANNELS  (JJ)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER_REFL_TL',1,ZHOOK_HANDLE)
END SUBROUTINE AER_REFL_TL
