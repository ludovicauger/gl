SUBROUTINE TM5_BOUNDARY_CH4(KIDIA, KFDIA, KLON, PGELAT, PY0 , PTENCH4)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** Surface boundary conditions for CH4 as a function of latitude
!*** Note: currently no seasonal cycle nor annual changes are implemented
!
!--------------------------------------------------------------------------
!
!
!**   INTERFACE.
!     ----------
!          *TM5_boundary_ch4  IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! PY0(KLON)        : initial mass ratios OF TRACERS           (kg/kg)
!
!
! OUTPUTS:
! -------
! PTENCH4 (KLON)   : tendency  change (kg/kg/timestep)
!
! LOCAL:
! -------
!
!
!     AUTHOR.
!     -------
!        VINCENT HUIJNEN    *KNMI*
!        TM5-community    
!
!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-09-08



USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY : RMD, RPI    ! dry air molar mass
USE YOM_YGFL , ONLY : YCHEM
USE TM5_CHEM_MODULE, ONLY : ICH4

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON
REAL(KIND=JPRB),INTENT(IN)  :: PGELAT(KLON)    ! Latitude ( radians)
REAL(KIND=JPRB),INTENT(IN)  :: PY0(KLON)       ! initial concentrations
REAL(KIND=JPRB),INTENT(OUT) :: PTENCH4(KLON)   ! tendencies

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZLAT
!
! latitudinal distribution for spring.
!
 REAL(KIND=JPRB),PARAMETER, DIMENSION(90)  :: ZCH4_CLIMAT = (/ &
  &  1.559851e-06 ,  1.559854e-06 ,  1.559856e-06 ,  1.559858e-06 , &
  &  1.559861e-06 ,  1.559863e-06 ,  1.559866e-06 ,  1.559868e-06 , &
  &  1.559865e-06 ,  1.55985e-06 ,  1.559843e-06 ,  1.559866e-06 , &
  &  1.559936e-06 ,  1.560044e-06 ,  1.560173e-06 ,  1.560307e-06 , &
  &  1.56044e-06  ,  1.560581e-06 ,  1.560727e-06 ,  1.560872e-06 , &
  &  1.560972e-06 ,  1.561038e-06 ,  1.561164e-06 ,  1.561444e-06 , &
  &  1.561922e-06 ,  1.56254e-06 ,  1.563238e-06 ,  1.563956e-06 , &
  &  1.564711e-06 ,  1.565516e-06 ,  1.566338e-06 ,  1.567139e-06 , &
  &  1.567804e-06 ,  1.568446e-06 ,  1.569274e-06 ,  1.570457e-06 , &
  &  1.571618e-06 ,  1.573039e-06 ,  1.57528e-06  ,  1.578904e-06 , &
  &  1.584097e-06 ,  1.590248e-06 , 1.596654e-06 ,  1.602791e-06 , &
  & 1.609266e-06 ,  1.61574e-06 ,  1.621627e-06 ,  1.626396e-06 , &
  & 1.630144e-06 ,  1.633324e-06 ,  1.63639e-06  ,  1.639395e-06 , &
  &  1.641653e-06 ,  1.644221e-06 ,  1.648312e-06 ,  1.655409e-06 , &
  &  1.665519e-06 ,  1.67599e-06 ,  1.684078e-06 ,  1.687924e-06 , &
  &  1.688901e-06 ,  1.68855e-06 ,  1.688388e-06 ,  1.688531e-06 , &
  &  1.688139e-06 ,  1.688273e-06 ,  1.690017e-06 ,  1.694502e-06 , &
  &  1.700912e-06 ,  1.707341e-06 ,  1.711886e-06 ,  1.714026e-06 , &
  &  1.714807e-06 ,  1.714968e-06 ,  1.715227e-06 ,  1.715146e-06 , &
  &  1.714745e-06 ,  1.714698e-06 ,  1.715699e-06 ,  1.718382e-06 , &
  &  1.721814e-06 ,  1.724666e-06 ,  1.725661e-06 ,  1.724754e-06 , &
  &  1.722796e-06 ,  1.720587e-06 ,  1.718832e-06 ,  1.717206e-06 , &
  &  1.715557e-06 ,  1.713885e-06  /)

! scaling factor for CH4 concentrations post 2000 (approximately)
REAl(KIND=JPRB), PARAMETER :: fac_ch4 = 1.09_JPRB

! * counters
INTEGER(KIND=JPIM) :: JL,J_LAT

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_BOUNDARY_CH4',0,ZHOOK_HANDLE )

DO JL=KIDIA,KFDIA
    ZLAT=(180.0_JPRB/RPI)*PGELAT(JL)
    J_LAT = NINT((ZLAT + 90.0_JPRB ) / 2.0_JPRB + 1.0_JPRB)
    J_LAT = max(1_JPIM,min(J_LAT,90_JPIM))
!*  tendency (kg/kg)
    PTENCH4(JL)  =(ZCH4_CLIMAT(J_LAT)*fac_ch4*(YCHEM(ICH4) %RMOLMASS ) / RMD  -  PY0(JL))  
ENDDO


IF (LHOOK) CALL DR_HOOK('TM5_BOUNDARY_CH4',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_BOUNDARY_CH4

