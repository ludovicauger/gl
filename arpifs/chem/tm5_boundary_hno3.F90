

SUBROUTINE TM5_BOUNDARY_HNO3(YGFL,KIDIA,KFDIA,KLON,KMONTH,PGELAT,PHNO3,PO3,PTENHNO3)


!**   DESCRIPTION 
!     ----------
!
!   Part of TM5 routines for IFS chemistry: 
!--------------------------------------------------------------------------
!
!*** Stratospheric boundary conditions for HNO3 as a function of latitude and month
!
!--------------------------------------------------------------------------
!
!
!**   INTERFACE.
!     ----------
!          *TM5_boundary_hno3  IS CALLED FROM *CHEM_tm5*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! P03(KLON)        : initial mass ratios OF O3 TRACER           (kg/kg)
! PHN03(KLON)        : initial mass ratios OF HNO3 TRACER           (kg/kg)
!
!
! OUTPUTS:
! -------
! PTENHNO3 (KLON)   : tendency  change (kg/kg/timestep)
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



USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI    ! dry air molar mass
USE YOM_YGFL , ONLY : TYPE_GFLD
USE TM5_CHEM_MODULE, ONLY : IO3,IHNO3,UARS_HNO3_O3

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TYPE_GFLD)   ,INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON,KMONTH
REAL(KIND=JPRB),INTENT(IN)  :: PGELAT(KLON)   ! Latitude ( radians)
REAL(KIND=JPRB),INTENT(IN)  :: PO3(KLON)      ! initial concentrations
REAL(KIND=JPRB),INTENT(IN)  :: PHNO3(KLON)    ! initial concentrations
REAL(KIND=JPRB),INTENT(OUT) :: PTENHNO3(KLON) ! tendencies

! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB)    :: ZLAT


! * counters
INTEGER(KIND=JPIM) :: JL,J_LAT

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TM5_BOUNDARY_HNO3',0,ZHOOK_HANDLE )
ASSOCIATE(YCHEM=>YGFL%YCHEM)
DO JL=KIDIA,KFDIA
    ZLAT=(180.0_JPRB/RPI)*PGELAT(JL)
    J_LAT = NINT(ZLAT + 91.0_JPRB )
    J_LAT = MAX(1_JPIM,MIN(J_LAT,180_JPIM))
!*  tendency (kg/kg)
    PTENHNO3(JL) = (UARS_HNO3_O3(KMONTH,J_LAT)*PO3(JL)*YCHEM(IHNO3)%RMOLMASS /&
   &                YCHEM(IO3)%RMOLMASS  - PHNO3(JL))  
!*  Sensitivity test: set to zero the stratospheric HNO3 concentrations...
!    PTENHNO3(JL) = (0.0_JPRB - PHNO3(JL)) 
ENDDO


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TM5_BOUNDARY_HNO3',1,ZHOOK_HANDLE )

END SUBROUTINE TM5_BOUNDARY_HNO3
