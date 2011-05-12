!     ####################
      MODULE MODI_SOILGRID
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################
!
!
INTERFACE
!
!
      SUBROUTINE SOILGRID( PSOILDEPTH, PD_G )
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:),   INTENT(IN)  :: PSOILDEPTH  ! total soil depth            (m)
!                                   
REAL, DIMENSION(:,:), INTENT(OUT) :: PD_G        ! depth of base of soil layers (m)
!
!
END SUBROUTINE SOILGRID
!
!
END INTERFACE
!
!
END MODULE MODI_SOILGRID
!     ##########################################################################
      SUBROUTINE SOILGRID( PSOILDEPTH, PD_G )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!     ##########################################################################
!
!!****  *SOILGRID*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the soil grid configuration using a simple
!     geometric relation for all sub-surface layers.
!     This algorithm assumes the total soil depth > 0 m
!         
!     
!!**  METHOD
!!    ------
!
!     Direct calculation
!
!!    EXTERNAL
!!    --------
!
!     None
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    Noilhan and Planton (1989)
!!    Belair (1995)
!!    Boone (2000)
!!    Boone et al. (2000)
!!    Habets et al. (2003)
!!      
!!    AUTHOR
!!    ------
!!	A. Boone           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    12/04/03 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:),   INTENT(IN)  :: PSOILDEPTH  ! total soil depth            (m)
!                                   
REAL, DIMENSION(:,:), INTENT(OUT) :: PD_G        ! depth of base of soil layers (m)
!
!
!*      0.2    declarations of local variables
!
INTEGER                           :: JJ, JNLVL
!
!
REAL, PARAMETER                   :: ZGRIDFACTOR = 3.0 ! soil depth factor
!                                                      ! of increase with depth
!                                                      ! for all *sub-surface* 
!                                                      ! layers. Note, uppermost
!                                                      ! layer fixed by other
!                                                      ! constraints.          (-)
!
REAL, PARAMETER                   :: ZD_G1 = 0.03      ! uppermost soil layer 
!                                                      ! thickness/depth       (m)
!                                                      ! Can not be too thin as 
!                                                      ! then definition of soil
!                                                      ! properties (i.e. phyiscal
!                                                      ! representation of) and 
!                                                      ! accuarcy of
!                                                      ! numerical solution come
!                                                      ! into question. If it is too
!                                                      ! thick, then resolution of
!                                                      ! diurnal cycle not as valid.
!                                                      ! Also chosen to comply with
!                                                      ! remotely sensed soil moisture.
!-------------------------------------------------------------------------------
!        0.     Initialization
!               --------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SOILGRID',0,ZHOOK_HANDLE)
JNLVL = SIZE(PD_G,2)
!
!-------------------------------------------------------------------------------
!
!*       1.     Assign soil layer depths
!               ------------------------
!               using a geometric relation
!               for layers 2...N
!               This is GENERAL rule.
!               Note that the first soil layer
!               is FIXED except for VERY thin
!               soils (see #3 below).
!
PD_G(:,1)     = ZD_G1
PD_G(:,JNLVL) = PSOILDEPTH(:)
!
DO JJ=JNLVL-1,2,-1
   PD_G(:,JJ) = PD_G(:,JJ+1)/ZGRIDFACTOR
ENDDO
!
!-------------------------------------------------------------------------------
!
!*       2.     When the soil is sufficiently thin
!               ------------------------------------------
!               We recalculate layer depths such
!               that all layer thicknesses are >= ZD_G1
!               We favor keeping a minimum grid thickness
!               OVER maintaining geometric relation
!               for increasingly thin soils. This means
!               that uppermost soil moisture is readily
!               comparable (i.e. for same layer thickness)
!               EVERYWHERE except for most thin soils (below).
!
DO JJ=1,JNLVL
   PD_G(:,JJ) = MAX(PD_G(:,JJ), JJ*ZD_G1)
ENDDO
!
!-------------------------------------------------------------------------------
!
!*       3.     In the LIMIT For extremely thin soils
!               ------------------------------------------
!               This should be a RARE occurance, but 
!               accounted for none-the-less ...:
!               hold the ratio between all layer 
!               thicknesses constant. 
!           
DO JJ=1,JNLVL
   WHERE(PSOILDEPTH(:) < JNLVL*ZD_G1)
      PD_G(:,JJ) = JJ*PSOILDEPTH/JNLVL
   END WHERE
ENDDO
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SOILGRID',1,ZHOOK_HANDLE)
END SUBROUTINE SOILGRID





