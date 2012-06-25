!     ######spl
      MODULE MODI_EXP_DECAY_SOIL
!     ################
!
!
INTERFACE
!
      SUBROUTINE EXP_DECAY_SOIL_FR (HISBA, PF, PC1SAT, PC2REF, PD_G, PD_ICE, &
                                     PC4REF, PC3, PCONDSAT, PBCOEF, PKSAT_ICE ) 
!
CHARACTER(LEN=*)                  :: HISBA   ! hydrology/soil:
!                                            ! '2-L'  = single column
!                                            ! '3-L'  = root zone/baseflow layer
!                                            ! 'DIF'  = N-layer diffusion: Richard's Eq.
!
REAL, DIMENSION(:), INTENT(IN)    :: PF
!                                    PF = exponential decay factor (1/m)
!
REAL, DIMENSION(:), INTENT(INOUT) :: PC2REF,PC1SAT
!                                    PC1SAT  = C1 at saturation
!                                    PC2REF  = reference value of C2
!
REAL, DIMENSION(:,:),INTENT(INOUT):: PCONDSAT
REAL, DIMENSION(:,:), INTENT(IN)  :: PBCOEF
!                                    PCONDSAT  = hydraulic conductivity at saturation (m s-1)
!                                    PBCOEF    = b-parameter (exponent for CH78 model)
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_G 
!                                    PD_G = Depth of bottom of Soil layers (m)
!
REAL, DIMENSION(:), INTENT(IN)    :: PD_ICE 
!                                    PD_ICE = depth of the soil column for
!                                             fraction of frozen soil calculation (m)

REAL, DIMENSION(:,:),INTENT(INOUT):: PC3
!                                    PC3 = C3 coef with exponential decay of hydraulic soil profil if HSOIL=DEC
!
REAL, DIMENSION(:), INTENT(INOUT) :: PC4REF
!                                    PC4REF = fiiting soil paramater for vertical diffusion (C4)
!                                             with exponential decay of hydraulic soil profil if HSOIL=DEC
!
REAL, DIMENSION(:), INTENT(OUT)   :: PKSAT_ICE
!                                    PKSAT_ICE = hydraulic conductivity at saturation (m s-1)
!                                                on frozen soil depth (Horton calculation)
!
END SUBROUTINE EXP_DECAY_SOIL_FR
!
SUBROUTINE EXP_DECAY_SOIL_DIF (PF,PD_G,PROOTFRAC,PCONDSAT)
!
REAL, DIMENSION(:), INTENT(IN)    :: PF
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_G, PROOTFRAC 
REAL, DIMENSION(:,:),INTENT(INOUT):: PCONDSAT
!
END SUBROUTINE EXP_DECAY_SOIL_DIF
!
END INTERFACE
!
!
END MODULE MODI_EXP_DECAY_SOIL
!
!     ######spl
      SUBROUTINE EXP_DECAY_SOIL_FR (HISBA, PF, PC1SAT, PC2REF, PD_G, PD_ICE, &
                                     PC4REF, PC3, PCONDSAT, PBCOEF, PKSAT_ICE ) 
!     ##########################################################################
!
!!****  *EXP_DECAY_SOIL_FR*  
!!
!!    PURPOSE
!!    -------
!
!     We caculate the hydraulic coductivity decay factor for each FR-coefficients.
!     Also, we redefine the surface hydraulic coductivity at saturation for
!     convective precipitation parametrisation.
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
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	B. Decharme     
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    17/11/03 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_SURF_PAR,ONLY : XUNDEF
USE MODD_SGH_PAR, ONLY : X2                                
USE MODD_CSTS,    ONLY : XDAY
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*)                  :: HISBA   ! hydrology/soil:
!                                            ! '2-L'  = single column
!                                            ! '3-L'  = root zone/baseflow layer
!                                            ! 'DIF'  = N-layer diffusion: Richard's Eq.
!
REAL, DIMENSION(:), INTENT(IN)    :: PF
!                                    PF = exponential decay factor (1/m)
!
REAL, DIMENSION(:), INTENT(INOUT) :: PC2REF,PC1SAT
!                                    PC1SAT  = C1 at saturation
!                                    PC2REF  = reference value of C2
!
REAL, DIMENSION(:,:),INTENT(INOUT):: PCONDSAT
REAL, DIMENSION(:,:), INTENT(IN)  :: PBCOEF
!                                    PCONDSAT  = hydraulic conductivity at saturation (m s-1)
!                                    PBCOEF    = b-parameter (exponent for CH78 model)
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_G 
!                                    PD_G   = Depth of bottom of Soil layers (m)
!
REAL, DIMENSION(:), INTENT(IN)    :: PD_ICE 
!                                    PD_ICE = depth of the soil column for
!                                             fraction of frozen soil calculation (m)

REAL, DIMENSION(:,:),INTENT(INOUT):: PC3
!                                    PC3 = C3 coef with exponential decay of hydraulic soil profil 
!
REAL, DIMENSION(:), INTENT(INOUT) :: PC4REF
!                                    PC4REF = fiiting soil paramater for vertical diffusion (C4)
!                                             with exponential decay of hydraulic soil profil 
!
REAL, DIMENSION(:), INTENT(OUT)   :: PKSAT_ICE
!                                    PKSAT_ICE = hydraulic conductivity at saturation (m s-1)
!                                                on frozen soil depth (Horton calculation)
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE :: ZD_G_TOT, ZC_DEPTH
!                                  ZD_G_TOT = depth of the soil column (m)
!                                  ZC_DEPTH = assumed as the depth where the vertical 
!                                             satured hydraulic conductivities reach
!                                             the compacted value given in Clapp and
!                                             Hornberger. (m)
!                                             For ISBA-FR, we take the root depth.
!
INTEGER                       :: INI
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_EXP_DECAY_SOIL:EXP_DECAY_SOIL_FR',0,ZHOOK_HANDLE)
INI=SIZE(PF(:))
!
ALLOCATE(ZC_DEPTH(INI))
ALLOCATE(ZD_G_TOT(INI))
!
ZD_G_TOT(:) = PD_G(:,2)
IF(HISBA=='3-L')ZD_G_TOT(:) = PD_G(:,3)
!
WHERE(ZD_G_TOT(:)/=XUNDEF)
!
!compacted depth
!
ZC_DEPTH(:) = PD_G(:,2)
!
!surface hydraulic conductivity at saturation
!
PCONDSAT(:,1) = PCONDSAT(:,1)*EXP(PF(:)*ZC_DEPTH(:))
!   
!mean hydraulic conductivity at saturation over the root zone
!   
PCONDSAT(:,2) = PCONDSAT(:,2)*( EXP(PF(:)*ZC_DEPTH)-EXP(PF(:)*(ZC_DEPTH(:)-PD_G(:,2))) )   &
                 /(PF(:)*PD_G(:,2)) 
!  
!mean hydraulic conductivity at saturation over the first soil centimeters
!(PCONDSAT(:,3) = the hydraulic conductivity at saturation without exponential decay)
!   
PKSAT_ICE(:) = PCONDSAT(:,3)*( EXP(PF(:)*ZC_DEPTH)-EXP(PF(:)*(ZC_DEPTH(:)-PD_ICE(:))) )   &
                /(PF(:)*PD_ICE(:)) 
!
!decay factor for C1 coef
!   
PC1SAT(:) = PC1SAT(:)*SQRT( EXP(-PF(:)*ZC_DEPTH(:)) )
!
!decay factor for C2 coef 
!
PC2REF(:)=PC2REF(:)+( PCONDSAT(:,2)-PCONDSAT(:,3) ) * XDAY/PD_G(:,2) 
!
!C3 coef with exponential decay in root soil layer 
!
PC3(:,1)=PC3(:,1)*( EXP(PF(:)*ZC_DEPTH(:))-EXP(PF(:)*(ZC_DEPTH(:)-PD_G(:,2))) ) / (PF(:)*PD_G(:,2))
!
ENDWHERE
!
IF(HISBA=='3-L')THEN
! 
   WHERE(PD_G(:,2)< ZD_G_TOT(:).AND.PD_G(:,2)/=XUNDEF)
!           
!  C3 coef with exponential decay in deep soil layer 
!
   PC3(:,2)=PC3(:,2)*( EXP(PF(:)*(ZC_DEPTH(:)-PD_G(:,2)))-EXP(PF(:)*(ZC_DEPTH(:)-ZD_G_TOT(:))) )      &
                      / (PF(:)*(ZD_G_TOT(:)-PD_G(:,2))) 
! 
!  decay factor for C4 coef
!      
   PC4REF(:)=PC4REF(:)*( EXP(PF(:)*(ZC_DEPTH(:)-PD_G(:,2)/X2))-EXP(PF(:)*(ZC_DEPTH(:)&
                        -((PD_G(:,2)+ZD_G_TOT(:))/2.))) ) * X2/(PF(:)*ZD_G_TOT(:))       
!
   ENDWHERE
!
ENDIF
!
DEALLOCATE(ZC_DEPTH)
DEALLOCATE(ZD_G_TOT)
IF (LHOOK) CALL DR_HOOK('MODI_EXP_DECAY_SOIL:EXP_DECAY_SOIL_FR',1,ZHOOK_HANDLE)
!
END SUBROUTINE EXP_DECAY_SOIL_FR
!
!-------------------------------------------------------------------------------
!
SUBROUTINE EXP_DECAY_SOIL_DIF (PF, PD_G, PROOTFRAC, PCONDSAT)
!     ##########################################################################
!
!!****  *EXP_DECAY_SOIL_DIF*  
!!
!!    PURPOSE
!!    -------
!
!     We caculate the hydraulic coductivity decay factor for each layers (for diffusion option).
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
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	B. Decharme     
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    17/11/03 
!-------------------------------------------------------------------------------
!
USE MODD_SGH_PAR, ONLY : X2  
USE MODD_SURF_PAR,ONLY : XUNDEF
!
!*      0.1    declarations of arguments
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
REAL, DIMENSION(:), INTENT(IN)    :: PF
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_G, PROOTFRAC 
REAL, DIMENSION(:,:),INTENT(INOUT):: PCONDSAT
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE :: ZD_G_MID, ZC_DEPTH
!
INTEGER                       :: I, INLVLD, IDEPTH, INI
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_EXP_DECAY_SOIL:EXP_DECAY_SOIL_DIF',0,ZHOOK_HANDLE)
INLVLD=SIZE(PD_G(:,:),2)
INI=SIZE(PF)
!
ALLOCATE(ZC_DEPTH(INI))
ALLOCATE(ZD_G_MID(INI))
!
ZC_DEPTH=0.0
!
!depth where the vertical satured hydraulic conductivities reach
!the compacted value given in Clapp and Hornberger (root depth)
!
! We will use this when PROOTFRAC will be well defined
!DO I=1,INI
!   IF(PD_G(I,1)/=XUNDEF)THEN
!     DO IDEPTH=INLVLD,1,-1
!        IF(PROOTFRAC(I,IDEPTH)/=0.0)THEN
!          ZC_DEPTH(I)= PD_G(I,IDEPTH)
!          EXIT
!        ENDIF
!     ENDDO
!   ENDIF
!ENDDO
!
WHERE(ZC_DEPTH(:)==0.0.AND.PD_G(:,1)/=XUNDEF) ZC_DEPTH(:) = PD_G(:,INLVLD-1)   
!   
!first layer
!
WHERE(PD_G(:,1)/=XUNDEF) PCONDSAT (:,1) = PCONDSAT (:,1) * EXP(-((PD_G(:,1)/X2)-ZC_DEPTH(:))*PF(:))
!
!other layers
!
DO IDEPTH=2,INLVLD
!
   WHERE(PD_G(:,IDEPTH)/=XUNDEF)   
!           
!  here, ZD_G_MID is the depth to the mid-point layer 
!
   ZD_G_MID (:) = PD_G(:,IDEPTH-1) + (PD_G(:,IDEPTH)-PD_G(:,IDEPTH-1))/X2
!
   PCONDSAT (:,IDEPTH) = PCONDSAT (:,IDEPTH) * EXP(-(ZD_G_MID(:)-ZC_DEPTH(:))*PF(:))
!   
   ENDWHERE
!
ENDDO
!
DEALLOCATE(ZC_DEPTH)
DEALLOCATE(ZD_G_MID)
IF (LHOOK) CALL DR_HOOK('MODI_EXP_DECAY_SOIL:EXP_DECAY_SOIL_DIF',1,ZHOOK_HANDLE)
!
END SUBROUTINE EXP_DECAY_SOIL_DIF





