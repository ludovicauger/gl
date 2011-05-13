!     ######spl
      MODULE MODI_HYDRO_SOILDIF
!     #########################
!
!
INTERFACE
!
!
      SUBROUTINE HYDRO_SOILDIF(PTSTEP,                                         &
                            PBCOEF,PWSAT,PCONDSAT,PMPOTSAT,PWFC,                 &
                            PDZG,PPG,PLETR,PLEG,PLEGI,PF2WGHT,                  &
                            PWG,PWGI,PTG,PPS,PF2,                               &
                            PWDRAIN,PDRAIN,PRUNOFF,HKSAT, PWWILT                ) 
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP ! Model time step (s)
!
REAL, DIMENSION(:), INTENT(IN)      :: PPS, PF2, PPG, PLETR, PLEG, PLEGI, PWDRAIN
!                                      PPS    = surface pressure (Pa)
!                                      PF2    = total water stress factor (-)
!                                      PPG    = throughfall rate: 
!                                               rate at which water reaches the surface
!                                               of the soil (from snowmelt, rain, canopy
!                                               drip, etc...) (kg m-2 s-1)
!                                      PLETR  = transpiration rate (W m-2)
!                                      PLEG   = bare-soil evaporation rate (W m-2)
!                                      PLEGI  = surface layer sublimation rate (W m-2)
!                                      PWDRAIN= minimum Wg for drainage (m3 m-3)
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PTG, PDZG
!                                      PTG = layer-average soil temperatures (K)
!                                      PDZG= soil layer thicknesses (m)
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PBCOEF, PWSAT, PCONDSAT, PMPOTSAT, PF2WGHT, PWFC
!                                      PWSAT    = porosity profile (m3 m-3)
!                                      PMPOTSAT = matric potential at saturation (m)
!                                      PCONDSAT = hydraulic conductivity at saturation (m s-1)
!                                      PBCOEF   = slope of the retention curve (-)
!                                      PF2WGHT  = root-zone transpiration weights (-)
!                                      PWFC     = field capacity water content (m3 m-3)
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PWG, PWGI
!                                      PWG  = volumetric liquid water content (m3 m-3) 
!                                      PWGI = volumetric ice content (m3 m-3)
!
REAL, DIMENSION(:), INTENT(OUT)     :: PDRAIN, PRUNOFF
!                                      PDRAIN   = drainage (flux out of model base) (kg m-2 s-1)
!                                      PRUNOFF  = runoff (due to saturation (lateral) (kg m-2 s-1)
!
CHARACTER(LEN=*),     INTENT(IN)    :: HKSAT    ! soil hydraulic profil option
!                                               ! 'DEF'  = ISBA homogenous soil
!                                               ! 'SGH'  = ksat exponential decay
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PWWILT
!                                      PWWILT = wilting point volumetric water
!                                             content (m3 m-3)
!
END SUBROUTINE HYDRO_SOILDIF
!
!
END INTERFACE
!
!
END MODULE MODI_HYDRO_SOILDIF
!     ######spl
      SUBROUTINE HYDRO_SOILDIF(PTSTEP,                                         &
                            PBCOEF,PWSAT,PCONDSAT,PMPOTSAT,PWFC,                 &
                            PDZG,PPG,PLETR,PLEG,PLEGI,PF2WGHT,                  &
                            PWG,PWGI,PTG,PPS,PF2,                               &
                            PWDRAIN,PDRAIN,PRUNOFF,HKSAT, PWWILT                ) 
!     ##########################################################################
!
!
!!****  *HYDRO_SOILDIF*  
!
!!    PURPOSE
!!    -------
!     This subroutine solves the 1-D (z) mass conservation equation
!     (mixed-form Richard's equation: tendency in terms of volumetric
!     water content, gradient in terms of matric potential)
!     for liquid water (using Darcy's Law for the vertical flux)
!     together with the Clapp and Hornberger (1978) simplification to
!     the Brooks and Corey (1966) empirical model for relating matric
!     potential and hydraulic conductivity to soil water content.
!     Any set of parameters can be used (eg. Clapp and Hornberger 1978;
!     Cosby et al. 1984; etc.) Modifications to the equations can be
!     made for the Van Genucten model/relationships. The equations
!     also incorporate vapor transfer for dry soils. The soil porosity
!     is modified in the presence of soil ice. Soil ice content
!     is also updated herein due to changes resulting from sublimation.
!     The layer averaged set of equations are time differenced
!     using an implicit time scheme. 
!     The equations/model *assume* a heterogeneous soil texture profile,
!     however, if the soil properties are homogeneous, the equations
!     collapse into the standard homogeneous approach (i.e. give the
!     same results as). 
!     The eqs are solved rapidly by taking advantage of the
!     fact that the matrix is tridiagonal. 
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
!!    USE MODD_CST
!!    USE MODI_TRIDIAG_GROUND
!!      
!!    REFERENCE
!!    ---------
!!
!!    Boone (2000)
!!    Boone et al. (2000)
!!      
!!    AUTHOR
!!    ------
!!	A. Boone          * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    16/02/00   Boone
!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,     ONLY : XLSTT, XRHOLW, XLVTT
USE MODD_ISBA_PAR, ONLY : XWGMIN
!
USE MODI_TRIDIAG_GROUND
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
REAL, INTENT(IN)                    :: PTSTEP ! Model time step (s)
!
REAL, DIMENSION(:), INTENT(IN)      :: PPS, PF2, PPG, PLETR, PLEG, PLEGI, PWDRAIN
!                                      PF2    = total water stress factor (-)
!                                      PPS    = surface pressure (Pa)
!                                      PPG    = rate at which water reaches the surface
!                                               of the soil (from snowmelt, rain, canopy
!                                               drip, etc...) (kg m-2 s-1)
!                                      PLETR  = transpiration rate (W m-2)
!                                      PLEG   = bare-soil evaporation rate (W m-2)
!                                      PLEGI  = surface layer sublimation rate (W m-2)
!                                      PWDRAIN= minimum Wg for drainage (m3 m-3)
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PTG, PDZG
!                                      PTG = layer-average soil temperatures (K)
!                                      PDZG= soil layer thicknesses (m)
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PBCOEF, PWSAT, PCONDSAT, PMPOTSAT, PF2WGHT, PWFC
!                                      PWSAT    = porosity profile (m3 m-3)
!                                      PMPOTSAT = matric potential at saturation (m)
!                                      PCONDSAT = hydraulic conductivity at saturation (m s-1)
!                                      PBCOEF   = slope of the retention curve
!                                      PF2WGHT  = root-zone transpiration weights
!                                      PWFC     = field capacity water content (m3 m-3)
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PWG, PWGI
!                                      PWG  = volumetric liquid water content (m3 m-3) 
!                                      PWGI = volumetric ice content (m3 m-3)
!
REAL, DIMENSION(:), INTENT(OUT)     :: PDRAIN, PRUNOFF
!                                      PDRAIN   = drainage (flux out of model base) (kg m-2 s-1)
!                                      PRUNOFF  = runoff (due to saturation (lateral) (kg m-2 s-1)
!
CHARACTER(LEN=*),     INTENT(IN)    :: HKSAT    ! soil hydraulic profil option
!                                               ! 'DEF'  = ISBA homogenous soil
!                                               ! 'SGH'  = ksat exponential decay
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PWWILT
!                                      PWWILT = wilting point volumetric water
!                                               content (m3 m-3)
!
!*      0.2    declarations of local variables
!
INTEGER                             :: JJ        ! loop control
!
INTEGER                             :: INLVLD    ! Number of grid layers
!
REAL                                :: ZICEFACT  ! freezing factor for soil layers
!
REAL, DIMENSION(SIZE(PDZG,1))    :: ZINFILTMAX, ZSFCRUN, ZEXCESS, ZLETR
!                                      ZINFILTMAX = maximum allowable infiltration rate
!                                                   (from Darcy's Law) (m s-1)
!                                      ZSFCRUN    = excess of throughfall over infiltration 
!                                                   (kg m-2 s-1)
!                                      ZEXCESS    = working variable: excess soil water
!                                                   which is used as a constraint 
!                                      ZLETR      = adjusted transpiration (normalized) (W m-2)
!                                      
!
REAL, DIMENSION(SIZE(PDZG,1),SIZE(PDZG,2)) :: ZWFLUX, ZDFLUXDT1, ZDFLUXDT2, ZWFLUXN
!                                      ZWFLUX    = vertical soil water flux (+ up) (m s-1)
!                                      ZDFLUXDT  = total vertical flux derrivative
!                                      ZDFLUXDT1 = vertical flux derrivative: dF_j/dw_j
!                                      ZDFLUXDT2 = vertical flux derrivative: dF_j/dw_j+1
!                                      ZWFLUXN   = vertical soil water flux at end of time 
!
REAL, DIMENSION(SIZE(PDZG,1))    :: ZWFLUX0, ZDFLUXDT20, ZWFLUXN0
!                                                  As above but at z=0 (surface)
!
REAL, DIMENSION(SIZE(PDZG,1),SIZE(PDZG,2)) :: ZPSI, ZPSIA, ZKA,                          &
                                        ZKA1, ZKA2, ZWSAT, ZWFC, ZHEAD,                   &
                                        ZVAPCOND, ZVAPCOND1, ZVAPCOND2, ZFRZ, ZPSII 
!                                      ZKA       = interfacial hydraulic conductivity (m s-1)
!                                                  at level z_j
!                                      ZKA1      = hydraulic conductivity using upper layer 
!                                                  texture properties (m s-1)
!                                      ZKA2      = "" lower layer texture properties (m s-1)
!                                      ZHEAD     = matric potential gradient (-)
!                                      ZWSAT     = ice modified soil porosity (m3 m-3)
!                                      ZWFC      = ice modified soil field capacity (m3 m-3)
!                                      ZFRZ      = diffusion coefficient for freezing (-)
!                                      ZVAPCOND  = vapor conductivity (m s-1) at level z_j
!                                      ZVAPCOND1 = vapor conductivity using upper layer 
!                                                  texture properties (m s-1)
!                                      ZVAPCOND2 = "" lower layer texture properties (m s-1)
!                                      ZPSII     = lower layer interpoled matric potential (m)
!
REAL, DIMENSION(SIZE(PDZG,1),SIZE(PDZG,2)) :: ZDKDT1, ZDKDT2, ZDHEADDT1, ZDHEADDT2
!                                      ZDKDT1    = hydraulic conductivity derrivative w/r/t
!                                                  upper layer water content
!                                      ZDKDT2    = "" lower layer water content
!                                      ZDHEADDT1 = matric potential gradient derrivative w/r/t
!                                                  upper layer water content
!                                      ZDHEADDT2 = "" lower layer water content
!                                                  
!
REAL, DIMENSION(SIZE(PDZG,1),SIZE(PDZG,2)) :: ZAMTRX, ZBMTRX, ZCMTRX, ZFRC, ZSOL, &
                                                     ZDZDIF, ZWORK1, ZWORK2, ZSGDRAIN 
!                                      ZAMTRX    = leftmost diagonal element of tri-diagonal
!                                                  coefficient matrix 
!                                      ZBMTRX    = center diagonal element (vector)
!                                      ZCMTRX    = rightmost diagonal element (vector)
!                                      ZFRC      = forcing function (vector)
!                                      ZSOL      = solution vector
!                                      ZDZDIF    = distance between the midpoints of 
!                                                  consecutive layers (m)
!                                      ZWORK1    = working variable for thickness-weighted averages
!                                      ZWORK2    = working variable for thickness-weighted averages
!                                      ZSGDRAIN  = sub-grid drainge (m s-1): calibration parameter
!
REAL, DIMENSION(SIZE(PDZG,1),SIZE(PDZG,2))  :: ZWLIM, ZWWILT
!
REAL, PARAMETER                     :: ZWGHT = 0.5  ! time scheme weight for calculating flux.
!                                                     varies from 0 (explicit time scheme)
!                                                     to 1 (backward difference implicit)
!                                                     Default is 1/2 (Crank-Nicholson)
!
REAL, PARAMETER                     :: ZEICE = 6.0  ! Ice vertical diffusion impedence factor 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
! 0. Initialization:
!    ---------------
!
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_SOILDIF:HYDRO_SOILDIF',0,ZHOOK_HANDLE)
INLVLD = SIZE(PDZG(:,:),2)
!
!
! 1. First adjust surface soil ice content for sublimation
!    -----------------------------------------------------
!
PWGI(:,1)    = PWGI(:,1) - PLEGI(:)*PTSTEP/(XLSTT*XRHOLW*PDZG(:,1))
!
! The remaining code in this block are merely constraints to ensure a highly
! accurate water budget: most of the time this code will not have any
! effect on the soil water profile.
!
! If sublimation causes all of the remaining ice to be extracted, remove
! some of the liquid (a correction): NOTE that latent heating already accounted
! for in sublimation term, so no need to alter soil temperature.
!
ZEXCESS(:)  = MAX(0.0,  - PWGI(:,1))
PWG(:,1)    = PWG(:,1)  - ZEXCESS(:)
PWGI(:,1)   = PWGI(:,1) + ZEXCESS(:)
!
! If sublimation is negative (condensation), make sure ice does not
! exceed maximum possible. If it does, then put excess ice into layer below:
! This correction should rarely if ever cause any ice accumulation in the
! sub-surface layer: this is especially true of deeper layers but it is
! accounted for none-the-less.
!
DO JJ=1,INLVLD-1
   ZEXCESS(:)   = MAX(0.0, PWGI(:,JJ) - (PWSAT(:,JJ)-XWGMIN) )
   PWGI(:,JJ)   = PWGI(:,JJ)   - ZEXCESS(:)
   PWGI(:,JJ+1) = PWGI(:,JJ+1) + ZEXCESS(:)*(PDZG(:,JJ)/PDZG(:,JJ+1))
ENDDO
ZEXCESS(:)      = MAX(0.0, PWGI(:,INLVLD) - (PWSAT(:,INLVLD)-XWGMIN) )
PWGI(:,INLVLD)  = PWGI(:,INLVLD)   - ZEXCESS(:)
PRUNOFF(:)      = ZEXCESS(:)*PDZG(:,INLVLD)*XRHOLW/PTSTEP
!
!
! 2. Modification/addition of frozen soil parameters
!    -----------------------------------------------
!
! Modify soil porosity as ice assumed to become part
! of solid soil matrix (with respect to liquid flow):
!
ZWSAT(:,:) = MAX(XWGMIN, PWSAT(:,:)-PWGI(:,:))
ZWFC(:,:)  = PWFC(:,:)*ZWSAT(:,:)/PWSAT(:,:)
ZWWILT(:,:)= PWWILT(:,:)*ZWSAT(:,:)/PWSAT(:,:)
!
IF(HKSAT=='SGH')THEN
  ZWLIM(:,:)=ZWWILT(:,:)
ELSE
  ZWLIM(:,:)=XWGMIN
ENDIF
!
! Factor from (Johnsson and Lundin 1991), except here it is normalized so that it
! goes to zero in the limit as all available pore space is filled up with ice.
! For now, a simple constant is used for all soils. Further modifications
! will be made as research warrents.
!
ZICEFACT    = 10.**(-ZEICE)
ZFRZ(:,:)   = 10.**(-ZEICE*(PWGI(:,:)/(PWSAT(:,:)-XWGMIN)))
ZFRZ(:,:)   = MIN(1., ZFRZ(:,:))
ZFRZ(:,:)   = (ZFRZ(:,:)-ZICEFACT)/(1.-ZICEFACT)
!
!
! 3.) Linear (in time) sub-grid drainage term (input in m3 m-3, converted to m s-1 herein)
!     (very simple way to take into account sub-grid
!      water table effects, pores, etc...):
!      Can be calibrated. Also, make this effect vanish/cease for 
!      extremely dry soil layers. This term/option is OFF if WDRAIN = 0.
!
DO JJ=1,INLVLD
   ZSGDRAIN(:,JJ) = PWDRAIN(:)
ENDDO
!
WHERE(ZSGDRAIN(:,:) > 0.0)
   ZSGDRAIN(:,:)  = PCONDSAT(:,:)*(((ZWFC(:,:)+ZSGDRAIN(:,:))/ZWSAT(:,:))**(2.*PBCOEF(:,:)+3.0)) ! (m s-1)
   ZSGDRAIN(:,:)  = ZSGDRAIN(:,:) * MAX(0.0, MIN(ZWFC(:,:),PWG(:,:))-ZWLIM)/(ZWFC(:,:)-ZWLIM)
END WHERE
!
!
! 4. Linearized water flux: values at "t"
!    ------------------------------------
!     calculate flux at the beginning of the time step:
!     first some preliminary computations:
!
! Distance between consecuative layer mid-points (m):
!
DO JJ=1,INLVLD-1
   ZDZDIF(:,JJ)  = 0.5*(PDZG(:,JJ)+PDZG(:,JJ+1))
ENDDO
ZDZDIF(:,INLVLD) = 0.5*PDZG(:,INLVLD)
!
! Matric potential (m) of each layer (Brooks and Corey 1966; 
! Clapp and Hornberger 1978):
!
ZPSI(:,:)        = PMPOTSAT(:,:)*( (PWG(:,:)/ZWSAT(:,:))**(-PBCOEF(:,:)) ) 
!
! Matric potential (m) at layer interfaces:
!
DO JJ=1,INLVLD-1
   ZPSII(:,JJ)  = ZPSI(:,JJ+1) - 0.5*ZDZDIF(:,JJ)  ! interpolate assuming hydrostatic equilibrium
ENDDO
ZPSII(:,INLVLD) = ZPSI(:,INLVLD)
!
ZPSIA(:,:)      = MAX(ZPSI(:,:), ZPSII(:,:))       ! now use upstream value to evaluate 
!                                                  ! hydraulic conductivity and vapor diffusion
!                                                  ! at layer interfaces.
!
!
! Next we evaluate the conductivies at the layer interface using
! the interpolated value of matric potential...but using a thickness
! weighted scheme in order to take into account heterogeneous texture profile.
! The ending 1 corresponds to the layer "above" and 2 to the layer "below"
! the interface in question.
! Note that if the soil texture profile is homogenous (i.e. constant with z),
! then ZKA = ZKA1 = ZKA2 and ZVAPCOND = ZVAPCOND1 = ZVAPCOND2
!
!
! Hydraulic conductivity (m s-1): Clapp and Hornberger (1978) modification
! to Brooks and Corey (1966) relationships (i.e. residual water content = 0)
!
ZKA1(:,:)        = PCONDSAT(:,:)*(MAX(1.,ZPSIA(:,:)/PMPOTSAT(:,:))           &
                    **(-(2.*PBCOEF(:,:)+3.)/PBCOEF(:,:))) 
DO JJ=1,INLVLD-1
   ZKA2(:,JJ)    = PCONDSAT(:,JJ+1)*(MAX(1.,ZPSIA(:,JJ)/PMPOTSAT(:,JJ+1))    &
                    **(-(2.*PBCOEF(:,JJ+1)+3.)/PBCOEF(:,JJ+1))) 
ENDDO
ZKA2(:,INLVLD)   = 0.0
!
!
! Vapor diffusion conductivity (m s-1)
!
DO JJ=1,INLVLD-1
   ZVAPCOND1(:,JJ) = VAPCONDCF(PTG(:,JJ),PWG(:,JJ),PWGI(:,JJ),ZPSIA(:,JJ),       &
                      PPS(:),PWSAT(:,JJ),PMPOTSAT(:,JJ),PBCOEF(:,JJ),PWFC(:,JJ)) 
   ZVAPCOND2(:,JJ) = VAPCONDCF(PTG(:,JJ+1),PWG(:,JJ+1),PWGI(:,JJ+1),ZPSIA(:,JJ), &
                      PPS(:),PWSAT(:,JJ+1),PMPOTSAT(:,JJ+1),PBCOEF(:,JJ+1),PWFC(:,JJ+1)) 
ENDDO
ZVAPCOND1(:,INLVLD) = 0.0 
ZVAPCOND2(:,INLVLD) = 0.0 
!
!
! Conductivities at layer interfaces using same interfacial potential
! and thickness weighting:
!
DO JJ=1,INLVLD-1
   ZWORK1(:,JJ)   = PDZG(:,JJ)  *ZKA1(:,JJ) 
   ZWORK2(:,JJ)   = PDZG(:,JJ+1)*ZKA2(:,JJ) 
ENDDO
ZWORK1(:,INLVLD)  = PDZG(:,INLVLD)*ZKA1(:,INLVLD) 
ZWORK2(:,INLVLD)  = 0.0
!
ZKA(:,:)          = (ZWORK1(:,:) + ZWORK2(:,:))/(2.*ZDZDIF(:,:))
!
DO JJ=1,INLVLD-1
   ZWORK1(:,JJ)   = PDZG(:,JJ)  *ZVAPCOND1(:,JJ) 
   ZWORK2(:,JJ)   = PDZG(:,JJ+1)*ZVAPCOND2(:,JJ) 
ENDDO
ZWORK1(:,INLVLD)  = 0.0
!
ZVAPCOND(:,:)     = (ZWORK1(:,:) + ZWORK2(:,:))/(2.*ZDZDIF(:,:))
!
!
! Potential gradient (dimensionless):
!
DO JJ=1,INLVLD-1
   ZHEAD(:,JJ)  = ZFRZ(:,JJ)*(ZPSI(:,JJ)-ZPSI(:,JJ+1))/ZDZDIF(:,JJ)
ENDDO
ZHEAD(:,INLVLD) = 0.0
!
!
! Total Sub-surface soil water fluxes (m s-1): (+ up, - down) using Darcy's
! Law with an added linear drainage term:
!
ZWFLUX(:,:)     = -( ZKA(:,:) + ZVAPCOND(:,:) )*ZHEAD(:,:) - ZKA(:,:) - ZSGDRAIN(:,:)
!
!
! Surface flux term (m s-1): Infiltration (and surface runoff)
! Surface fluxes are limited assuming water inflow rate can not exceed
! the saturated hydraulic conductivity. Darcy's law can be used,
! but linearization of this can pose some numerical problems. In fact,
! this type of runoff is rarely generated anyway but is accounted for
! to guarantee a high degree of accuracy in the water balance.
! Note: A modification for frozen soils: rainfall or snowmelt over very 
! frozen upper layers
! can result in too much infiltration/excess. Here the maximum infiltration
! is estimated using a simple forward approximation to uppermost soil moisture.
! As the maximum rate is explicit, there are no Jacobian elements to be added.
! The maximum possible rate is the minimum of this and the saturated hydraulic
! conductivity.
!
ZINFILTMAX(:)   = MIN(PCONDSAT(:,1),                   &
                   (MAX(0.0,ZWSAT(:,1)-PWG(:,1))*PDZG(:,1)/PTSTEP) + ZKA(:,1) ) 
!
ZWFLUX0(:)      = -MIN(PPG(:)/XRHOLW, ZINFILTMAX(:))
!
!
! 5. Linearized water flux: values at "t+dt"
!    ---------------------------------------
! Flux Derrivative terms:
!
! Matric potential:
!
DO JJ=1,INLVLD-1
   ZDHEADDT1(:,JJ)  = -ZFRZ(:,JJ)*PBCOEF(:,JJ)*ZPSI(:,JJ)/                 &
                        (ZDZDIF(:,JJ)*PWG(:,JJ)) 
   ZDHEADDT2(:,JJ)  =  ZFRZ(:,JJ)*PBCOEF(:,JJ+1)*ZPSI(:,JJ+1)/             &
                        (ZDZDIF(:,JJ)*PWG(:,JJ+1)) 
ENDDO
ZDHEADDT1(:,INLVLD) = 0.0
ZDHEADDT2(:,INLVLD) = 0.0
!
! Hydraulic conductivity:
! (as vapor conductivity has no bearing on numerical stability
! for the time steps considered (i.e. it changes slowly relative to
! the typical time steps used herein), and because its derrivative
! is complex, its derivative is neglected).
!
DO JJ=1,INLVLD-1
   WHERE(ZPSIA(:,JJ) == ZPSI(:,JJ) )
      ZWORK1(:,JJ)  = PDZG(:,JJ)  *(2.*PBCOEF(:,JJ)+3.)*ZKA1(:,JJ)/PWG(:,JJ)
      ZWORK2(:,JJ)  = PDZG(:,JJ+1)*(2.*PBCOEF(:,JJ)+3.)*ZKA2(:,JJ)/PWG(:,JJ)
      ZDKDT1(:,JJ)  = (ZWORK1(:,JJ)+ZWORK2(:,JJ))/(2.*ZDZDIF(:,JJ))
      ZDKDT2(:,JJ)  = 0.0
   ELSEWHERE
      ZWORK1(:,JJ)  = PDZG(:,JJ)  *(2.*PBCOEF(:,JJ)+3.)*ZKA1(:,JJ)/PWG(:,JJ+1)
      ZWORK2(:,JJ)  = PDZG(:,JJ+1)*(2.*PBCOEF(:,JJ)+3.)*ZKA2(:,JJ)/PWG(:,JJ+1)
      ZDKDT1(:,JJ)  = 0.0
      ZDKDT2(:,JJ)  = (ZWORK1(:,JJ)+ZWORK2(:,JJ))/(2.*ZDZDIF(:,JJ))
   END WHERE
ENDDO
ZDKDT1(:,INLVLD) = (2.*PBCOEF(:,INLVLD)+3.)*ZKA1(:,INLVLD)/PWG(:,INLVLD)
ZDKDT2(:,INLVLD) = 0.0
!
!
! Total Flux derrivative terms:
!
! Interior and at model base:
!
ZDFLUXDT1(:,:)     = -( (ZKA(:,:)+ZVAPCOND(:,:))*ZDHEADDT1(:,:)             &
                       + (ZHEAD(:,:) + 1.0)*ZDKDT1(:,:) ) 
ZDFLUXDT2(:,:)     = -( (ZKA(:,:)+ZVAPCOND(:,:))*ZDHEADDT2(:,:)             &
                       + (ZHEAD(:,:) + 1.0)*ZDKDT2(:,:) ) 
!
! At surface:
!
ZDFLUXDT20(:)      = 0.0
!
!
! 6. Jacobian Matrix coefficients
!    ----------------------------
!
ZAMTRX(:,1)      = 0.0
ZBMTRX(:,1)      = (PDZG(:,1)/PTSTEP) -                                     &
                    ZWGHT*(ZDFLUXDT1(:,1)-ZDFLUXDT20(:)) 
ZCMTRX(:,1)      = -ZWGHT*ZDFLUXDT2(:,1)
DO JJ=2,INLVLD-1
   ZAMTRX(:,JJ)  = ZWGHT*ZDFLUXDT1(:,JJ-1)
   ZBMTRX(:,JJ)  = (PDZG(:,JJ)/PTSTEP) -                                    &
                     ZWGHT*(ZDFLUXDT1(:,JJ)-ZDFLUXDT2(:,JJ-1))  
   ZCMTRX(:,JJ)  = -ZWGHT*ZDFLUXDT2(:,JJ)
ENDDO
ZAMTRX(:,INLVLD) = ZWGHT*ZDFLUXDT1(:,INLVLD-1)
ZBMTRX(:,INLVLD) = (PDZG(:,INLVLD)/PTSTEP) -                                &
                    ZWGHT*(ZDFLUXDT1(:,INLVLD)-ZDFLUXDT2(:,INLVLD-1))  
ZCMTRX(:,INLVLD) = 0.0 
!     
! Forcing function:
! Soil water sink terms: convert from (W m-2) and (kg m-2 s-1) to (m s-1)
!
ZLETR(:)      = PLETR(:)/(PF2(:)*XLVTT*XRHOLW)
!
! surface layer:
!
ZFRC(:,1)     = ZWFLUX(:,1) - ZWFLUX0(:) - PLEG(:)/(XLVTT*XRHOLW)  &
                             - PF2WGHT(:,1)*ZLETR(:) 
!
! sub-surface: vertical distribution of soil water extraction:
!
DO JJ=2,INLVLD
   ZFRC(:,JJ) = ZWFLUX(:,JJ) - ZWFLUX(:,JJ-1) - PF2WGHT(:,JJ)*ZLETR(:)
ENDDO
!
! 
! Solve Matrix Equation: tridiagonal system: solve for soil
! water (volumetric water content) tendencies:
!
CALL TRIDIAG_GROUND(ZAMTRX,ZBMTRX,ZCMTRX,ZFRC,ZSOL)
!
! Update liquid water content (m3 m-3):
!
PWG(:,:) = PWG(:,:) + ZSOL(:,:)
!
!
! 7. Final calculations and diagnostics:
!    -----------------------------------
!
! Lateral/supersaturated runoff (kg m-2 s-1):
!
DO JJ=1,INLVLD
    PRUNOFF(:) = PRUNOFF(:) + PDZG(:,JJ)*                                    &
                  MAX(0.0, PWG(:,JJ)-ZWSAT(:,JJ)) 
ENDDO
PWG(:,:)       = MIN(PWG(:,:),ZWSAT(:,:))
PRUNOFF(:)     = PRUNOFF(:)*XRHOLW/PTSTEP
!
!
! Outputs: 
!   
! First, final fluxes (at end of time step) (m s-1):
!
ZWFLUXN0(:)       = ZWFLUX0(:) + ZDFLUXDT20(:)*ZSOL(:,1)
DO JJ=1,INLVLD-1
   ZWFLUXN(:,JJ)  = ZWFLUX(:,JJ) +                                           &
                     (ZDFLUXDT1(:,JJ)*ZSOL(:,JJ)+ZDFLUXDT2(:,JJ)*ZSOL(:,JJ+1)) 
ENDDO
ZWFLUXN(:,INLVLD) = ZWFLUX(:,INLVLD) + ZDFLUXDT1(:,INLVLD)*ZSOL(:,INLVLD)
!
!   
! Water budget variables.
! Excess over infiltration: using point scale this type of
! runoff is most likely. When using sub-grid runoff option,
! it should be signifigantly less (or zero) (kg m-2 s-1):
!
ZSFCRUN(:)   = PPG(:) + (ZWGHT*ZWFLUXN0(:) + (1.-ZWGHT)*ZWFLUX0(:))*XRHOLW
!
! Drainage or baseflow out of bottom of model (slow time response) (kg m-2 s-1):
!
PDRAIN(:)    = -(ZWGHT*ZWFLUXN(:,INLVLD) + (1.-ZWGHT)*ZWFLUX(:,INLVLD))*XRHOLW
!
! Total fast(temporal)-response runoff (surface excess and saturated runoff) (kg m-2 s-1):
!
PRUNOFF(:)   = PRUNOFF(:) + ZSFCRUN(:)
!
! Final fluxes (if needed) over the time step (kg m-2 s-1)
! would be calculated as (for water budget checks) as
!
! F = [ wgt*F(t+dt) + (1.-wgt)*F(t) ]*XRHOLW
!
! Possible correction/Constraint application: 
! if the soil water happens to fall below the minimum, then
! extract needed water from the layer below: this should
! generally be non-existant: but added to ensure conservation
! even for the most extreme events.
!
 DO JJ=1,INLVLD-1
    ZEXCESS(:)  = MAX(0., XWGMIN  - PWG(:,JJ))
    PWG(:,JJ)   = PWG(:,JJ)   + ZEXCESS(:) 
    PWG(:,JJ+1) = PWG(:,JJ+1) - ZEXCESS(:)*PDZG(:,JJ)/PDZG(:,JJ+1)
 ENDDO
!
! NOTE, the following can permit a very small mass loss/conservation error.
! But negative moisture can arise for *completely* dry/dessicated soils 
! owing to the above check because vertical fluxes
! can be *very* small but nonzero. Here correct owing to
! small numerical drainage.
!
WHERE(PWG(:,INLVLD) < XWGMIN)
   PWG(:,INLVLD)   = XWGMIN
   PDRAIN(:)       = 0.0
END WHERE
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_SOILDIF:HYDRO_SOILDIF',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
CONTAINS
!
!
!####################################################################
!####################################################################
!####################################################################
FUNCTION VAPCONDCF(PTG,PWG,PWGI,PPSIA,PPS,                &
                    PWSAT,PMPOTSAT,PBCOEF,PWFC) RESULT(PVAPCOND) 
!
! Uses method of Braud et al. (1993) for
! vapor conductivity (m s-1)
!
USE MODD_CSTS,       ONLY : XMV, XMD, XTT, XP00, XG, XRV, XRHOLW
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODE_THERMOS
!
IMPLICIT NONE
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)      :: PTG,PWG,PWGI,PPSIA, &
                                        PPS,PWSAT,PMPOTSAT,PWFC,PBCOEF 
!
REAL, DIMENSION(SIZE(PPS))          :: PVAPCOND
!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PPS))          :: ZDVA, ZFVA, ZCHI, ZHUM, ZPV,   &
                                        ZESAT, ZQSAT, ZESATI,          &
                                        ZQSATI, ZWG 
!
! Parameters:
!
REAL, PARAMETER                     :: ZTORTY = 0.66         ! (-)
REAL, PARAMETER                     :: ZNV    = 1.88         ! (-)
REAL, PARAMETER                     :: ZCV    = 2.17e-5      ! (m2/s)
REAL, PARAMETER                     :: ZWK    = 0.05         ! (m3 m-3)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_SOILDIF:VAPCONDCF',0,ZHOOK_HANDLE)
ZDVA(:)     = XUNDEF
ZFVA(:)     = XUNDEF
ZCHI(:)     = XUNDEF
ZHUM(:)     = XUNDEF
ZPV(:)      = XUNDEF
ZQSAT(:)    = XUNDEF
ZQSATI(:)   = XUNDEF
ZESAT(:)    = XUNDEF
ZESATI(:)   = XUNDEF
!
PVAPCOND(:) = 0.0
!
! Only perform this computation if the soil is sufficiently
! dry (as otherwise the hydraulic conductivity dominates
! the diffusion coefficient). Arbitrarily base threshold on field
! capacity water content:
!
ZWG(:)         = PWG(:) + PWGI(:)
WHERE(ZWG(:)< PWFC(:) .AND. ZWG(:) > XWGMIN)
!
! Vapor pressure over liquid and solid water surfaces (Pa), respectively:
!
   ZQSAT(:)    = QSAT(PTG(:), PPS(:))
   ZESAT(:)    = ZQSAT(:)* PPS(:)/((XMV/XMD)+ZQSAT(:) *(1.-(XMV/XMD)))
!
   ZQSATI(:)   = QSATI(MIN(XTT,PTG(:)),PPS(:))
   ZESATI(:)   = ZQSATI(:)*PPS(:)/((XMV/XMD)+ZQSATI(:)*(1.-(XMV/XMD)))
!
! molecular diffusivity of water vapor (m2 s-1):
!
   ZDVA(:)     = ZCV*(XP00/PPS(:))*((PTG(:)/XTT)**ZNV)
!
! function of pore space: 
!
   ZFVA(:)     = (PWSAT(:) - ZWG(:))*(1.+(ZWG(:)/(PWSAT(:)-ZWK)))
   ZFVA(:)     = MIN(ZFVA(:),PWSAT(:))
!
! relative humidity of air in soil pores:
!
   ZHUM(:)     = MAX(0.001, EXP(PPSIA(:)*XG/(XRV*PTG(:))) )
!
! fraction of frozen water:
!
   ZCHI(:)     = PWGI(:)/ZWG(:)
!
! vapor pressure within pore space (Pa):
!
   ZPV(:)      = ZHUM(:)*(ZCHI(:)*ZESAT(:) + (1.-ZCHI(:))*ZESATI(:))
!
! vapor conductivity (kg m-2 s-1)
!
   PVAPCOND(:) = ZTORTY*PPS(:)*ZDVA(:)*ZFVA(:)*XG*ZPV(:)/                  &
                  ((PPS(:)-ZPV(:))*(XRV*XRV*PTG(:)*PTG(:))) 
!
! vapor conductivity (m s-1)
!
   PVAPCOND(:) = PVAPCOND(:)/XRHOLW
!
END WHERE
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_SOILDIF:VAPCONDCF',1,ZHOOK_HANDLE)
!
END FUNCTION VAPCONDCF
!
!
!
END SUBROUTINE HYDRO_SOILDIF 






