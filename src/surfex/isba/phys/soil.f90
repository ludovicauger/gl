!     ################
      MODULE MODI_SOIL
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################
!
!
INTERFACE
!
!
      SUBROUTINE SOIL( HC1DRY, HSCOND, HSNOW_ISBA,                             &
                       PSNOWRHOM, PVEG,                                        &
                       PCGSAT, PCGMAX,                                         &
                       PC1SAT, PC2REF, PACOEF, PPCOEF, PCV,                    &
                       PPSN, PPSNG, PPSNV, PFFG, PFFV, PFF,                    &
                       PCG, PC1, PC2, PWGEQ, PCT, PCS, PFROZEN1,               &
                       PTG, PWG, PWGI,                                         &
                       PHCAPSOILZ, PCONDDRYZ, PCONDSLDZ,                       &
                       PBCOEF, PWSAT, PWWILT,                                  &
                       HKSAT, PCONDSAT, PFFG_NOSNOW, PFFV_NOSNOW               )
!
!
!*      0.1    declarations of arguments
!
!
CHARACTER(LEN=*),     INTENT(IN)   :: HC1DRY  ! C1 for dry soil formulation
!                                             ! 'DEF' Default: Giard and Bazile
!                                             ! 'GB93' Giordani 1993, Braud 1993
!                                             ! (discontinuous at WILT)
!
CHARACTER(LEN=*),     INTENT(IN)   :: HSCOND  ! thermal conductivity formulation
!                                             ! 'NP89':  Noilhan and Planton 
!                                             !  (1989: McCumber-Pielke (1981) and
!                                             !  Clapp and Hornberger (1978))
!                                             ! 'PL98' Method of Johansen (1975) as
!                                             ! presented by Peters-Lidard (JAS: 1998)
!
CHARACTER(LEN=*),     INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                               !         (Douville et al. 1995)
!                                               ! '3-L' = 3-L snow scheme (option)
!                                               !         (Boone and Etchevers 2000)
!
REAL, DIMENSION(:), INTENT(IN)    :: PSNOWRHOM
!                                      Prognostic variables of ISBA at 't-dt'
!                                      PSNOWRHOM = density of snow
!
REAL,               INTENT(IN)    :: PCGMAX
!                                      Maximum soil heat capacity
!
REAL, DIMENSION(:), INTENT(IN)    :: PVEG, PCGSAT, PC1SAT
REAL, DIMENSION(:), INTENT(IN)    :: PC2REF, PACOEF, PPCOEF, PCV
!                                      Soil and vegetation parameters
!                                      PVEG = fraction of vegetation
!                                      PCGSAT = soil thermal coefficient at saturation
!                                      PC1SAT = value of C1 at saturation
!                                      PC2REF = reference value of C2
!                                      PACOEF, PPCOEF = a and p coefficients for
!                                                       the wgeq formulation
!                                      PCV = the heat capacity of the vegetation
!
REAL, DIMENSION(:), INTENT(IN)    :: PPSN, PPSNG, PPSNV
!                                      PPSN = fraction of the grid covered by snow
!                                      PPSNG = fraction of the bare soil covered
!                                              by snow
!                                      PPSNV = fraction of the vegetation covered
!                                              by snow
!
REAL, DIMENSION(:), INTENT(IN)    :: PHCAPSOILZ, PCONDDRYZ, PCONDSLDZ 
!                                    PHCAPSOILZ = soil heat capacity [J/(K m3)]
!                                    PCONDDRYZ  = soil dry thermal conductivity 
!                                                 [W/(m K)] 
!                                    PCONDSLDZ  = soil solids thermal conductivity 
!                                                 [W/(m K)]
!
REAL, DIMENSION(:), INTENT(IN)    :: PBCOEF, PWSAT, PWWILT
!                                    PBCOEF   = b-parameter (-)
!                                    PWSAT    = porosity (m3/m3)
!                                    PWWILT   = wilting point volumetric water content(m3/m3)
!
REAL, DIMENSION(:), INTENT(IN)    :: PTG
!                                    PTG    = surface temperature (K)
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PWG, PWGI 
!                                    PWG    = soil liquid water content (m3/m3)
!                                    PWGI   = soil frozen water content (m3/m3)
!
REAL, DIMENSION(:), INTENT(OUT)   :: PCG, PC1, PC2, PWGEQ, PCT
REAL, DIMENSION(:), INTENT(OUT)   :: PCS, PFROZEN1
!                                      soil and snow coefficients
!                                      PCG = heat capacity of the bare soil
!                                      C1, C2 = coefficients for the moisture calculations
!                                      PWGEQ = equilibrium surface volumetric moisture
!                                      PCT = averaged heat capacity of the grid
!                                      PCS = heat capacity of the snow
!                                      PFROZEN1   = fraction of ice in superficial
!                                               soil
!
CHARACTER(LEN=*),     INTENT(IN)  :: HKSAT      ! soil hydraulic profil option
!                                               ! 'DEF'  = ISBA homogenous soil
!                                               ! 'SGH'  = ksat exponential decay
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PCONDSAT   ! hydraulic conductivity at saturation (m/s)
                                                ! use in the force restore scheme for
                                                ! calculate the exponential decay factor coefficients
!
!
REAL, DIMENSION(:), INTENT(IN)   :: PFFV, PFF, PFFG, PFFG_NOSNOW, PFFV_NOSNOW
!                                   PFFG = Floodplain fraction over the ground
!                                   PFFV = Floodplain fraction over vegetation
!                                   PFF  = Floodplain fraction at the surface
!
END SUBROUTINE SOIL
!
!
END INTERFACE
!
!
END MODULE MODI_SOIL
!     ##########################################################################

      SUBROUTINE SOIL( HC1DRY, HSCOND, HSNOW_ISBA,                             &
                       PSNOWRHOM, PVEG,                                        &
                       PCGSAT, PCGMAX,                                         &
                       PC1SAT, PC2REF, PACOEF, PPCOEF, PCV,                    &
                       PPSN, PPSNG, PPSNV, PFFG, PFFV, PFF,                    &
                       PCG, PC1, PC2, PWGEQ, PCT, PCS, PFROZEN1,               &
                       PTG, PWG, PWGI,                                         &
                       PHCAPSOILZ, PCONDDRYZ, PCONDSLDZ,                       &
                       PBCOEF, PWSAT, PWWILT,                                  &
                       HKSAT, PCONDSAT, PFFG_NOSNOW, PFFV_NOSNOW               )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!
!!****  *SOIL*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the coefficients related to the soil (i.e., CG, CT,
!     C1, C2, WGEQ) and to the snow canopy (i.e., Cs, ps, psng, psnv, and psnz0)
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
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!    Noilhan and Planton (1989)
!!    Belair (1995)
!!      
!!    AUTHOR
!!    ------
!!	S. Belair           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    13/03/95 
!!                  20/03/96      (Masson)  error in the threshold for PCG
!!                  04/09/98      (Masson)  error in C1 normalization
!!                  16/09/98      (Masson)  frozen water in the soil
!!                  07/10/98      (Masson)  new C1 formulation
!!                  26/11/98      (Boone)   C1 option (old vs new formulations)
!!                  15/03/99      (Boone)   Soil ice modifiactions: scale C1sat,
!!                                          use surface ice-weighted CG, GB method
!!                                          for dry conditions uses ZWWILT for MAX
!!                  25/03/99      (Boone)   Added Johansen (1975)/Peters-Lidard 
!!                                          option to explicitly compute CG
!!                  25/05/08     (Decharme) Added flood properties 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,       ONLY : XPI, XCI, XRHOLI, XDAY, XCL, XRHOLW, XCONDI
USE MODD_ISBA_PAR,   ONLY : XCONDWTR, XWGMIN
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_DEEPSOIL,   ONLY : LPHYSDOMC
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
CHARACTER(LEN=*),     INTENT(IN)   :: HC1DRY  ! C1 for dry soil formulation
!                                             ! 'DEF' Default: Giard and Bazile
!                                             ! 'GB93' Giordani 1993, Braud 1993
!                                             ! (discontinuous at WILT)
!
CHARACTER(LEN=*),     INTENT(IN)   :: HSCOND  ! thermal conductivity formulation
!                                             ! 'NP89':  Noilhan and Planton 
!                                             !  (1989: McCumber-Pielke (1981) and
!                                             !  Clapp and Hornberger (1978))
!                                             ! 'PL98' Method of Johansen (1975) as
!                                             ! presented by Peters-Lidard (JAS: 1998)
!
CHARACTER(LEN=*),     INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                               !         (Douville et al. 1995)
!                                               ! '3-L' = 3-L snow scheme (option)
!                                               !         (Boone and Etchevers 2000)
!
REAL, DIMENSION(:), INTENT(IN)    :: PSNOWRHOM
!                                      Prognostic variables of ISBA at 't-dt'
!                                      PSNOWRHOM = density of snow
!
REAL,               INTENT(IN)    :: PCGMAX
!                                      Maximum soil heat capacity
!
REAL, DIMENSION(:), INTENT(IN)    :: PVEG, PCGSAT, PC1SAT
REAL, DIMENSION(:), INTENT(IN)    :: PC2REF, PACOEF, PPCOEF, PCV
!                                      Soil and vegetation parameters
!                                      PVEG = fraction of vegetation
!                                      PCGSAT = soil thermal coefficient at saturation
!                                      PC1SAT = value of C1 at saturation
!                                      PC2REF = reference value of C2
!                                      PACOEF, PPCOEF = a and p coefficients for
!                                                       the wgeq formulation
!                                      PCV = the heat capacity of the vegetation
!
REAL, DIMENSION(:), INTENT(IN)    :: PPSN, PPSNG, PPSNV
!                                      PPSN = fraction of the grid covered by snow
!                                      PPSNG = fraction of the bare soil covered
!                                              by snow
!                                      PPSNV = fraction of the vegetation covered
!                                              by snow
!
REAL, DIMENSION(:), INTENT(IN)    :: PHCAPSOILZ, PCONDDRYZ, PCONDSLDZ 
!                                    PHCAPSOILZ = soil heat capacity [J/(K m3)]
!                                    PCONDDRYZ  = soil dry thermal conductivity 
!                                                 [W/(m K)] 
!                                    PCONDSLDZ  = soil solids thermal conductivity 
!                                                 [W/(m K)]
!
REAL, DIMENSION(:), INTENT(IN)    :: PBCOEF, PWSAT, PWWILT
!                                    PBCOEF   = b-parameter (-)
!                                    PWSAT    = porosity (m3/m3)
!                                    PWWILT   = wilting point volumetric water content(m3/m3)
!
REAL, DIMENSION(:), INTENT(IN)    :: PTG
!                                    PTG    = surface temperature (K)
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PWG, PWGI 
!                                    PWG    = soil liquid water content (m3/m3)
!                                    PWGI   = soil frozen water content (m3/m3)
!
REAL, DIMENSION(:), INTENT(OUT)   :: PCG, PC1, PC2, PWGEQ, PCT
REAL, DIMENSION(:), INTENT(OUT)   :: PCS, PFROZEN1
!                                      soil and snow coefficients
!                                      PCG = heat capacity of the bare soil
!                                      C1, C2 = coefficients for the moisture calculations
!                                      PWGEQ = equilibrium surface volumetric moisture
!                                      PCT = averaged heat capacity of the grid
!                                      PCS = heat capacity of the snow
!                                      PFROZEN1   = fraction of ice in superficial
!                                               soil
!
CHARACTER(LEN=*),     INTENT(IN)  :: HKSAT      ! soil hydraulic profil option
!                                               ! 'DEF'  = ISBA homogenous soil
!                                               ! 'SGH'  = ksat exponential decay
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PCONDSAT   ! hydraulic conductivity at saturation (m/s)
                                                ! use in the force restore scheme for
                                                ! calculate the exponential decay factor coefficients
!
REAL, DIMENSION(:), INTENT(IN)   :: PFFV, PFFG, PFF, PFFG_NOSNOW, PFFV_NOSNOW
!                                   PFFG = Floodplain fraction over the ground
!                                   PFFV = Floodplain fraction over vegetation
!                                   PFF  = Floodplain fraction at the surface
!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PVEG))   :: ZLAMS,                         &
!                                              conductivity of snow
!
                                ZCW1MAX, ZX2, ZY1, ZY2,     &
                                ZLYMY1, ZZA, ZZB, ZDELTA,   &
                                ZA, ZB,                          &
!                                              temporary variables for the 
!                                              calculation of PC1 in the case
!                                              where PWG < PWWILT (i.e., dry soils)
!
                                ZX,                              &
!                                              temporary variable for the 
!                                              calculation of PWGEQ
                                ZWSAT,                           &
!                                              Wsat when ice is present in ground 
                                ZWSAT1,                          &
!                                              Wsat when ice is present in surface
!                                              ground layer
                                ZWWILT,                         &
!                                              Wwilt when ice is present in ground
                                ZC1SAT
!                                              C1sat scaled due to soil ice
!
!
!                               Thermal conductivity option:                   
!                               Johansen (1975) parameters (as presented by Peters-
!                               Lidard, 1998, JAS). Used to compute CG.
!
REAL, DIMENSION(SIZE(PVEG)) ::  ZFROZEN2, ZUNFROZEN2, ZCONDSAT, ZSATDEG, ZKERSTEN, &
                                ZCOND, ZHCAP
!                               ZFROZEN2   = fraction of total soil layer frozen
!                               ZUNFROZEN2 = unfrozen fraction available to liquid
!                               ZCONDSAT   = saturated conductivity (water)
!                               ZSATDEG    = degree of saturation
!                               ZKERSTEN   = Kersten number
!                               ZCOND      = soil thermal conductivity (explicitly
!                                            includes soil, water and ice)
!                               ZHCAP      = Soil heat capacity
!
REAL, DIMENSION(SIZE(PVEG)) :: ZWG2
!                              ZWG2 = adjusted root-zone soil water content
!
REAL, DIMENSION(SIZE(PVEG)) :: ZCF !heat capacity of the flood
REAL, DIMENSION(SIZE(PVEG)) :: ZFF !Fraction of floodplain at the surface without snow
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SOIL',0,ZHOOK_HANDLE)
ZWWILT (:)   = 0.
!
ZFROZEN2(:)  = 0.
ZUNFROZEN2(:)= 0.
ZCONDSAT(:)  = 0.
ZSATDEG(:)   = 0.
ZKERSTEN(:)  = 0.
ZCOND(:)     = 0.
ZHCAP(:)     = 0.
!
ZLAMS(:)     = 0.
ZX(:)        = 0.
ZCW1MAX(:)   = 0.
ZY1(:)       = 0.
ZX2(:)       = 0.
ZY2(:)       = 0.
ZLYMY1(:)    = 0.
ZZA   (:)    = 0.
ZZB   (:)    = 0.
ZDELTA(:)    = 0.
ZA    (:)    = 0.
ZB    (:)    = 0.
!
ZCF          = XUNDEF
!
PCS(:)       = XUNDEF
!
!-------------------------------------------------------------------------------
!
!*       1.     FROZEN WATER FRACTION IN THE SOIL
!               ---------------------------------
!
PFROZEN1(:) = PWGI(:,1) / (PWGI(:,1) + PWG(:,1))
!
ZWSAT(:)    = MAX(PWSAT(:) - PWGI(:,2),XWGMIN)
!
ZWSAT1(:)   = MAX(PWSAT(:) - PWGI(:,1),XWGMIN)
!
ZWWILT(:)   = PWWILT(:) * (ZWSAT1(:) / PWSAT(:))
!
!-------------------------------------------------------------------------------
!
!*       2.     THE HEAT CAPACITY OF BARE-GROUND
!               --------------------------------
!
IF(HSCOND == 'NP89')THEN  
!
!                                      Actually, all the 'C' coefficients in
!                                      ISBA do not represent heat capacities,
!                                      but rather the inverse.  So in the
!                                      following formulation, CG is large
!                                      when W2 is small, thus leading to small
!                                      values for the heat capacity.  In other
!                                      words, a small amount of energy will
!                                      result in great temperature variations
!                                      (for dry soils).
!
!
! Now calculate the thermal inertia of the soil weighted
! by soil ice content (including the soil ice thermal inertia):
!
  PCG(:) = (1.-PWGI(:,2)) * PCGSAT(:) * ( ZWSAT(:)/PWG(:,2) )                &
                                          **( 0.5*PBCOEF(:)/LOG(10.) )       &
            +  PWGI(:,2)  * 2. * SQRT(XPI/(XCONDI*XCI*XRHOLI*XDAY))
!
!
ELSE
!
!                                      Method of Johansen (1975) as presented by 
!                                      Peters-Lidard (JAS: 1998) for thermal
!                                      Conductivity of soil. Explicit calculation for
!                                      now (as opposed to implicit method of
!                                      Noilhan and Planton 1989). NP89 uses the
!                                      method of McCumber and Pielke (1981)
!                                      with parameters of Clapp and Hornberger (1978).
!
!
! Total fraction of soil frozen:
!
  ZFROZEN2(:)   = PWGI(:,2)/(PWGI(:,2) + PWG(:,2))
!
! Unfrozen fraction:
!
  ZUNFROZEN2(:) = (1.0-ZFROZEN2(:))*PWSAT(:)
!
! Saturated thermal conductivity:
!
  ZCONDSAT(:)   = (PCONDSLDZ(:)**(1.0-PWSAT(:)))*             &
                  (XCONDI**(PWSAT(:)-ZUNFROZEN2(:)))*         &
                  (XCONDWTR**ZUNFROZEN2(:))
!
! Degree of saturation of soil:
!
  ZSATDEG(:)   = MAX(0.1, PWG(:,2)/PWSAT(:))
!
! Kersten number:
!
  ZKERSTEN(:)  = LOG10(ZSATDEG(:)) + 1.0
!
! Put in a smooth transition from thawed to frozen soils:
! simply linearly weight Kersten number by frozen fraction 
! in soil:
!
  ZKERSTEN(:)  = (1.0-ZFROZEN2(:))*ZKERSTEN(:) +           &
                      ZFROZEN2(:) *ZSATDEG(:)
!
! Thermal conductivity of soil:
!
  ZCOND(:)     = ZKERSTEN(:)*(ZCONDSAT(:)-PCONDDRYZ(:)) + PCONDDRYZ(:)
!
! Heat capacity of soil:
!
  ZHCAP(:)     = (1.0-PWSAT(:))*PHCAPSOILZ(:)      +     &
                       PWG(:,2)  *XCL*XRHOLW       +     &
                       PWGI(:,2) *XCI*XRHOLI     
!
! Explicit CG calculation:
!
  PCG(:)       = 2.*SQRT(XPI/ZCOND(:)/ZHCAP(:)/XDAY)
!
!
ENDIF
!
!                                              Cg must be smaller than 2.E-5
!
PCG(:) = MIN( PCG(:), PCGMAX )
!
!-------------------------------------------------------------------------------
!
!*       4.     THE HEAT CAPACITY OF THE SNOW AND FLOOD
!               ---------------------------------------
!
WHERE (PFF(:) > 0.)                                                 
       ZCF(:) = 2.0 * SQRT( XPI/(XCONDWTR*XRHOLW*XCL*XDAY) )
END WHERE  
!
IF(HSNOW_ISBA == 'D95')THEN
!
   WHERE (PPSN > 0.)
      ZLAMS(:) = XCONDI * (PSNOWRHOM(:)/XRHOLW)**1.885              ! first calculate the
!                                                                   ! conductivity of snow
      PCS(:)   = 2.0 * SQRT( XPI/(ZLAMS(:)*PSNOWRHOM(:)*XCI*XDAY) )
   END WHERE
!
!-------------------------------------------------------------------------------
!
!*      5.      GRID-AVERAGED HEAT CAPACITY
!               ---------------------------
!
! With contribution from the ground, vegetation, flood and snow areas
! for composite (Force-Restore) snow scheme option:
!
   PCT(:) = 1. / ( (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:)) / PCG(:)     &
                    +  PVEG(:) *(1.-PPSNV(:)-PFFV(:)) / PCV(:)     &
                    +                PFF (:)          / ZCF(:)     &
                    +                PPSN(:)          / PCS(:)     )

!
ELSE
!
  ZFF  (:) = PVEG(:)*PFFV_NOSNOW(:) + (1.-PVEG(:))*PFFG_NOSNOW(:)
!
! With contribution from the ground and vegetation for explicit
! (ISBA-ES) snow scheme option:
!
   PCT(:) = 1. / ( (1.-PVEG(:))*(1.-PFFG_NOSNOW(:)) / PCG(:)     &
                    +  PVEG(:) *(1.-PFFV_NOSNOW(:)) / PCV(:)     &
                    +  ZFF (:)                      / ZCF(:)     )
!
ENDIF
!
!
!-------------------------------------------------------------------------------
!
!*      6.      COEFFICIENT C1
!               --------------
!                                      Scale the C1SAT coefficient as a function 
!                                      of the soil ice content
!
ZC1SAT(:) = PC1SAT(:)*SQRT(ZWSAT1(:)/PWSAT(:))
!
!
!                                      The coefficient C1 is calculated two
!                                      different ways depending on the humidity
!                                      of the soil
!
WHERE (PWG(:,1) > ZWWILT(:))
!                                    ! First situation:  humid soil
!                                      Then the calculation follows eq. (19)
!                                      of Noilhan and Planton(1989)
!
   PC1(:)    = ZC1SAT(:) * ( ZWSAT1(:)/PWG(:,1) )**( 0.5*PBCOEF(:) + 1 )
!
END WHERE
!
!
! 	                              Calculate C1 coefficient for dry soil.
!                                     The default option is the continuous
!                                     formulation of Giard and Bazile. The
!                                     alternate approach is a discontinuous
!                                     formulation by Giordani (1993) and
!                                     Braud et al. (1993). This method
!                                     is perhaps more accurate from a physical
!                                     standpoint, as it is an explicit function
!                                     of temperature, whereas the continuous method
!                                     assumes a constant temperature. 
!
IF(HC1DRY=='GB93')THEN
!
  WHERE (PWG(:,1) <= ZWWILT(:))
!
!                                   ! Second situation: dry soil
!                                      We use the Gaussian formulation of
!                                      Giordanni (1993) and Braud et al. (1993)
!
!* maximum of C1 curve (computed with true Wwilt)
!
     ZCW1MAX(:)    = ( 1.19*ZWWILT(:)-5.09 )*PTG(:)  + (-146.4*ZWWILT(:)+1786.)
!
!* Giordanni (1993) and Braud et al. (1993)
!
     ZA(:)         =   (-1.815E-2*PTG(:)+6.41)*ZWWILT(:)            &
                      + (6.5E-3*PTG(:)-1.4)
     ZB(:)         = ZA(:)*ZWWILT(:)
     ZDELTA(:)     = ( ZB(:)*ZB(:) )  /                               &
                     ( 2.*LOG( ZCW1MAX(:) ) )
!
     PC1(:) = ZCW1MAX(:)*(1. - 2.*PVEG(:)*( 1.-PVEG(:) ))             &
              *EXP( -(PWG(:,1)-ZB(:))*(PWG(:,1)-ZB(:)) /              &
              (2.*ZDELTA(:)) )
!
  END WHERE
!
ELSE
!
  WHERE (PWG(:,1) <= ZWWILT(:))
!
!* maximum of C1 curve (computed with true Wwilt)
!
     ZCW1MAX(:)    = ( 1.19*ZWWILT(:)-5.09 )*PTG(:)  + (-146.4*ZWWILT(:)+1786.)
!
!* C1 value at Wg = zero
!
     ZY1(:) = 10.
!
!* C1 value at Wg = wwilt
!
     ZX2(:) = ZWWILT(:)
     ZY2(:) = ZC1SAT(:)*(ZWSAT1(:)/ZWWILT(:))**( 0.5*PBCOEF(:) + 1)
!
!* correction of maximum of C1 curve for frozen soils
!
     ZCW1MAX(:)    = MAX(MAX(ZCW1MAX(:),ZY2(:)),ZY1(:))
!
!* Giard-Bazile formulation (resolution of a second order equation)
!
     ZLYMY1(:) =   LOG( ZCW1MAX(:)/ZY1(:))
     ZZA   (:) = - LOG( ZY2    (:)/ZY1(:))
     ZZB   (:) = 2. * ZX2(:)    * ZLYMY1(:)
     ZDELTA(:) = 4. * (ZLYMY1(:)+ZZA(:)) * ZLYMY1(:) * ZX2(:)**2
!
     ZA    (:) = (-ZZB(:)+SQRT(ZDELTA(:))) / (2.*ZZA(:))
!
     ZB    (:) = ZA(:)**2 / ZLYMY1(:)
!
!
     PC1(:) = ZCW1MAX(:) * EXP( - (PWG(:,1)-ZA(:))**2 / ZB(:) )
!
  END WHERE
!
ENDIF
!-------------------------------------------------------------------------------
!
!*      6.      COEFFICIENT C2
!               --------------
! Including vertical diffusion limiting factor for surface soil ice:
!
IF(HKSAT=='SGH')THEN
!
! Adjusted root-zone soil water content
!
   ZWG2(:)=PWG(:,2)*(PCONDSAT(:,2)/PCONDSAT(:,1))**(1./(2.*PBCOEF(:)+3))
!
ELSE
!
   ZWG2(:)=PWG(:,2)
!
ENDIF
!
!Including vertical diffusion limiting factor for surface soil ice:
!
PC2(:) = (PC2REF(:)*ZWG2(:) / ( ZWSAT(:)-ZWG2(:) + 0.01 ))           &
          *(1.0-(PWGI(:,1)/(PWSAT(:)-XWGMIN)))
!
!-------------------------------------------------------------------------------
!
!*      7.      EQUILIBRIUM VOLUMETRIC WATER CONTENT WGEQ
!               -----------------------------------------
!
ZX(:) = ZWG2(:)/ZWSAT(:)
!
PWGEQ(:) = ZWG2(:) - ZWSAT(:)*PACOEF(:)                     & 
                             *     ZX(:)** PPCOEF(:)        &
                             *( 1.-ZX(:)**(PPCOEF(:)*8.) )
!
!-------------------------------------------------------------------------------
!
!*      8.      SPECIAL CASE OF POLAR REGIONS
!               -----------------------------
!
IF (LPHYSDOMC) THEN
   PCT(:) = 9.427757E-6   ! corresponds to a density of 350kg/m3 for snow
ENDIF        
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SOIL',1,ZHOOK_HANDLE)
END SUBROUTINE SOIL





