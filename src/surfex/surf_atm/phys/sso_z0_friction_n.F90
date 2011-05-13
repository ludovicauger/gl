!     #############################
      MODULE MODI_SSO_Z0_FRICTION_n
!     #############################
INTERFACE
      SUBROUTINE SSO_Z0_FRICTION_n(PUREF,PRHOA,PU,PV,PPEW_A_COEF,PPEW_B_COEF,PSFU, PSFV)
!
REAL, DIMENSION(:), INTENT(IN)    :: PUREF     ! Wind forcing height                   (m)
REAL, DIMENSION(:), INTENT(IN)    :: PRHOA     ! air density                           (kg/m3)
REAL, DIMENSION(:), INTENT(IN)    :: PU        ! zonal wind                            (m/s)
REAL, DIMENSION(:), INTENT(IN)    :: PV        ! meridian wind                         (m/s)
REAL, DIMENSION(:), INTENT(IN)    :: PPEW_A_COEF! implicit coefficients
REAL, DIMENSION(:), INTENT(IN)    :: PPEW_B_COEF! needed if HCOUPLING='I'
REAL, DIMENSION(:), INTENT(INOUT) :: PSFU      ! zonal momentum flux                   (Pa)
REAL, DIMENSION(:), INTENT(INOUT) :: PSFV      ! meridian momentum flux                (Pa)

END SUBROUTINE SSO_Z0_FRICTION_n
!
END INTERFACE

END MODULE MODI_SSO_Z0_FRICTION_n
!     ###############################################################################
SUBROUTINE SSO_Z0_FRICTION_n(PUREF,PRHOA,PU,PV,PPEW_A_COEF,PPEW_B_COEF,PSFU, PSFV)
!     ###############################################################################
!
!!****  *SSO_Z0_FRICTION_n * - Computes subgrid-scale orography friction
!                                  according to several options:
!                                CROUGH='Z01D' : orographic roughness length
!                                CROUGH='Z04D' : orographic roughness length
!                                                variable with wind direction
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2010
!----------------------------------------------------------------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_CSTS,           ONLY : XKARMAN, XPI
USE MODD_SURF_ATM_SSO_n, ONLY : CROUGH, XZ0EFFJPDIR, XZ0REL,XFRACZ0,       &
                                XZ0EFFIP, XZ0EFFIM, XZ0EFFJP, XZ0EFFJM
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)    :: PUREF     ! Wind forcing height                   (m)
REAL, DIMENSION(:), INTENT(IN)    :: PRHOA     ! air density                           (kg/m3)
REAL, DIMENSION(:), INTENT(IN)    :: PU        ! zonal wind                            (m/s)
REAL, DIMENSION(:), INTENT(IN)    :: PV        ! meridian wind                         (m/s)
REAL, DIMENSION(:), INTENT(IN)    :: PPEW_A_COEF! implicit coefficients
REAL, DIMENSION(:), INTENT(IN)    :: PPEW_B_COEF! needed if HCOUPLING='I'
REAL, DIMENSION(:), INTENT(INOUT) :: PSFU      ! zonal momentum flux                   (Pa)
REAL, DIMENSION(:), INTENT(INOUT) :: PSFV      ! meridian momentum flux                (Pa)
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PU))    :: ZWIND   ! wind strength (m/s)
REAL, DIMENSION(SIZE(PU))    :: ZDIR    ! wind direction (rad., clockwise)
REAL, DIMENSION(SIZE(PU))    :: ZALFA   ! angle between z0eff J axis and wind direction (rad., clockwise) 
REAL, DIMENSION(SIZE(PU))    :: ZZ0EFF  ! Momentum Roughness length
REAL, DIMENSION(SIZE(PU))    :: ZCD     ! drag coefficient
REAL, DIMENSION(SIZE(PU))    :: ZUSTAR2 ! square of friction velocity
REAL, DIMENSION(SIZE(PU))    :: ZSSO_SFU! zonal orographic momentum flux
REAL, DIMENSION(SIZE(PU))    :: ZSSO_SFV! meridian orographic momentum flux
LOGICAL, DIMENSION(SIZE(PU)) :: GMASK   ! mask where SSO exists

!-------------------------------------------------------------------------------------
!
!*      1.     roughness length formalism
!              --------------------------

!* wind strength
!
  ZWIND(:) = SQRT(PU(:)**2+PV(:)**2)
!
!* wind direction
!
  ZDIR = 0.
  WHERE (ZWIND(:)>0.)  ZDIR(:)=ATAN2(PU(:),PV(:))
!
!* default value
!
  GMASK (:) = (XZ0REL/=XUNDEF)
  ZZ0EFF(:) = XUNDEF
!
!*      2.     Constant orographic roughness length
!              ------------------------------------
!
IF (CROUGH=="Z01D") ZZ0EFF = XZ0REL
!
!*      3.     Directionnal roughness length
!              -----------------------------
!
IF (CROUGH=="Z04D") THEN
  WHERE(GMASK(:)) ZALFA(:) = ZDIR(:) - XZ0EFFJPDIR(:) * XPI/180.
  WHERE(GMASK(:)) ZALFA(:) = ZDIR(:) - XZ0EFFJPDIR(:) * XPI/180.
  WHERE(GMASK(:) .AND. ZALFA(:)<=-XPI) ZALFA = ZALFA + 2.*XPI
  WHERE(GMASK(:) .AND. ZALFA(:)>  XPI) ZALFA = ZALFA - 2.*XPI

  WHERE(GMASK(:) .AND. ZALFA(:)>=0. .AND. ZALFA(:)<XPI/2.)
    ZZ0EFF(:)=XZ0EFFIP(:)*SIN(ZALFA(:))**2 + XZ0EFFJP(:)*COS(ZALFA(:))**2
  END WHERE
  WHERE(GMASK(:) .AND. ZALFA(:)>=XPI/2. .AND. ZALFA(:)<=XPI)
    ZZ0EFF(:)=XZ0EFFIP(:)*SIN(ZALFA(:))**2 + XZ0EFFJM(:)*COS(ZALFA(:))**2
  END WHERE
  WHERE (GMASK(:) .AND. ZALFA(:)>=-XPI/2 .AND. ZALFA(:)<0.)
    ZZ0EFF(:)=XZ0EFFIM(:)*SIN(ZALFA(:))**2 + XZ0EFFJP(:)*COS(ZALFA(:))**2
  END WHERE
  WHERE (GMASK(:) .AND. ZALFA(:)>=-XPI .AND. ZALFA(:)<-XPI/2.)
    ZZ0EFF(:)=XZ0EFFIM(:)*SIN(ZALFA(:))**2 + XZ0EFFJM(:)*COS(ZALFA(:))**2
  END WHERE
END IF
!
!*      4.     Friction coefficient
!              --------------------
!
ZCD    (:) = 0.
ZUSTAR2(:) = 0.
!
!* sets a limit to roughness length
WHERE (GMASK(:))
  ZZ0EFF(:) = MIN(ZZ0EFF(:),PUREF(:)/XFRACZ0)
!
! neutral case
  ZCD(:) = (XKARMAN/LOG(PUREF(:)/ZZ0EFF(:)))**2
!
!*      5.     Friction due to orography
!              -------------------------
!
! Modify flux-form implicit coupling coefficients:
!
  ZUSTAR2(:)     = (PRHOA(:)*ZCD(:)*ZWIND(:)*PPEW_B_COEF(:))/        &
                (1.0-PRHOA(:)*ZCD(:)*ZWIND(:)*PPEW_A_COEF(:))
!
  ZWIND(:)    = PPEW_A_COEF(:)*ZUSTAR2(:) + PPEW_B_COEF(:)
!
  ZWIND = MAX(ZWIND,0.)
END WHERE

WHERE (GMASK(:) .AND. PPEW_A_COEF(:) /= 0.) &
ZUSTAR2(:) = MAX( ( ZWIND(:) - PPEW_B_COEF(:) ) / PPEW_A_COEF(:), 0.)
!
!*      6.     Projection of friction on wind components
!              -----------------------------------------
!
ZSSO_SFU (:) = 0.
ZSSO_SFV (:) = 0.
WHERE (ZWIND>0.)
  ZSSO_SFU (:) = - PU(:)/ZWIND(:) * ZUSTAR2(:) * PRHOA(:)
  ZSSO_SFV (:) = - PV(:)/ZWIND(:) * ZUSTAR2(:) * PRHOA(:)
END WHERE
!
!*      7.     Adds orographic friction to other sources of friction
!              -----------------------------------------------------
!
PSFU(:) = PSFU(:) + ZSSO_SFU(:)
PSFV(:) = PSFV(:) + ZSSO_SFV(:)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE SSO_Z0_FRICTION_n
