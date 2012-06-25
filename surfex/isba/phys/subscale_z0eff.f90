!     ##########################
      MODULE MODI_SUBSCALE_Z0EFF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE SUBSCALE_Z0EFF
      SUBROUTINE SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,            &
                                PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0VEG,        &
                                PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,       &
                                PZ0REL,OMASK                               )
!
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PZ0VEG  ! vegetation roughness length
!
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0REL  ! roughness length
!                                                      ! of SSO only
LOGICAL, DIMENSION(:), INTENT(IN), OPTIONAL :: OMASK ! mask where computations
                                                       ! are done
!
END SUBROUTINE SUBSCALE_Z0EFF_1D
!
SUBROUTINE SUBSCALE_Z0EFF_1D_PATCH(PAOSIP,PAOSIM,PAOSJP,PAOSJM,            &
                                PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0VEG,        &
                                PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,       &
                                PZ0REL,OMASK                               )
!
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
REAL, DIMENSION(:,:), INTENT(IN)  :: PZ0VEG  ! vegetation roughness length
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0REL  ! roughness length
!                                                      ! of SSO only
LOGICAL, DIMENSION(:), INTENT(IN), OPTIONAL :: OMASK ! mask where computations
                                                       ! are done
!
END SUBROUTINE SUBSCALE_Z0EFF_1D_PATCH

END INTERFACE
!
END MODULE MODI_SUBSCALE_Z0EFF
!     ######################################################################
      SUBROUTINE SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,            &
                                PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0VEG,        &
                                PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,       &
                                PZ0REL,OMASK                               )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################################################################
!
!!*SUBSCALE_Z0EFF  computes an effective roughness lenght deduced
!!                 from the subgrid-scale orography.
!!
!!
!!    METHOD
!!    ------
!!    See M.Georgelin and al. July 1994, Monthly Weather Review.
!!   
!!    EXTERNAL
!!    --------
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
!!
!!    M. Georgelin      Laboratoire d'Aerologie
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    18/12/95
!!                22/12/97 (V Masson) call with dummy arguments
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_CSTS,     ONLY : XKARMAN
USE MODD_ISBA_PAR, ONLY : XCDZ0EFF
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PZ0VEG  ! vegetation roughness length
!
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0REL  ! roughness length
!                                                      ! of SSO only
LOGICAL, DIMENSION(:), INTENT(IN), OPTIONAL :: OMASK ! mask where computations
                                                       ! are done
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
REAL,    DIMENSION(SIZE(PZ0EFFIM)) :: ZLOC1,ZLOC2,ZLOC3
LOGICAL, DIMENSION(SIZE(PZ0EFFIM)) :: GMASK
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUBSCALE_Z0EFF_1D',0,ZHOOK_HANDLE)
IF (PRESENT(OMASK)) THEN
  GMASK=OMASK
ELSE
  GMASK=.TRUE.    ! computations always performed
END IF
!
!*    1.     Computations from A/S and h/2
!            -----------------------------
!  
WHERE (PHO2JP(:)>0. .AND. GMASK)
  ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSJP(:)
  ZLOC2(:)=1./(ALOG(PHO2JP(:)/PZ0VEG(:)))**2
  ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
  PZ0EFFJP(:)=PHO2JP(:)*EXP(-ZLOC3(:))
END WHERE
!
WHERE (PHO2JP(:)==0. .AND. GMASK)
  PZ0EFFJP(:)=PZ0VEG(:)
END WHERE
!
WHERE (PHO2JM(:)>0. .AND. GMASK)
  ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSJM(:)
  ZLOC2(:)=1./(ALOG(PHO2JM(:)/PZ0VEG(:)))**2
  ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
  PZ0EFFJM(:)=PHO2JM(:)*EXP(-ZLOC3(:))
END WHERE
!
WHERE (PHO2JM(:)==0. .AND. GMASK)
  PZ0EFFJM(:)=PZ0VEG(:)
END WHERE
!
WHERE (PHO2IM(:)>0. .AND. GMASK)
  ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSIM(:)
  ZLOC2(:)=1./(ALOG(PHO2IM(:)/PZ0VEG(:)))**2
  ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
  PZ0EFFIM(:)=PHO2IM(:)*EXP(-ZLOC3(:))
END WHERE
!
WHERE (PHO2IM(:)==0. .AND. GMASK)
  PZ0EFFIM(:)=PZ0VEG(:)
END WHERE
!
WHERE (PHO2IP(:)>0. .AND. GMASK)
  ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSIP(:)
  ZLOC2(:)=1./(ALOG(PHO2IP(:)/PZ0VEG(:)))**2
  ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
  PZ0EFFIP(:)=PHO2IP(:)*EXP(-ZLOC3(:))
END WHERE
!
WHERE (PHO2IP(:)==0. .AND. GMASK)
  PZ0EFFIP(:)=PZ0VEG(:)
END WHERE
!
IF (PRESENT(PZ0REL) ) THEN
  WHERE (PHO2IP(:)+PHO2IM(:)>0.)
    ZLOC1(:)=  0.25* ( XCDZ0EFF/(2.*XKARMAN**2)*PAOSIP(:)  &
                      +XCDZ0EFF/(2.*XKARMAN**2)*PAOSIM(:)  &
                      +XCDZ0EFF/(2.*XKARMAN**2)*PAOSJP(:)  &
                      +XCDZ0EFF/(2.*XKARMAN**2)*PAOSJM(:)  )
    PZ0REL(:) =   0.25 * (PHO2IP(:)+PHO2IM(:)+PHO2JP(:)+PHO2JM(:)) &
                  * EXP(-SQRT(1./ZLOC1(:)))
  END WHERE
  WHERE (PHO2IP(:)+PHO2IM(:)==0.)
    PZ0REL(:)= 0.001
  END WHERE
  PZ0REL(:) = MAX(PZ0REL(:),0.001)
END IF
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SUBSCALE_Z0EFF_1D',1,ZHOOK_HANDLE)
END SUBROUTINE SUBSCALE_Z0EFF_1D
!
!     ######spl
      SUBROUTINE SUBSCALE_Z0EFF_1D_PATCH(PAOSIP,PAOSIM,PAOSJP,PAOSJM,      &
                                PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0VEG,        &
                                PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,       &
                                PZ0REL,OMASK                               )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################################################################
!
!!*SUBSCALE_Z0EFF  computes an effective roughness lenght deduced
!!                 from the subgrid-scale orography.
!!
!!
!!    METHOD
!!    ------
!!    See M.Georgelin and al. July 1994, Monthly Weather Review.
!!   
!!    EXTERNAL
!!    --------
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
!!
!!    M. Georgelin      Laboratoire d'Aerologie
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    18/12/95
!!                22/12/97 (V Masson) call with dummy arguments
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_CSTS,       ONLY : XKARMAN
USE MODD_ISBA_PAR,   ONLY : XCDZ0EFF
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
REAL, DIMENSION(:,:), INTENT(IN)  :: PZ0VEG  ! vegetation roughness length
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
REAL, DIMENSION(:), INTENT(OUT), OPTIONAL :: PZ0REL  ! roughness length
!                                                      ! of SSO only
LOGICAL, DIMENSION(:), INTENT(IN), OPTIONAL :: OMASK ! mask where computations
                                                       ! are done
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
REAL,    DIMENSION(SIZE(PZ0EFFIM,1)) :: ZLOC1,ZLOC2,ZLOC3
LOGICAL, DIMENSION(SIZE(PZ0EFFIM,1)) :: GMASK
!
INTEGER :: IPATCH  ! number of patches
INTEGER :: JPATCH  ! loop counter on number of patches
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SUBSCALE_Z0EFF_1D_PATCH',0,ZHOOK_HANDLE)
PZ0EFFIP = XUNDEF
PZ0EFFIM = XUNDEF
PZ0EFFJP = XUNDEF
PZ0EFFJM = XUNDEF
!
IPATCH = SIZE(PZ0VEG,2)
!----------------------------------------------------------------------------
DO JPATCH=1,IPATCH
!----------------------------------------------------------------------------
!
  IF (PRESENT(OMASK)) THEN
    GMASK=OMASK
  ELSE
    GMASK=PZ0VEG(:,JPATCH) /= XUNDEF    ! computations always performed where defined
  END IF
!
!*    1.     Computations from A/S and h/2
!            -----------------------------
!  
  WHERE (PHO2JP(:)>0. .AND. GMASK)
    ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSJP(:)
    ZLOC2(:)=1./(ALOG(PHO2JP(:)/PZ0VEG(:,JPATCH)))**2
    ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
    PZ0EFFJP(:,JPATCH)=PHO2JP(:)*EXP(-ZLOC3(:))
  END WHERE
!
  WHERE (PHO2JP(:)==0. .AND. GMASK)
    PZ0EFFJP(:,JPATCH)=PZ0VEG(:,JPATCH)
  END WHERE
!
  WHERE (PHO2JM(:)>0. .AND. GMASK)
    ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSJM(:)
    ZLOC2(:)=1./(ALOG(PHO2JM(:)/PZ0VEG(:,JPATCH)))**2
    ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
    PZ0EFFJM(:,JPATCH)=PHO2JM(:)*EXP(-ZLOC3(:))
  END WHERE
!
  WHERE (PHO2JM(:)==0. .AND. GMASK)
    PZ0EFFJM(:,JPATCH)=PZ0VEG(:,JPATCH)
  END WHERE
!
  WHERE (PHO2IM(:)>0. .AND. GMASK)
    ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSIM(:)
    ZLOC2(:)=1./(ALOG(PHO2IM(:)/PZ0VEG(:,JPATCH)))**2
    ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
    PZ0EFFIM(:,JPATCH)=PHO2IM(:)*EXP(-ZLOC3(:))
  END WHERE
!
  WHERE (PHO2IM(:)==0. .AND. GMASK)
    PZ0EFFIM(:,JPATCH)=PZ0VEG(:,JPATCH)
  END WHERE
!
  WHERE (PHO2IP(:)>0. .AND. GMASK)
    ZLOC1(:)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSIP(:)
    ZLOC2(:)=1./(ALOG(PHO2IP(:)/PZ0VEG(:,JPATCH)))**2
    ZLOC3(:)=SQRT(1./(ZLOC1(:)+ZLOC2(:)))
    PZ0EFFIP(:,JPATCH)=PHO2IP(:)*EXP(-ZLOC3(:))
  END WHERE
!
  WHERE (PHO2IP(:)==0. .AND. GMASK)
    PZ0EFFIP(:,JPATCH)=PZ0VEG(:,JPATCH)
  END WHERE
!-------------------------------------------------------------------------------
END DO
!-------------------------------------------------------------------------------
!
IF (PRESENT(PZ0REL) ) THEN

  ZLOC1(:)=  0.25* XCDZ0EFF/(2.*XKARMAN**2)* &
                  (PAOSIP(:) + PAOSIM(:) + PAOSJP(:) + PAOSJM(:) )
  PZ0REL(:)= 0.001
  WHERE (ZLOC1(:) >0.)
    PZ0REL(:) =   0.25 * (PHO2IP(:)+PHO2IM(:)+PHO2JP(:)+PHO2JM(:)) &
                  * EXP(-SQRT(1./ZLOC1(:)))
  END WHERE
  PZ0REL(:) = MAX(PZ0REL(:),0.001)
END IF
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SUBSCALE_Z0EFF_1D_PATCH',1,ZHOOK_HANDLE)
END SUBROUTINE SUBSCALE_Z0EFF_1D_PATCH
