!     ###############################
      MODULE MODI_ISBA_SUBSCALE_Z0EFF
!     ###############################
INTERFACE SUBSCALE_Z0EFF
      SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_NVEG(PAOSIP,PAOSIM,PAOSJP,PAOSJM,  &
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
REAL,               INTENT(IN)  :: PZ0VEG  ! vegetation roughness length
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
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_NVEG

      SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,       &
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
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D
!
SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_PATCH(PAOSIP,PAOSIM,PAOSJP,PAOSJM,            &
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
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_PATCH

END INTERFACE
!
END MODULE MODI_ISBA_SUBSCALE_Z0EFF
!     ##################################
      MODULE MODI_ISBA_SUBSCALE_Z0EFF_1D
!     ##################################
INTERFACE SUBSCALE_Z0EFF_1D
      SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,       &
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
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D
!
END INTERFACE
!
END MODULE MODI_ISBA_SUBSCALE_Z0EFF_1D
!     ######################################################################
      SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_NVEG(PAOSIP,PAOSIM,PAOSJP,PAOSJM,  &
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
USE MODD_SURF_PAR, ONLY : XUNDEF
!
USE MODI_ISBA_SUBSCALE_Z0EFF_1D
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
REAL,               INTENT(IN)  :: PZ0VEG  ! vegetation roughness length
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
REAL,    DIMENSION(SIZE(PZ0EFFIM)) :: ZZ0VEG
REAL,    DIMENSION(SIZE(PZ0EFFIM)) :: ZZ0REL
LOGICAL, DIMENSION(SIZE(PZ0EFFIM)) :: GMASK
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISBA_SUBSCALE_Z0EFF_1D_NVEG',0,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
IF (PRESENT(OMASK)) THEN
  GMASK=OMASK
ELSE
  GMASK=(PAOSIP/=XUNDEF)    ! computations always performed where data exist
END IF
!
ZZ0VEG(:) = PZ0VEG
!
CALL SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,               &
                       PHO2IP,PHO2IM,PHO2JP,PHO2JM,ZZ0VEG,        &
                       PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,       &
                       ZZ0REL,GMASK                               )

IF (PRESENT(PZ0REL)) PZ0REL = ZZ0REL
IF (LHOOK) CALL DR_HOOK('ISBA_SUBSCALE_Z0EFF_1D_NVEG',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_NVEG
!-------------------------------------------------------------------------------
!
!     ######################################################################
      SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,       &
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
USE MODD_SURF_PAR, ONLY : XUNDEF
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
!
INTEGER         :: JJ
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISBA_SUBSCALE_Z0EFF_1D',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------------
IF (PRESENT(OMASK)) THEN
  GMASK=OMASK
ELSE
  GMASK=(PAOSIP/=XUNDEF)    ! computations always performed where SSO data exist
  PZ0EFFIP = XUNDEF
  PZ0EFFIM = XUNDEF
  PZ0EFFJP = XUNDEF
  PZ0EFFJM = XUNDEF
END IF
!
!*    1.     Computations from A/S and h/2
!            -----------------------------
!
DO JJ=1,SIZE(PHO2JP) 
  IF (GMASK(JJ) .AND. PHO2JP(JJ)/=XUNDEF) THEN
          
    IF (PHO2JP(JJ)>0.) THEN
            
      ZLOC1(JJ)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSJP(JJ)
      ZLOC2(JJ)=1./(ALOG(PHO2JP(JJ)/PZ0VEG(JJ)))**2
      ZLOC3(JJ)=SQRT(1./(ZLOC1(JJ)+ZLOC2(JJ)))
      PZ0EFFJP(JJ)=PHO2JP(JJ)*EXP(-ZLOC3(JJ))
      
    ELSEIF (PHO2JP(JJ)==0.) THEN
   
      PZ0EFFJP(JJ)=PZ0VEG(JJ)

    ENDIF
!
    IF (PHO2JM(JJ)>0.) THEN
            
      ZLOC1(JJ)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSJM(JJ)
      ZLOC2(JJ)=1./(ALOG(PHO2JM(JJ)/PZ0VEG(JJ)))**2
      ZLOC3(JJ)=SQRT(1./(ZLOC1(JJ)+ZLOC2(JJ)))
      PZ0EFFJM(JJ)=PHO2JM(JJ)*EXP(-ZLOC3(JJ))

    ELSEIF (PHO2JM(JJ)==0.) THEN
  
      PZ0EFFJM(JJ)=PZ0VEG(JJ)

    ENDIF
!
    IF (PHO2IM(JJ)>0.) THEN
            
      ZLOC1(JJ)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSIM(JJ)
      ZLOC2(JJ)=1./(ALOG(PHO2IM(JJ)/PZ0VEG(JJ)))**2
      ZLOC3(JJ)=SQRT(1./(ZLOC1(JJ)+ZLOC2(JJ)))
      PZ0EFFIM(JJ)=PHO2IM(JJ)*EXP(-ZLOC3(JJ))

    ELSEIF (PHO2IM(JJ)==0.) THEN
  
      PZ0EFFIM(JJ)=PZ0VEG(JJ)
      
    ENDIF
!
    IF (PHO2IP(JJ)>0.) THEN
            
      ZLOC1(JJ)=XCDZ0EFF/(2.*XKARMAN**2)*PAOSIP(JJ)
      ZLOC2(JJ)=1./(ALOG(PHO2IP(JJ)/PZ0VEG(JJ)))**2
      ZLOC3(JJ)=SQRT(1./(ZLOC1(JJ)+ZLOC2(JJ)))
      PZ0EFFIP(JJ)=PHO2IP(JJ)*EXP(-ZLOC3(JJ))

    ELSEIF (PHO2IP(JJ)==0.) THEN
   
      PZ0EFFIP(JJ)=PZ0VEG(JJ)

    ENDIF
  ENDIF
!
ENDDO
!
IF (PRESENT(PZ0REL) ) THEN
  PZ0REL=XUNDEF
  WHERE (PHO2IP(:)+PHO2IM(:)>0. .AND. GMASK(:))
    ZLOC1(:)=  0.25* ( XCDZ0EFF/(2.*XKARMAN**2)*PAOSIP(:)  &
                      +XCDZ0EFF/(2.*XKARMAN**2)*PAOSIM(:)  &
                      +XCDZ0EFF/(2.*XKARMAN**2)*PAOSJP(:)  &
                      +XCDZ0EFF/(2.*XKARMAN**2)*PAOSJM(:)  )
    PZ0REL(:) =   0.25 * (PHO2IP(:)+PHO2IM(:)+PHO2JP(:)+PHO2JM(:)) &
                  * EXP(-SQRT(1./ZLOC1(:)))
  END WHERE
  WHERE (PHO2IP(:)+PHO2IM(:)==0. .AND. GMASK(:))
    PZ0REL(:)= 0.001
  END WHERE
  WHERE(GMASK(:)) PZ0REL(:) = MAX(PZ0REL(:),0.001)
END IF
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ISBA_SUBSCALE_Z0EFF_1D',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D
!
!     ######spl
      SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_PATCH(PAOSIP,PAOSIM,PAOSJP,PAOSJM, &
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
IF (LHOOK) CALL DR_HOOK('ISBA_SUBSCALE_Z0EFF_1D_PATCH',0,ZHOOK_HANDLE)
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
IF (LHOOK) CALL DR_HOOK('ISBA_SUBSCALE_Z0EFF_1D_PATCH',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_SUBSCALE_Z0EFF_1D_PATCH
