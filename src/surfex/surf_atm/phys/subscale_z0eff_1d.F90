!     ######spl
      SUBROUTINE SUBSCALE_Z0EFF_1D(PAOSIP,PAOSIM,PAOSJP,PAOSJM,            &
                                PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0VEG,        &
                                PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,       &
                                PZ0REL,OMASK                               )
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
  IF (GMASK(JJ)) THEN
          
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
END SUBROUTINE SUBSCALE_Z0EFF_1D
