!****-------------------------------------------------------------------
!**** NA NAMPRE : selection des predicteurs pour les analyses
!****-------------------------------------------------------------------
!***  IPRSK : tableau contenant les predicteurs voulus pour les controles
!***  IPRSA : tableau contenant les predicteurs voulus pour les analyses
!****-------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IPRSK(JPNINV,JPCHEK), IPRSA(JPNINV,JPANAL)
NAMELIST / NAMPRE / IPRSK, IPRSA
!****-------------------------------------------------------------------
