!****-------------------------------------------------------------------
!**** NA NAMPRE : selection des predicteurs pour les analyses
!**** ---------
!**** Auteurs   : VC 08/94
!****-------------------------------------------------------------------
!***  IPRSK : tableau contenant les predicteurs voulus pour les controles
!***  IPRSA : tableau contenant les predicteurs voulus pour les analyses
!****-------------------------------------------------------------------
      INTEGER IPRSK(JPNINV,JPCHEK), IPRSA(JPNINV,JPANAL)
      NAMELIST / NAMPRE / IPRSK, IPRSA
!****-------------------------------------------------------------------
