C****-------------------------------------------------------------------
C**** NA NAMPRE : selection des predicteurs pour les analyses
C**** ---------
C**** Auteurs   : VC 08/94
C****-------------------------------------------------------------------
C***  IPRSK : tableau contenant les predicteurs voulus pour les controles
C***  IPRSA : tableau contenant les predicteurs voulus pour les analyses
C****-------------------------------------------------------------------
      INTEGER IPRSK(JPNINV,JPCHEK), IPRSA(JPNINV,JPANAL)
      NAMELIST / NAMPRE / IPRSK, IPRSA
C****-------------------------------------------------------------------
