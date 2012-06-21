      SUBROUTINE TSL(KH,KDJ,PGELAT,PGELAM,PGEMU)
!****-------------------------------------------------------------------
!****   TSL : CALCUL DU TEMPS SOLAIRE LOCAL MODIFIE
!****   ---
!**** Auteur :   D. Giard 05/94
!****-------------------------------------------------------------------

      USE YOMCST   , ONLY : RPI
      USE YOMRIP   , ONLY : RWSOVR   ,RCODEC   ,RSIDEC

#ifdef DOC
!*** BUT : CALCUL DU TEMPS SOLAIRE LOCAL MODIFIE, ARRONDI A L'HEURE LA PLUS
!*** ---    PROCHE, POUR L'UTILISATION DES POLYNOMES DE F.BOUTTIER DANS
!***        L'ANALYSE DE SURFACE ASSOCIEE A ISBA
!***        CALCUL DE LA DUREE DU JOUR (EN HEURES)

!*** SEQUENCE D'APPEL : CALL TSL(KH,KDJ,PGELAT,PGELAM,PGEMU), DANS CACSTS
!*** ----------------

!*** ARGUMENTS D'ENTREE :  PGELAT, PGELAM, PGEMU: REPERAGE GEOGRAPHIQUE
!*** ------------------

!*** ARGUMENTS DE SORTIE : KH   : TEMPS SOLAIRE LOCAL MODIFIE, EN HEURE
!*** ------------------    KDJ  : DUREE DU JOUR, EN HEURES

!*** COMMONS UTILISES : - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE
!*** ----------------   - YOMRIP - CONSTANTES LIEES A LA DATE ET L'HEURE

!*** ALGORITHME : - CALCUL DE LA DUREE DU JOUR A LA LATITUDE DU POINT
!*** ----------   - CALCUL DU TEMPS SOLAIRE LOCAL
!***              - MODIFICATION POUR SE RAMENER A UN RAPPORT JOUR/NUIT=1
!***              - ARRONDI A L'HEURE LA PLUS PROCHE
!***-----------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      Z2PI= 2.*RPI
      ZEPS= 1.E-10
! latitude et declinaison differentes de +/- pi/2
      IF (ABS(PGEMU).LT.1.-ZEPS .AND. ABS(RCODEC).GT.ZEPS) THEN
        ZTG= TAN(PGELAT)*RSIDEC/RCODEC
! latitudes basses ou moyennes (jour et nuit)
        IF (ABS(ZTG).LT.1.-ZEPS) THEN
!C duree de la nuit, duree du jour, milieu de la nuit, milieu du jour (radians)
          ZDN= 2.*ACOS(ZTG)
          ZDJ= Z2PI - ZDN
          ZMN= Z2PI - RWSOVR
          ZMJ= ZMN - SIGN(RPI,ZMN-RPI)
!C ecarts par rapport aux milieux de la nuit et du jour (heure reelle, radians)
          ZN= PGELAM -ZMN
          ZN= ZN +MAX(SIGN(Z2PI,-ZN-RPI),0.) -MAX(SIGN(Z2PI,ZN-RPI),0.)
          ZJ= PGELAM -ZMJ
          ZJ= ZJ +MAX(SIGN(Z2PI,-ZJ-RPI),0.) -MAX(SIGN(Z2PI,ZJ-RPI),0.)
!C temps solaire local modifie (radians) : cas de la nuit, du jour
          IF (ABS(ZN).LE..5*ZDN) THEN
            ZH= ZN*RPI/ZDN + MAX(SIGN(Z2PI,-ZN),0.)
          ELSE
            ZH= RPI + ZJ*RPI/ZDJ
          ENDIF
!C conversion en heures
          ZCV= 12./RPI
          KDJ= NINT(ZDJ*ZCV)
          KH= NINT(ZH*ZCV)
          IF (KH.EQ.0) KH= 24
! hautes latitudes : jour polaire
        ELSEIF (ZTG.GE.1.-ZEPS) THEN
          KDJ= 24
          KH= 12
! hautes latitudes : nuit polaire
        ELSE
          KDJ= 0
          KH= 0
        ENDIF
! poles ou declinaison egale a +/- pi/2
      ELSE
        ZMU0= PGEMU*RSIDEC
        IF (ZMU0.GT.ZEPS) THEN
          KDJ= 24
          KH= 12
        ELSE
          KDJ= 0
          KH= 0
        ENDIF
      ENDIF

      IF (KH.LT.0.OR.KH.GT.24) CALL ABOR1(' PB TSL : HEURE ERRONEE')
      IF (KDJ.LT.0.OR.KDJ.GT.24)
     &       CALL ABOR1(' PB TSL : DUREE DU JOUR ERRONEE')

      RETURN
      END SUBROUTINE TSL
