      SUBROUTINE OULAN_MOISJOUR_TO_QUANTIEME
     &  (K_ANNEE,K_MOIS,K_JOUR,KANTIEME)
!-----------------------------------------------------------------------

      DIMENSION I_MOIS(12)
      SAVE I_MOIS
      DATA I_MOIS/31,28,31,30,31,30,31,31,30,31,30,31/

!  ATTENTION : faux pour 2100

      IF ( MOD( K_ANNEE , 4 ).EQ.0 ) I_MOIS(2) = 29

!-----------------------------------------------------------------------
! valeur par defaut si K_MOIS ou K_JOUR sont incoherents

      KANTIEME = 0

      IF ( K_MOIS.GT.0 .AND. K_MOIS.LE.12 ) THEN
        IF ( K_JOUR.GT.0 .AND. K_JOUR.LE.I_MOIS(K_MOIS) ) THEN
          KANTIEME = K_JOUR
          DO J=1,K_MOIS-1
            KANTIEME = KANTIEME + I_MOIS(J)
          ENDDO
        ENDIF
      ENDIF

!-----------------------------------------------------------------------

      RETURN
      END
