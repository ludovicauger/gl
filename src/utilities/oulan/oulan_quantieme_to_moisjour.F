      SUBROUTINE OULAN_QUANTIEME_TO_MOISJOUR
     &  (K_ANNEE,KANTIEME,K_MOIS,K_JOUR)
!-----------------------------------------------------------------------

      DIMENSION I_MOIS(12)
      SAVE I_MOIS
      DATA I_MOIS/31,28,31,30,31,30,31,31,30,31,30,31/

!  ATTENTION : faux pour 2100

      IF ( MOD( K_ANNEE ,4 ).EQ.0 ) I_MOIS(2) = 29

!-----------------------------------------------------------------------

      K_JOUR = MAX( 0 , KANTIEME )
      K_MOIS = 1

 1    IF ( K_JOUR.GT.I_MOIS(K_MOIS) ) THEN
        IF ( K_MOIS.LT.12 ) THEN
          K_JOUR = K_JOUR - I_MOIS(K_MOIS)
          K_MOIS = K_MOIS + 1
          GOTO 1
        ELSE
          K_JOUR = 0
          K_MOIS = 1
        ENDIF
      ENDIF

!-----------------------------------------------------------------------

      RETURN
      END
