      SUBROUTINE CADAVR
!-----------------------------------------------------------------------
! DK CADAVR : DETERMINATION, ADAPTATION ET VERIFICATION DES RESIDUS
!    ------
!  Auteurs : AAD team
!-----------------------------------------------------------------------
!   BUT   : ROUTINE DE CONTROLE DES RESIDUS OBSERVES DE NIVEAU 4
!-----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE QALBAR   , ONLY : LRESCPL

      IMPLICIT LOGICAL(L)


      CHARACTER CLCONF*9

!-----------------------------------------------------------------------
!  - 1 -  Impressions suivant le type des residus calcules
!         ------------------------------------------------


      WRITE (NULOUT,101)
 101  FORMAT(//,5X,' ************************************** ',/,
     &          5X,' *      Initialisation de NCMxxx      * ',/,
     &          5X,' ************************************** ',/)

!-----------------------------------------------------------------------
!  - 2 -  Interpolation horizontale des erreurs de l'ebauche
!         --------------------------------------------------


      IF ( LRESCPL ) THEN
        WRITE(NULOUT,'('' Interpolation erreur guess (s/p CAHORR)'')')
        CALL CAHORR
      ENDIF

!-----------------------------------------------------------------------
!  - 3 -  Appel a STEPO dans la configuration 'OBS'
!         -----------------------------------------


      IF ( LRESCPL ) THEN
        WRITE(NULOUT,'('' Interpolation guess (s/p STEPO)'')')
      ELSE
        WRITE(NULOUT,'('' Interpolation analyse (s/p STEPO)'')')
      ENDIF
!ms
      CLCONF(1:9)='0M100C000'
!ms
      CALL STEPO(CLCONF)

!-----------------------------------------------------------------------
!  - 4 -  Verification des residus et ecriture des flags
!         ----------------------------------------------


      WRITE(NULOUT,'(/,'' Verification des residus (s/p CANCER)'')')
      CALL CANCER

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CADAVR
