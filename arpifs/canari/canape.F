      SUBROUTINE CANAPE
!****------------------------------------------------------------------------
!**** DK CANAPE : DEFINITION DU MODELE STATISTIQUE
!****    ------
!**** Auteurs : VC 04/94, FT 05/94
!****------------------------------------------------------------------------
!  BUT : INITIALISATION DES DIFFERENTS COEFFICIENTS POUR LA DEFINITION DU
!  ---   MODELE STATISTIQUE :
!            - PORTEES HORIZONTALES ET VERTICALES,
!            - ECART-TYPES,
!            - NIVEAUX PRESSIONS DE REFERENCE.

!  ROUTINE APPELANTE :    *CALIFE*
!  -----------------

!  SOUS-PROGRAMMES APPELES :   aucun
!  -----------------------

!  ARGUMENTS D'ENTREE :  aucun
!  ------------------

!  ARGUMENTS DE SORTIE :
!  -------------------
!     Explicite : aucun

!     Implicite : - QAREF : tableau REF_STAT
!****------------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE YOMCST   , ONLY : ROMEGA   ,RG       ,RD
      USE YOMLUN   , ONLY : NULOUT
      USE QAPASS   , ONLY : JPNVS
      USE QAREF    , ONLY : REF_STAT ,REF_SST


!**--------------------------------------------------------------------------
!**  - 1 - Initialisation des valeurs de reference.
!**        ---------------------------------------
!**

      REF_STAT( 1,1) = 100000.
      REF_STAT( 2,1) =  95000.
      REF_STAT( 3,1) =  90000.
      REF_STAT( 4,1) =  85000.
      REF_STAT( 5,1) =  80000.
      REF_STAT( 6,1) =  70000.
      REF_STAT( 7,1) =  60000.
      REF_STAT( 8,1) =  50000.
      REF_STAT( 9,1) =  40000.
      REF_STAT(10,1) =  30000.
      REF_STAT(11,1) =  25000.
      REF_STAT(12,1) =  20000.
      REF_STAT(13,1) =  15000.
      REF_STAT(14,1) =  10000.
      REF_STAT(15,1) =   7000.
      REF_STAT(16,1) =   5000.
      REF_STAT(17,1) =   3000.
      REF_STAT(18,1) =   2000.
      REF_STAT(19,1) =   1000.

      REF_STAT( 1,2) =  8.00
      REF_STAT( 2,2) =  8.20
      REF_STAT( 3,2) =  8.60
      REF_STAT( 4,2) =  9.00
      REF_STAT( 5,2) =  9.40
      REF_STAT( 6,2) =  9.90
      REF_STAT( 7,2) = 11.50
      REF_STAT( 8,2) = 12.80
      REF_STAT( 9,2) = 14.40
      REF_STAT(10,2) = 16.40
      REF_STAT(11,2) = 17.70
      REF_STAT(12,2) = 19.20
      REF_STAT(13,2) = 22.60
      REF_STAT(14,2) = 25.00
      REF_STAT(15,2) = 27.40
      REF_STAT(16,2) = 30.00
      REF_STAT(17,2) = 33.00
      REF_STAT(18,2) = 35.50
      REF_STAT(19,2) = 40.00

      REF_STAT( 1,3) =  1.90
      REF_STAT( 2,3) =  1.80
      REF_STAT( 3,3) =  1.70
      REF_STAT( 4,3) =  1.60
      REF_STAT( 5,3) =  1.50
      REF_STAT( 6,3) =  1.40
      REF_STAT( 7,3) =  1.40
      REF_STAT( 8,3) =  1.40
      REF_STAT( 9,3) =  1.40
      REF_STAT(10,3) =  1.50
      REF_STAT(11,3) =  1.60
      REF_STAT(12,3) =  1.70
      REF_STAT(13,3) =  1.80
      REF_STAT(14,3) =  1.90
      REF_STAT(15,3) =  2.00
      REF_STAT(16,3) =  2.10
      REF_STAT(17,3) =  2.20
      REF_STAT(18,3) =  2.30
      REF_STAT(19,3) =  2.40

      IF (NCONF.NE.131) THEN
        REF_STAT( 1,4) =  2.50
        REF_STAT( 2,4) =  2.50
        REF_STAT( 3,4) =  2.50
        REF_STAT( 4,4) =  2.60
        REF_STAT( 5,4) =  2.70
        REF_STAT( 6,4) =  2.80
        REF_STAT( 7,4) =  3.20
        REF_STAT( 8,4) =  3.50
        REF_STAT( 9,4) =  3.90
        REF_STAT(10,4) =  4.20
        REF_STAT(11,4) =  4.40
        REF_STAT(12,4) =  4.60
        REF_STAT(13,4) =  4.60
        REF_STAT(14,4) =  4.60
        REF_STAT(15,4) =  4.60
        REF_STAT(16,4) =  4.70
        REF_STAT(17,4) =  5.00
        REF_STAT(18,4) =  5.20
        REF_STAT(19,4) =  5.40
      ELSE
        REF_STAT( 1,4) =  2.30
        REF_STAT( 2,4) =  2.30
        REF_STAT( 3,4) =  2.30
        REF_STAT( 4,4) =  2.30
        REF_STAT( 5,4) =  2.40
        REF_STAT( 6,4) =  2.50
        REF_STAT( 7,4) =  2.75
        REF_STAT( 8,4) =  3.00
        REF_STAT( 9,4) =  3.50
        REF_STAT(10,4) =  3.70
        REF_STAT(11,4) =  3.50
        REF_STAT(12,4) =  3.50
        REF_STAT(13,4) =  3.40
        REF_STAT(14,4) =  3.30
        REF_STAT(15,4) =  3.20
        REF_STAT(16,4) =  3.70
        REF_STAT(17,4) =  4.40
        REF_STAT(18,4) =  4.90
        REF_STAT(19,4) =  5.40
      ENDIF

      REF_SST = 300000.

!**--------------------------------------------------------------------------
!**  - 2 - Normalisation de ces valeurs de reference.
!**        -----------------------------------------
!**

      DO JI = 1 , JPNVS
        REF_STAT(JI,2) = RG * REF_STAT(JI,2)
        REF_STAT(JI,5) = 0.5 * (RD*REF_STAT(JI,3)/REF_STAT(JI,2))**2
        REF_STAT(JI,5) = REAL(NINT( REF_STAT(JI,5) * 100. )) * 0.01
        REF_STAT(JI,6) = REF_STAT(JI,2) / (REF_STAT(JI,4) * ROMEGA)
        REF_STAT(JI,6) = REAL(NINT(REF_STAT(JI,6)*0.0001)) * 10000.
      ENDDO

!**--------------------------------------------------------------------------
!**  - 3 - Impressions.
!**        -----------
!**

      WRITE(NULOUT,
     &      '('' CANAPE : definition du modele statistique '')')
      WRITE(NULOUT,'(/,A62,/,(5F10.2),2X,F10.2)')
     &' pression   sigmaphi   sigmattt  sigmavuv    kp      portee  ',
     & ((REF_STAT(JJ,JI),JI=1,6),JJ=1,JPNVS)
      WRITE(NULOUT,'(/)')

!**--------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANAPE
