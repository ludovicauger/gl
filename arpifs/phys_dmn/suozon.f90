      SUBROUTINE SUOZON ( KIDIA,KFDIA,KLON,KLEV,
     &                    PROFO3,LDQINT,PRESI,PRDELP)

!     ROUTINE DE CALCUL ACTIF .
!**** *SUOZON* INITIALISATION DE PROFILS VERTICAUX D'OZONE

!     But.   INITIALISATION DE UN OU PLUSIEURS PROFILS VERTICAUX D'OZONE
!     ----   A PARTIR D'UN PROFIL CLIMATOLOGIQUE,
!           SOIT EN QUANTITE INTEGREE DOUBLE AU DESSUS D'UNE COUCHE (LDQINT=.TRU
!           SOIT EN RAPPORT DE MELANGE (LDQINT=.FALSE.)

!**   Interface.
!     ----------
!        *CALL* *SUOZON ( KIDIA,KFDIA,KLON,KLEV,
!    S                    PROFO3,LDQINT,PRESI,PRDELP)

!        Arguments explicites :
!        ----------------------

!       KIDIA    : DEBUT DES BOUCLES HORIZONTALES
!                  BEGINNING OF HORIZONTAL LOOPS
!       KFDIA    : FIN DES BOUCLES HORIZONTALES
!                  END OF HORIZONTAL LOOPS
!       KLON      : DIMENSION HORIZONTALE                       (input)
!       KLEV      : DIMENSION VERTICALE                         (input)
!       PROFO3   : PROFIL VERTICAL D'OZONE
!              (0): VALEUR AU-DESSUS DU MODELE                  (output)
!       LDQINT     : INDICATEUR DU TYPE DE PROFIL
!                   .TRUE.  QUANTITE TOTALE AU DESSUS D'UNE COUCHE x2
!                   .FALSE. RAPPORT DE MELANGE MASSIQUE         (input)
!       PRESI    : PRESSION DE L'INTER-COUCHE                  (input)
!       PRDELP    : INVERSE DE L'EPAISSEUR EN PRESSION
!                   DE LA COUCHE                                (input)


!        Arguments implicites :
!        ----------------------
!       Les points de grille du modele.

!     Methode.
!     --------
!         L'ozone est une fonction de la pression P

!        |0                a
!        | qO3 dp =  --------------
!        |P           1 + (b/P)**3/2

!           a = ZQO31
!           b = ZQO32

!     On peut donc approximer le rapport de melange d'ozone

!                        1    |Pj
!              QO3 =  ------- |   qO3 dp
!                      Pi-Pj  |Pi


!     Reference.
!    -----------
!         AUCUNE

!     Auteur.
!    --------
!         A. Lasserre-Bigorry

!     Modifications :
!    ----------------
!         Original : 91-07-22
!         M. Deque 91-09-25

!     ------------------------------------------------------------------



      IMPLICIT LOGICAL (L)


      REAL PROFO3(KLON,0:KLEV),PRESI(KLON,0:KLEV),PRDELP(KLON,KLEV)

!*
!     ------------------------------------------------------------------
!     1. CALCULS PRELIMINAIRES ET DIVERSES INITIALISATIONS


      ZEPSO=1.E-03
      ZQO31=0.6012 E-01
      ZQO32=0.3166 E+04
      ZQO32=SQRT(ZQO32*ZQO32*ZQO32)

!*
!     ------------------------------------------------------------------
!     2.  INITIALISATION DE L'OZONE


      DO JLEV=0,KLEV
        DO JLON=KIDIA,KFDIA
          ZP=MAX(ZEPSO,PRESI(JLON,JLEV))
          PROFO3(JLON,JLEV)=(2.*ZQO31)/( 1. + ZQO32/SQRT(ZP*ZP*ZP) )
        ENDDO
      ENDDO
      IF (.NOT.LDQINT) THEN
        DO JLEV=KLEV,1,-1
          DO JLON=KIDIA,KFDIA
            PROFO3(JLON,JLEV)=(PROFO3(JLON,JLEV)-PROFO3(JLON,JLEV-1))
     &                        *PRDELP(JLON,JLEV)*0.5
          ENDDO
        ENDDO
        DO JLON=KIDIA,KFDIA
          PROFO3(JLON,0)=PROFO3(JLON,0)/MAX(ZEPSO,PRESI(JLON,0))*0.5
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE SUOZON
