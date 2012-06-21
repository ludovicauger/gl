!OPTIONS XOPT(NOEVAL)
SUBROUTINE SUOZON ( KIDIA,KFDIA,KLON,KLEV,PROFO3,LDQINT,PRESI,PRDELP,LO3ABC,PVO3ABC)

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
!       LO3ABC    : Switch to use climatological profile        (input)
!       PVO3ABC   : Climatological coef                         (input)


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
!         Y. Bouteloup 02-03-30  : Use of climatological profiles

!     ------------------------------------------------------------------




#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON

!     DUMMY LOGICAL SCALARS
LOGICAL LDQINT,LO3ABC




REAL_B :: PROFO3(KLON,0:KLEV),PRESI(KLON,0:KLEV),PRDELP(KLON,KLEV)
REAL_B :: PVO3ABC(KLON,3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZEPSO, ZP, ZQO3A, ZQO3B, ZQO3C, ZQO31, ZQO32


!*
!     ------------------------------------------------------------------
!     1. CALCULS PRELIMINAIRES ET DIVERSES INITIALISATIONS


ZEPSO=1.E-03_JPRB
ZQO31=0.6012E-01_JPRB
ZQO32=0.3166E+04_JPRB
ZQO32=SQRT(ZQO32*ZQO32*ZQO32)

!*
!     ------------------------------------------------------------------
!     2.  INITIALISATION DE L'OZONE


DO JLEV=0,KLEV
   IF (LO3ABC) THEN
     DO JLON=KIDIA,KFDIA
       ZQO3A=PVO3ABC(JLON,1)
       ZQO3B=PVO3ABC(JLON,2)
       ZQO3C=PVO3ABC(JLON,3)/2._JPRB
       ZP=MAX(ZEPSO,PRESI(JLON,JLEV))
       PROFO3(JLON,JLEV)=(_TWO_*ZQO3A)/( _ONE_ + EXP(ZQO3C*LOG(ZQO3B/ZP)) )
     ENDDO
   ELSE
     DO JLON=KIDIA,KFDIA
       ZP=MAX(ZEPSO,PRESI(JLON,JLEV))
       PROFO3(JLON,JLEV)=(_TWO_*ZQO31)/( _ONE_ + ZQO32/SQRT(ZP*ZP*ZP) )
     ENDDO
   ENDIF  
ENDDO
IF (.NOT.LDQINT) THEN
  DO JLEV=KLEV,1,-1
    DO JLON=KIDIA,KFDIA
      PROFO3(JLON,JLEV)=(PROFO3(JLON,JLEV)-PROFO3(JLON,JLEV-1))&
       &*PRDELP(JLON,JLEV)*_HALF_
    ENDDO
  ENDDO
  DO JLON=KIDIA,KFDIA
    PROFO3(JLON,0)=PROFO3(JLON,0)/MAX(ZEPSO,PRESI(JLON,0))*_HALF_
  ENDDO
ENDIF

RETURN
END SUBROUTINE SUOZON
