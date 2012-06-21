SUBROUTINE CASTOR
!****-------------------------------------------------------------------
!****  CASTOR : SYSTEME DE TRI DES OBSERVATIONS POUR  LES RESIDUS
!****  ------
!****  AUTEUR : PATRICK MOLL
!****-------------------------------------------------------------------
!**   BUT.
!**   ---
!**     PREPARATION DES PAQUETS D'OBSERVATION POUR LE MULTITASKING
!**     DU CALCUL DES RESIDUS.
!**     POUR CHAQUE PAQUET, ON DEFINIT 3 PARAMETRES :
!**     * MTYPOB(NSET)              TYPE D'OBSERVATION
!**     * MLNSET(NSET)              TAILLE DU PAQUET
!**     * MABNOB(MLNSET(NSET),NSET) TABLE CONTENANT LES ADRESSES DES TRAINS
!**                                 COMPOSANT LE PAQUET
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
USE PARDIMO  , ONLY : JPNOTP
USE YOMANCS  , ONLY : RMDI
USE YOMDIMO  , ONLY : NMXSET   ,NMXLEN
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB   ,NSETOT
USE YOMCMHDR , ONLY : NCMTLA   ,NCMSTD
USE YOMLUN   , ONLY : NULOUT


IMPLICIT NONE


INTEGER_M :: INBOTP(10), INHALO(10)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IHALO, ISTD, JABNOB, JSET, JTYP


#include "qabitu.h"
#include "fcobs.h"

!**---------------------------------------------------------------------
!**    1.    INITIALISATIONS ET TESTS DE BASE.
!**          --------------------------------

MLNSET(:)=0
INBOTP(:)=0
INHALO(:)=0
NSETOT=0

!  test necessaire pour la configuration E701
IF ( LELAM ) THEN
  DO JTYP = 1 , JPNOTP
    DO JABNOB = MPROTP(JTYP)+1 , MPROTP(JTYP)+MNBOTP(JTYP)
      IF ( ROBSAR(MOBPNT(JABNOB)+NCMTLA) /= RMDI ) THEN
        INBOTP(JTYP)=INBOTP(JTYP)+1
      ENDIF
    ENDDO
  ENDDO
ENDIF

!  test necessaire pour supprimer le halo (cas distribue)
IF ( LMESSP .AND. NPROC > 1 ) THEN
  DO JTYP = 1 , JPNOTP
    DO JABNOB = MPROTP(JTYP)+1 , MPROTP(JTYP)+MNBOTP(JTYP)
      ISTD = INTREA(ROBSAR(MOBPNT(JABNOB)+NCMSTD))
      IHALO = KBITLU(ISTD,9,1)
      IF ( IHALO /= 1 ) INHALO(JTYP)=INHALO(JTYP)+1
    ENDDO
  ENDDO
ENDIF

!**---------------------------------------------------------------------
!**    2.    PREPARATION DES PAQUETS D'OBS POUR CANARI.
!**          -----------------------------------------

DO JTYP = 1 , JPNOTP

  IF ( MNBOTP(JTYP) /= 0 ) THEN

    IF ( LELAM .AND. INBOTP(JTYP) == 0 ) CYCLE
    IF ( LMESSP .AND. NPROC > 1.AND. INHALO(JTYP) == 0 ) CYCLE

    NSETOT = NSETOT + 1
    MTYPOB(NSETOT) = JTYP

    DO JABNOB = MPROTP(JTYP)+1 , MPROTP(JTYP)+MNBOTP(JTYP)

!  test necessaire pour la configuration E701
      IF ( ROBSAR(MOBPNT(JABNOB)+NCMTLA) /= RMDI ) THEN

!  retrait du halo dans le cas distribue
        IF ( LMESSP .AND. NPROC > 1 ) THEN
          ISTD = INTREA(ROBSAR(MOBPNT(JABNOB)+NCMSTD))
          IHALO = KBITLU(ISTD,9,1)
          IF ( IHALO == 1 ) CYCLE
        ENDIF

        IF ( MLNSET(NSETOT) == NMXLEN )   THEN
          NSETOT = NSETOT + 1
          MTYPOB(NSETOT) = JTYP
        ENDIF
        MLNSET(NSETOT) = MLNSET(NSETOT) + 1
        MABNOB(MLNSET(NSETOT),NSETOT) = JABNOB

      ENDIF
    ENDDO
  ENDIF
ENDDO

WRITE(NULOUT,*) '  '
WRITE(NULOUT,*) ' RESULTAT DE LA FABRICATION DES PAQUETS D OBS'
WRITE(NULOUT,*) '  '
DO JSET = 1 , NSETOT
  WRITE(NULOUT,*) ' PAQUET NO ',JSET,',  TYPE NO ',MTYPOB(JSET),&
   &',  CONTIENT ',MLNSET(JSET),' OBS'
ENDDO

IF ( NSETOT > NMXSET ) THEN
  WRITE(NULOUT,*) ' *** CAUTION! THE BEAVER IS DAMAGED!!!'
  WRITE(NULOUT,*) ' *** YOU WENT OUT OF BOUNDS IN ARRAYS :'
  WRITE(NULOUT,*) ' *** MTYPOB, MLNSET, MABNOB (YOMOBSET).'
  WRITE(NULOUT,*) '     NSETOT=',NSETOT,' WHILE NMXSET=',NMXSET
  CALL ABOR1('CASTOR')
ENDIF

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CASTOR
