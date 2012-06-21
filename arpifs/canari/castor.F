      SUBROUTINE CASTOR
!****-------------------------------------------------------------------
!**** CASTOR : SYSTEME DE TRI DES OBSERVATIONS POUR  LES RESIDUS
!**** ------
!**** AUTEUR : PATRICK MOLL
!****-------------------------------------------------------------------
!**   BUT.
!**   ----
!**   PREPARATION DES PAQUETS D'OBSERVATION POUR LE MULTITASKING
!**   DU CALCUL DES RESIDUS.
!**   POUR CHAQUE PAQUET, ON DEFINIT 3 PARAMETRES :
!**     * MTYPOB(NSET)              TYPE D'OBSERVATION
!**     * MLNSET(NSET)             TAILLE DU PAQUET
!**     * MABNOB(MLNSET(NSET),NSET) TABLE CONTENANT LES ADRESSES DES TRAINS
!**                                 COMPOSANT LE PAQUET
!**   ARGUMENTS IMPLICITES : pardimo
!**                          yomdimo
!**                          yomoba    MPROTP, MNBOTP, MOBPNT
!**                          yomoset   MTYPOB, MLNSET, MABNOB
!**                          yomcmhdr  NCMTLA, NCMSTD
!**                          yomlun    NULOUT
!****-------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
      USE PARDIMO  , ONLY : JPNOTP
      USE YOMANCS  , ONLY : RMDI
      USE YOMDIMO  , ONLY : NMXSET   ,NMXLEN
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB   ,NSETOT
      USE YOMCMHDR , ONLY : NCMTLA   ,NCMSTD
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

      INTEGER INBOTP(10)

#include "qabitu.h"
#include "fcobs.h"

!**---------------------------------------------------------------------
!**    1.    PREPARATION DES PAQUETS D'OBS POUR CANARI
!**          -----------------------------------------

! Initialisation du tableau MLNSET
      MLNSET = 0

! Initialisation du tableau INOBTP
      INBOTP=0

      NSETOT=0

!  test necessaire pour la configuration E701
      IF ( LELAM ) THEN
        DO JTYP = 1,JPNOTP
          DO JABNOB = MPROTP(JTYP)+1,MPROTP(JTYP)+MNBOTP(JTYP)
            IF ( ROBSAR(MOBPNT(JABNOB)+NCMTLA).NE.RMDI ) THEN
              INBOTP(JTYP) = INBOTP(JTYP)+1
            ENDIF
          ENDDO
        ENDDO
      ENDIF
      DO JTYP = 1 , JPNOTP
        IF ( MNBOTP(JTYP) .NE. 0 ) THEN

!  test necessaire pour la configuration E701
          IF ( LELAM .AND. INBOTP(JTYP) .EQ. 0 ) CYCLE
          NSETOT = NSETOT + 1
          MTYPOB(NSETOT) = JTYP

          DO JABNOB = MPROTP(JTYP)+1 , MPROTP(JTYP)+MNBOTP(JTYP)

!  test necessaire pour la configuration E701
            IF (ROBSAR(MOBPNT(JABNOB)+NCMTLA) .NE. RMDI) THEN

! Retrait du halo nec dans le cas distribue
              IF ( LMESSP.AND.(NPROC.GT.1) ) THEN
                ISTD = INTREA(ROBSAR(MOBPNT(JABNOB)+NCMSTD))
                IHALO = KBITLU(ISTD,9,1)
                IF (IHALO.EQ.1) CYCLE
              ENDIF

              IF ( MLNSET(NSETOT) .EQ. NMXLEN )   THEN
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
        WRITE(NULOUT,*) ' PAQUET NO ',JSET,',  TYPE NO ',MTYPOB(JSET),
     &                  ',  CONTIENT ',MLNSET(JSET),' OBS'
      ENDDO

      IF (NSETOT .GT. NMXSET) THEN
        WRITE(NULOUT,*) ' *** CAUTION! THE BEAVER IS DAMAGED!!!'
        WRITE(NULOUT,*) ' *** YOU WENT OUT OF BOUNDS IN ARRAYS :'
        WRITE(NULOUT,*) ' *** MTYPOB, MLNSET, MABNOB (YOMOBSET).'
        WRITE(NULOUT,*) '     NSETOT=',NSETOT,' WHILE NMXSET=',NMXSET
        CALL ABOR1('CASTOR')
      ENDIF

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASTOR
