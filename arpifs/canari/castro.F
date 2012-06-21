      SUBROUTINE CASTRO
!--------------------------------------------------------------------
!  DK CASTRO : Selection des observations utilisees dans CANARI
!     ------
!  auteur        : Ph. Caille  10/91
!  modifications : Ph. Caille  03/96
!--------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCMLAT   ,
     &            NCMLON   ,NCDTBP   ,NCDTOC
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMANCS  , ONLY : RDEGREES
      USE QACTDO   , ONLY : LADSY    ,LADAI    ,LADSB    ,LADDR    ,
     &            LADTP    ,LADPL    ,LADST    ,LADPB    ,LADSC    ,
     &            LADRA
      USE QAOBEX   , ONLY : MOXPNT   ,MNBOTL

#ifdef DOC

!  But : selection des obs. effectivement utilisees dans CANARI
!  ---    
!  Sequence d'appel     : CALL CASTRO
!  ----------------
!  Sous-programme amont : CAMELO
!  --------------------
!  Sous-programmes aval : CAILLO
!  --------------------
!  COMMON utilises      : QAFICO  QACTDO  QAOBEX
!  ---------------        PARDIMO PARCMA
!                         YOMOBA  YOMANCS YOMDIMO YOMCMHDR YOMCOCTP 
!--------------------------------------------------------------------
#endif
      IMPLICIT  LOGICAL(L)


#include "fcobs.h"

      INTEGER   ILEPRI(NOBTOT)

      ILEPRI = 0
      MNBOTL = 0

      IF ( NOBTOT.GE.1 ) THEN
        MOBPNT(1) = 0
        DO JO = 2 , NOBTOT
          MOBPNT(JO) = MOBPNT(JO-1) +
     &     INTREA( ROBSAR(MOBPNT(JO-1)+NCMRLN) )
        ENDDO
      ENDIF

!--------------------------------------------------------------------
!  - 1 -  Boucle sur les observations lues
!         --------------------------------


      DO JO = 1 , NOBTOT
        IADO = MOBPNT(JO)
        IOTP = INTREA( ROBSAR(IADO+NCMOTP) )
        IOCH = INTREA( ROBSAR(IADO+NCMOCH) )
        ICDT = IBITS(IOCH,NCDTBP,NCDTOC)
        ZLAT = REAL( INT(ROBSAR(IADO+NCMLAT)*RDEGREES*1000.) ) * 0.001
        ZLON = REAL( INT(ROBSAR(IADO+NCMLON)*RDEGREES*1000.) ) * 0.001

        MNBOTL(IOTP) = MNBOTL(IOTP) + 1

!  Selection du message
!  --------------------
        ISELECT = 0

        IF ((IOTP.EQ.NSYNOP.AND.LADSY).OR.(IOTP.EQ.NAIREP.AND.LADAI).OR.
     &      (IOTP.EQ.NSATOB.AND.LADSB).OR.(IOTP.EQ.NDRIBU.AND.LADDR).OR.
     &      (IOTP.EQ.NTEMP .AND.LADTP).OR.(IOTP.EQ.NPILOT.AND.LADPL).OR.
     &      (IOTP.EQ.NSATEM.AND.LADST).OR.(IOTP.EQ.NPAOB .AND.LADPB).OR.
     &      (IOTP.EQ.NSCATT.AND.LADSC).OR.(IOTP.EQ.NRARAD.AND.LADRA))
     &    CALL CAILLO(IOTP,ICDT,ZLAT,ZLON,ISELECT)

!  Initialisation des pointeurs
!  ----------------------------
        MOXPNT(JO) = MOBPNT(JO)
        ILEPRI(JO) = ISELECT

      ENDDO

!--------------------------------------------------------------------
!  - 2 -  Mise a jour de MOBPNT et de NOBTOT
!         ----------------------------------


      INBO = 0

      DO JO = 1 , NOBTOT
        IF ( ILEPRI(JO).EQ.1 ) THEN
          INBO = INBO + 1
          MOBPNT(INBO) = MOXPNT(JO)
        ENDIF
      ENDDO

      DO JO = INBO+1 , NOBTOT
        MOBPNT(JO) = 0
      ENDDO

      NOBTOT = INBO

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CASTRO
