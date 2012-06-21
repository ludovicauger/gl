      SUBROUTINE CASTRO
!--------------------------------------------------------------------
!   CASTRO : Selection des observations utilisees dans CANARI
!   ------
!  auteur        : Ph. Caille  10/91
!  modifications : Ph. Caille  03/96
!                : R. AJJAJI   06/98 Canari/Aladin(LMESSP=.T.)
!--------------------------------------------------------------------

!  But : selection des obs. effectivement utilisees dans CANARI
!  ---    
!  Sequence d'appel     : CALL CASTRO
!  ----------------
!  Sous-programme amont : CAMELO
!  --------------------
!  Sous-programmes aval : CAEXSO CAILLO
!  --------------------
!  COMMON utilises      : QAFICO  QACTDO  QAOBEX
!  ---------------        PARDIMO PARCMA
!                         YOMOBA  YOMANCS YOMDIMO YOMCMHDR YOMCOCTP 
!--------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOTG  ,NOBTOT
      USE YOMCT0   , ONLY : LMESSP   ,LELAM    ,NPROC
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMOTP   ,NCMOCH   ,NCMLAT   ,
     &            NCMLON   ,NCMTLA   ,NCMTLO   ,NCDTBP   ,NCDTOC   ,
     &            NCMSTD
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMANCS  , ONLY : RDEGREES
      USE QACTDO   , ONLY : LADSY    ,LADAI    ,LADSB    ,LADDR    ,
     &            LADTP    ,LADPL    ,LADST    ,LADPB    ,LADSC    ,
     &            LADRA
      USE QAOBEX   , ONLY : MOXPNT   ,MNBOTL
      USE YOMMP    , ONLY : MYPROC
      USE YOMANCS  , ONLY : RMDI
      USE YOMDIMHA , ONLY : NOBSTOTHA,NOBSTOTHA2
      USE YOMGLOBS , ONLY : NSTAGLOBS
      USE YOMGLOBS2, ONLY : NSELOBS

      IMPLICIT  LOGICAL(L)

#include "fcobs.h"

      INTEGER   ILEPRI(NOBTOT)
      INTEGER   INUMOB(NOBTOT)

!--------------------------------------------------------------------

      ILEPRI = 0
      MNBOTL = 0

! Dans le cas du distribue sur plusieurs processeurs, il faut
! redimensionner MOBPNT pour prendre en compte les obs du halo
! qui ont ete ajoutees (NOBTOT a ete augmente).

      IF (LMESSP.AND.NPROC.GT.1) THEN
        IF (ALLOCATED(MOBPNT)) DEALLOCATE(MOBPNT)
        ALLOCATE (MOBPNT(NOBTOT))
      ENDIF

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
        IF (LMESSP) THEN
! numero d'ordre dans ROBSAR de l'obs JO
          ISTD = INT(ROBSAR(IADO+NCMSTD))
          INUMOB(JO) = IBITS(ISTD,9,18)
        ENDIF
        MNBOTL(IOTP) = MNBOTL(IOTP) + 1

!  Selection du message
!  --------------------
        ISELECT = 0
        IF (ROBSAR(IADO+NCMTLA).NE.RMDI.AND.
     &      ROBSAR(IADO+NCMTLO).NE.RMDI)  THEN

         IF((IOTP.EQ.NSYNOP.AND.LADSY).OR.(IOTP.EQ.NAIREP.AND.LADAI).OR.
     &      (IOTP.EQ.NSATOB.AND.LADSB).OR.(IOTP.EQ.NDRIBU.AND.LADDR).OR.
     &      (IOTP.EQ.NTEMP .AND.LADTP).OR.(IOTP.EQ.NPILOT.AND.LADPL).OR.
     &      (IOTP.EQ.NSATEM.AND.LADST).OR.(IOTP.EQ.NPAOB .AND.LADPB).OR.
     &      (IOTP.EQ.NSCATT.AND.LADSC).OR.(IOTP.EQ.NRARAD.AND.LADRA))
     &    CALL CAILLO(IOTP,ICDT,ZLAT,ZLON,ISELECT)
        ENDIF

!  Initialisation des pointeurs
!  ----------------------------
        ILEPRI(JO) = ISELECT
        MOXPNT(JO) = MOBPNT(JO)

      ENDDO

!--------------------------------------------------------------------
!  - 2 -  Mise a jour de MOBPNT et de NOBTOT
!         ----------------------------------

!  Memorisation de la selection des obs dans le cas du distribue
!  -------------------------------------------------------------
      IF (LMESSP) THEN
        ALLOCATE(NSELOBS(NOBTOTG))
        IOFF = NSTAGLOBS(MYPROC,1)
        IOBSMP = NOBTOT - NOBSTOTHA(MYPROC)
        DO JO = 1 , NOBTOT
! Si l'obs JO est dans le halo, on ne s'y interesse pas
          IF (INUMOB(JO).GT.IOBSMP) CYCLE
          NSELOBS(IOFF+INUMOB(JO)) = ILEPRI(JO)
        ENDDO
        IF (NPROC.GT.1) THEN
! Echange de donnees pour mettre a jour NSELOBS (obs des autres proc)
          CALL CAEXSO
! Calcul nb d'obs selectionnees dans le halo
          DO JO = 1 , NOBTOT
            IF (INUMOB(JO).GT.IOBSMP.AND.ILEPRI(JO).EQ.1) THEN
              NOBSTOTHA2=NOBSTOTHA2+1
            ENDIF
          ENDDO
        ENDIF
      ENDIF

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
