      SUBROUTINE CAEINCW
!****--------------------------------------------------------------------------
!****  DK CAEINCW : ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****     ------   
!****  Auteur :       D. GIARD 09/96
!****     Mod :       E. BAZILE 01/97 Ecriture du biais moyen de temperature et
!****                                 d'humidite
!****--------------------------------------------------------------------------
!  BUT : ECRITURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE : routines d'utilisation des fichiers LFI
!  ---------------------

!  ARGUMENT D'ENTREE :
!  -----------------
!  ARGUMENT DE SORTIE:
!  ------------------

!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : CNMEXP   ,LRPOLE
      USE YOMGEM   , ONLY : NLOEN
      USE YOMOP    , ONLY : CNMCA
      USE QACVEG   , ONLY : CINCW    ,RINCW    ,RBIAT    ,RBIAH    ,
     &            NLISSEW

      IMPLICIT LOGICAL (L)


      INTEGER IDATEF(11)
      CHARACTER CLNOMF*16,CLSUFF*4,CLNOM*12,CLMESS(3)*40
      REAL ZREAL(NDLON*(NDGL+2))

#include "fcttim.h"

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------
!**
      IREP = 0
      IARP = 3
      ILEN = 0
      IPOS = 0
      IUNIT= 65 

      CLNOMF= 'ICMSH'//CNMEXP(1:4)//'LISSEF '
      CLSUFF= CINCW(1)(1:4)
      CLMESS(1)= ' INCREMENTS A  00h ECRITS'
      CLMESS(2)= ' INCREMENTS A -06h ECRITS'
      CLMESS(3)= ' INCREMENTS A -12h ECRITS'


      NLISSEW = MIN(NLISSEW+1,3)
      WRITE(NULOUT,*) 'ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      WRITE(NULOUT,*) ' NOMBRE DE RESEAUX : ',NLISSEW

!**----------------------------------------------------------------------------
!**   2.    Ouverture du fichier.
!**         --------------------
!**
!*    2.1.  Ouverture du fichier 

      CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',
     &           .TRUE.,.TRUE.,1,IARP,IARI,CNMCA)

!*    2.2.  Ecriture de la date

      IDATEF(1)= NCCAA(NINDAT)
      IDATEF(2)= NMM(NINDAT)
      IDATEF(3)= NDD(NINDAT)
      IDATEF(4)= NCTH(NSSSSS)
      IDATEF(5)= (NSSSSS-IDATEF(4)*3600)/60
      IDATEF(6)= 1
      DO JD = 7 , 11
        IDATEF(JD)= 0
      ENDDO
      CALL FANDAR(IREP,IUNIT,IDATEF)

!**----------------------------------------------------------------------------
!**   3.    Ecriture des increments.
!**         -----------------------
!**
!*    2.1.  Traitement des points aux poles

      LLPOLE= LRPOLE .AND. NDGSA.LE.0
      IF ( LLPOLE ) THEN
        WRITE(NULOUT,*) ' POINTS AUX POLES DEJA CALCULES'
        IDEB= 0
        IFIN= NDGL + 1
      ELSE
        WRITE(NULOUT,*) ' CALCUL DES POINTS AUX POLES'
        IDEB= 1
        IFIN= NDGL
      ENDIF

!*    2.2.  Boucle sur les reseaux

      DO J=1,NLISSEW

        Z1= 0.
        Z2= 0.
        IF ( LLPOLE ) THEN
          INDX=0
        ELSE
          INDX=NLOEN(1)
          DO JLON=1,NLOEN(1)
            Z1= Z1 + RINCW(JLON,1   ,J)/NLOEN(1)
            Z2= Z2 + RINCW(JLON,NDGL,J)/NLOEN(1)
          ENDDO
        ENDIF

        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZREAL(INDX+JLON)= RINCW(JLON,JGL,J)
          ENDDO
          INDX= INDX + NLOEN(JGL)
        ENDDO

        IF ( .NOT.LLPOLE ) THEN
          DO JLON=1,NLOEN(1)
            ZREAL(     JLON)= Z1
            ZREAL(INDX+JLON)= Z2           
          ENDDO
        ENDIF

        CALL FAIENC(IREP,IUNIT,CLSUFF,0,CINCW(J)(5:16),ZREAL,.FALSE.)
        WRITE(NULOUT,*) CLMESS(J)
      ENDDO

!     Ecriture des increments de temperature utiles pour l'eau du sol

      Z1= 0.
      Z2= 0.
      IF ( LLPOLE ) THEN
        INDX=0
      ELSE
        INDX=NLOEN(1)
        DO JLON=1,NLOEN(1)
          Z1= Z1 + RBIAT(JLON,1)/NLOEN(1)
          Z2= Z2 + RBIAT(JLON,NDGL)/NLOEN(1)
        ENDDO
      ENDIF

      DO JGL=IDEB,IFIN
        DO JLON=1,NLOEN(JGL)
          ZREAL(INDX+JLON)= RBIAT(JLON,JGL)
        ENDDO
        INDX= INDX + NLOEN(JGL)
      ENDDO

      IF ( .NOT.LLPOLE ) THEN
        DO JLON=1,NLOEN(1)
          ZREAL(     JLON)= Z1
          ZREAL(INDX+JLON)= Z2
        ENDDO
      ENDIF

      CLSUFF='SURF'
      CLNOM='INC.TEMPERAT'
      CALL FAIENC(IREP,IUNIT,CLSUFF,0,CLNOM,ZREAL,.FALSE.)
      WRITE(NULOUT,*) 'SURFINC.TEMPERAT ECRIT DANS LE FICHIER'

!     Ecriture des increments d'humidite utiles pour l'eau du sol

      Z1= 0.
      Z2= 0.
      IF ( LLPOLE ) THEN
        INDX=0
      ELSE
        INDX=NLOEN(1)
        DO JLON=1,NLOEN(1)
          Z1= Z1 + RBIAH(JLON,1)/NLOEN(1)
          Z2= Z2 + RBIAH(JLON,NDGL)/NLOEN(1)
        ENDDO
      ENDIF

      DO JGL=IDEB,IFIN
        DO JLON=1,NLOEN(JGL)
          ZREAL(INDX+JLON)= RBIAH(JLON,JGL)
        ENDDO
        INDX= INDX + NLOEN(JGL)
      ENDDO

      IF ( .NOT.LLPOLE ) THEN
        DO JLON=1,NLOEN(1)
          ZREAL(     JLON)= Z1
          ZREAL(INDX+JLON)= Z2
        ENDDO
      ENDIF

      CLSUFF='SURF'
      CLNOM='INC.HUMIDITE'
      CALL FAIENC(IREP,IUNIT,CLSUFF,0,CLNOM,ZREAL,.FALSE.)
      WRITE(NULOUT,*) 'SURFINC.HUMIDITE ECRIT DANS LE FICHIER'

!**----------------------------------------------------------------------------

      CALL FAIRME(IREP,IUNIT,'KEEP')

      RETURN
      END SUBROUTINE CAEINCW
