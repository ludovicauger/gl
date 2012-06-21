      SUBROUTINE CALHIS (LDACT)
!****--------------------------------------------------------------------------
!****   CALHIS : LECTURE/ECRITURE DU CHAMP D'INCREMENT D'HUMIDITE A 2 METRES
!****   ------   
!****   Auteur :       F. TAILLEFER  10/95
!****--------------------------------------------------------------------------
!  BUT : LECTURE OU ECRITURE DANS LE FICHIER HISTORIQUE DE L'ANALYSE CANARI
!  ---   DU CHAMP D'INCREMENT D'HUMIDITE A 2 METRES UTILISE POUR SIMULER
!        UN RAPPEL DIURNE SUR LE RESERVOIR DE SURFACE.
!        CE CHAMP EST STOCKE DANS LE BUFFER DES CHAMPS POINT DE GRILLE DU
!        MODELE.

!        ON LIT SI LDACT=.TRUE. ET ON ECRIT SI LDACT=.FALSE.

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMMES APPELES :  routines d'utilisation des fichiers LFI
!  -----------------------    EXTGPF INCGPF
!                             SC2RDG SC2WRG DISGRID DIWRGRID (version MP)

!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite :  LDACT : option de traitement choisi

!  ARGUMENT DE SORTIE : aucun
!  ------------------
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NPROMA   ,NDGSAL
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG
      USE YOMLUN   , ONLY : NULOUT   ,NULASE   ,NULASS
      USE YOMSC2   , ONLY : NLATPBF
      USE YOMMP    , ONLY : MYPROC
      USE YOMCT0   , ONLY : LMESSP   ,LIOGPP
      USE YOMDPHY  , ONLY : NGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : CCANRI   ,NFLDPTP
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      REAL ZH2HIS(NDLON*(NDGLG+2)), ZFIELD(NGPTOT), ZFIELDBUF(NGPTOTG)
      REAL,ALLOCATABLE :: ZGPP(:,:)

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE 

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

      IPROLEC=1
      IDIMG=NDLON*(NDGLG+2)
      IREP=0
      INIV=0
! position du champ d'Increments Hu2m dans le buffer
      IHIS=8
      IBUF=MCANRI0+IHIS-1
      IFLD=1

!**----------------------------------------------------------------------------
!**   2.    Alimentation du tableau d'increment.
!**         -----------------------------------

      IF ( LDACT ) THEN
! lecture champ historique et ecriture dans buffer

        IF ( MYPROC.EQ.IPROLEC .OR. .NOT.LMESSP )
     &      CALL FACILE(IREP,NULASE,CCANRI(IHIS)(1:4),INIV,
     &                  CCANRI(IHIS)(5:),ZH2HIS,.FALSE.)

        IF ( LMESSP ) THEN

          IF ( MYPROC.EQ.IPROLEC ) THEN
            INDEX=NLOENG(1)
            IROF=1
            DO JGL = 1 , NDGLG
              DO JLON = 1 , NLOENG(JGL)
                ZFIELDBUF(IROF)=ZH2HIS(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            CALL DISGRID(1,0,NGPTOTG,ZFIELDBUF)
            ZFIELD(1:NGPTOT)=ZFIELDBUF(1:NGPTOT)
          ELSE
            CALL DISGRID(1,1,NGPTOT,ZFIELD)
          ENDIF

          ALLOCATE(ZGPP(NPROMA,NGP))
          IPCT=NLATPBF(1)
          IST=1
          DO JSTGLO = 1 , NGPTOT , NPROMA
            IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,
     &                  NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &                  IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
            DO JL = IST , IEND
              ZGPP(JL,IBUF)=ZFIELD(JSTGLO+JL-1)
            ENDDO
            CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,
     &                  NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &                  IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
          ENDDO
          DEALLOCATE(ZGPP)

        ELSE

          CALL INCGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &                GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,
     &                IBUF,NPCKFGP,NEXPBGP,ZH2HIS)

        ENDIF

        WRITE(NULOUT,'(''   lecture increments Hu2m terminee'',/)')

!**----------------------------------------------------------------------------
!**   3.    Ecriture du champ d'increment.
!**         -----------------------------

      ELSE
! lecture dans le buffer puis ecriture dans le fichier

        IF ( LMESSP ) THEN

          ALLOCATE(ZGPP(NPROMA,NGP))
          IPCT=NLATPBF(1)
          IST=1
          DO JSTGLO = 1 , NGPTOT , NPROMA
            IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,
     &                  NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &                  IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
            DO JL = IST , IEND
              ZFIELD(JSTGLO+JL-1)=ZGPP(JL,IBUF)
            ENDDO
          ENDDO
          DEALLOCATE(ZGPP)

          IF ( MYPROC.NE.IPROLEC ) THEN
            CALL DIWRGRID(IPROLEC,1,0,NGPTOT,ZFIELD,.FALSE.)
          ELSE
            ZH2HIS(1:NGPTOT)=ZFIELD(:)
            CALL DIWRGRID(IPROLEC,1,1,IDIMG,ZH2HIS,.FALSE.)
            CALL FAIENC(IREP,NULASS,CCANRI(IHIS)(1:4),INIV,
     &                  CCANRI(IHIS)(5:),ZH2HIS,.FALSE.)
          ENDIF

        ELSE

          CALL EXTGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &                GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,IBUF,
     &                NPCKFGP,NEXPBGP,ZH2HIS)

          CALL FAIENC(IREP,NULASS,CCANRI(IHIS)(1:4),INIV,
     &                CCANRI(IHIS)(5:),ZH2HIS,.FALSE.)

        ENDIF

        WRITE(NULOUT,'(/,'' --> alimentation par increments Hu2m'')')

      ENDIF

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALHIS
