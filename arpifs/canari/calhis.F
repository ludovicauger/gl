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
!  -----------------------    EXTGPF  INCGPF

!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite :  LDACT : option de traitement choisi

!  ARGUMENT DE SORTIE : aucun
!  ------------------
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NDGENL
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NSTAGP
      USE YOMLUN   , ONLY : NULOUT   ,NULASE   ,NULASS
      USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,NPTRFLOFF,
     &            MYSETB
      USE YOMCT0   , ONLY : LMESSP   ,LIOGPP
      USE YOMDPHY  , ONLY : NGP
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : CCANRI   ,NFLDPTP
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      REAL ZH2HIS(NDLON*(NDGLG+2)), ZH2HISL(NGPTOT), ZFIELDBUF(NGPTOTG)
      REAL ZRH2HIS(NDLON,NDGLG)

      INTERFACE
#include "extgpf.h"
      END INTERFACE 

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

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

        IF ( MYPROC.EQ.1 .OR. .NOT.LMESSP )
     &      CALL FACILE(IREP,NULASE,CCANRI(IHIS)(1:4),INIV,
     &                  CCANRI(IHIS)(5:),ZH2HIS,.FALSE.)

        IF ( LMESSP ) THEN

          IF ( MYPROC.EQ.1 ) THEN
            INDEX=0
            IROF=1
            DO JGL = 1 , NDGLG
              DO JLON = 1 , NLOENG(JGL)
                ZFIELDBUF(IROF)=ZH2HIS(INDEX+JLON)
                IROF=IROF+1
              ENDDO
              INDEX=INDEX+NLOENG(JGL)
            ENDDO
            CALL DISGRID(1,0,NGPTOTG,ZFIELDBUF)
            IROF=1
            DO JGL = 1 , NDGENL
              DO JLON = NSTA(NPTRFLOFF+JGL,MYSETB) ,
     &                  NSTA(NPTRFLOFF+JGL,MYSETB)
     &                    + NONL(NPTRFLOFF+JGL,MYSETB)-1
                ZRH2HIS(JLON,JGL)=ZFIELDBUF(IROF)
                IROF=IROF+1
              ENDDO
            ENDDO
          ELSE
            CALL DISGRID(1,1,NGPTOT,ZH2HISL)
            IROF=1
            DO JGL = 1 , NDGENL
              DO JLON = NSTA(NPTRFLOFF+JGL,MYSETB) ,
     &                  NSTA(NPTRFLOFF+JGL,MYSETB)
     &                    + NONL(NPTRFLOFF+JGL,MYSETB)-1
                ZRH2HIS(JLON,JGL)=ZH2HISL(IROF)
                IROF=IROF+1
              ENDDO
            ENDDO
          ENDIF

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

          IF ( MYPROC.NE.1 ) THEN
            DO JGL = 1 , NDGENL
              IROF=NSTAGP(JGL)
              DO JLON = NSTA(NPTRFLOFF+JGL,MYSETB) ,
     &                  NSTA(NPTRFLOFF+JGL,MYSETB)
     &                    + NONL(NPTRFLOFF+JGL,MYSETB)-1
                ZH2HISL(IROF)=ZRH2HIS(JLON,JGL)
                IROF=IROF+1
              ENDDO
            ENDDO
            CALL DIWRGRID(1,0,NGPTOT,ZH2HISL)
          ELSE
            CALL DIWRGRID(1,1,NGPTOTG,ZH2HIS)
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
