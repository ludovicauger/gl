      SUBROUTINE CAEINCWSM
!****--------------------------------------------------------------------------
!****  CAEINCWSM : ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****  --------- 
!****   Auteur :      D. GIARD    09/96
!****      Mod :      E. BAZILE   01/97 Ecriture du biais moyen de temperature
!****                                    et d'humidite
!****                 F.Taillefer 02/98 Utilisation GPPBUF
!****--------------------------------------------------------------------------
!  BUT : ECRITURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE : routines d'utilisation des fichiers LFI
!  ---------------------

!  ARGUMENT D'ENTREE :
!  -----------------
!  ARGUMENT DE SORTIE :
!  ------------------
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON
      USE YOMLUN   , ONLY : NULOUT
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMCT0   , ONLY : CNMEXP   ,LIOGPP
      USE YOMOP    , ONLY : CNMCA
      USE YOMDPHY  , ONLY : NGP      ,NVCAN
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : CCANRI   ,NFLDPTP
      USE QACVEG   , ONLY : NLISSEW
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      INTEGER IDATEF(11)
      CHARACTER CLNOMF*16,CLMESS(3)*40
      REAL ZREAL(NDLON*(NDGL+2),5)

#include "fcttim.h"

      INTERFACE
#include "extgpf.h"
      END INTERFACE

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

      IREP = 0
      IARP = 3
      IUNIT= 65 

      CLNOMF= 'ICMSH'//CNMEXP(1:4)//'LISSEF '
      CLMESS(1)= ' INCREMENTS A  00h ECRITS'
      CLMESS(2)= ' INCREMENTS A -06h ECRITS'
      CLMESS(3)= ' INCREMENTS A -12h ECRITS'

      IFLD=5
      ISBA=NVCAN-IFLD+1
      IBUF=MCANRI0+ISBA-1

      NLISSEW = MIN(NLISSEW+1,3)

      WRITE(NULOUT,*) '   '
      WRITE(NULOUT,*) 'ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      WRITE(NULOUT,*) ' NOMBRE DE RESEAUX : ',NLISSEW

!**----------------------------------------------------------------------------
!**   2.    Ouverture du fichier.
!**         --------------------

!*    2.1.  ouverture du fichier 

      CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',
     &            .TRUE.,.TRUE.,1,IARP,IARI,CNMCA)

!*    2.2.  ecriture de la date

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

!*    3.1.  extraction des champs necessaires du buffer general

      CALL EXTGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,
     &            GPPBUF,NLENGPPB,NSTAGPPB,NFLDPTP,IBUF,
     &            NPCKFGP,NEXPBGP,ZREAL)

!*    3.2.  boucle sur les reseaux

      DO J = 1 , NLISSEW
        ILEC=ISBA-1+J
        CALL FAIENC(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &              ZREAL(1,J),.FALSE.)
        WRITE(NULOUT,*) CLMESS(J)
      ENDDO

!*    3.3.  increments de temperature utiles pour l'eau du sol

      IND=4
      ILEC=ISBA-1+IND
      CALL FAIENC(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &            ZREAL(1,IND),.FALSE.)
      WRITE(NULOUT,*) CCANRI(ILEC),' ECRIT DANS LE FICHIER'

!*    3.4.  increments d'humidite utiles pour l'eau du sol

      IND=5
      ILEC=ISBA-1+IND
      CALL FAIENC(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &            ZREAL(1,IND),.FALSE.)
      WRITE(NULOUT,*) CCANRI(ILEC),' ECRIT DANS LE FICHIER'

!**----------------------------------------------------------------------------
      CALL FAIRME(IREP,IUNIT,'KEEP')

      RETURN
      END SUBROUTINE CAEINCWSM
