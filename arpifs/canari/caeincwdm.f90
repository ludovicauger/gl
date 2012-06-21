      SUBROUTINE CAEINCWDM
!****--------------------------------------------------------------------------
!****  CAEINCWDM : ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****  --------- 
!****   Auteur :      D. GIARD    09/96
!****      Mod :      E. BAZILE   01/97 Ecriture du biais moyen de temperature
!****                                    et d'humidite
!****                 F.Taillefer 02/98 Utilisation GPPBUF
!****                 F.Taillefer 02/98 Codage cas LMESSP=.T.
!****--------------------------------------------------------------------------
!  BUT : ECRITURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE : routines d'utilisation des fichiers LFI
!  ---------------------   SC2RDG  DIWRGRID

!  ARGUMENT D'ENTREE :
!  -----------------
!  ARGUMENT DE SORTIE :
!  ------------------

!  MODIFICATIONS :
!  -------------
!    Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NDGSA    ,NPROMA
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSC2   , ONLY : NLATPBF
      USE YOMMP    , ONLY : MYPROC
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
!     * Remark: the actual useful dimension for ZREAL is NGPTOTG.
!       Dimension NDLON*(NDGLG+2) is kept for consistency with DIWRGRID.
      REAL ZREAL(NDLON*(NDGLG+2),5),ZFIELD(NGPTOT,5)
      REAL,ALLOCATABLE :: ZGPP(:,:)

#include "fcttim.h"

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

      IFLD=5
      ISBA=NVCAN-IFLD+1
      IBUF=MCANRI0+ISBA-1

      IPROLEC=1

      NLISSEW = MIN(NLISSEW+1,3)

      WRITE(NULOUT,*) '   '
      WRITE(NULOUT,*) 'ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
      WRITE(NULOUT,*) ' NOMBRE DE RESEAUX : ',NLISSEW

!**----------------------------------------------------------------------------
!**   2.    Recuperation des champs a ecrire.
!**         --------------------------------

      ALLOCATE(ZGPP(NPROMA,NGP))
      IPCT=NLATPBF(1)
      IST=1
      DO JSTGLO = 1 , NGPTOT , NPROMA
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,
     &              NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &              IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
        DO JFLD = 1 , IFLD
          DO JL = IST , IEND
            ZFIELD(JSTGLO+JL-1,JFLD)=ZGPP(JL,IBUF+JFLD-1)
          ENDDO
        ENDDO
      ENDDO
      DEALLOCATE(ZGPP)

      IF ( MYPROC.NE.IPROLEC ) THEN
        DO JFLD = 1 , IFLD
          CALL DIWRGRID(IPROLEC,JFLD,0,NGPTOT,ZFIELD(1,JFLD))
        ENDDO
      ELSE
        ZREAL(1:NGPTOT,:)=ZFIELD(1:NGPTOT,:)
      ENDIF
        
!**----------------------------------------------------------------------------
!**   2.    Ecriture dans le fichier par le processeur 1.
!**         --------------------------------------------

      IF ( MYPROC.EQ.IPROLEC ) THEN

!*    2.1.  initialisations

        IREP = 0
        IARP = 3
        IUNIT= 65 

        CLNOMF= 'ICMSH'//CNMEXP(1:4)//'LISSEF '
        CLMESS(1)= ' INCREMENTS A  00h ECRITS'
        CLMESS(2)= ' INCREMENTS A -06h ECRITS'
        CLMESS(3)= ' INCREMENTS A -12h ECRITS'

        IDIMG=NDLON*(NDGLG+2)

!*    2.2.  ouverture du fichier 

        CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,
     &              IARP,IARI,CNMCA)

!*    2.3.  ecriture de la date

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

!*    2.4.  attente champs globaux

        DO JFLD = 1 , IFLD
          CALL DIWRGRID(IPROLEC,JFLD,1,IDIMG,ZREAL(1,JFLD))
        ENDDO
        
!*    2.5.  boucle sur les reseaux

        DO J = 1 , NLISSEW
          ILEC=ISBA-1+J
          CALL FAIENC(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                ZREAL(1,J),.FALSE.)
          WRITE(NULOUT,*) CLMESS(J)
        ENDDO

!*    2.6.  increments de temperature utiles pour l'eau du sol

        IND=4
        ILEC=ISBA-1+IND
        CALL FAIENC(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &              ZREAL(1,IND),.FALSE.)
        WRITE(NULOUT,*) CCANRI(ILEC),' ECRIT DANS LE FICHIER'

!*    2.7.  increments d'humidite utiles pour l'eau du sol

        IND=5
        ILEC=ISBA-1+IND
        CALL FAIENC(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &              ZREAL(1,IND),.FALSE.)
        WRITE(NULOUT,*) CCANRI(ILEC),' ECRIT DANS LE FICHIER'

!*    2.8.  fin

        CALL FAIRME(IREP,IUNIT,'KEEP')

      ENDIF

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAEINCWDM
