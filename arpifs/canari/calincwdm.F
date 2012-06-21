      SUBROUTINE CALINCWDM
!****--------------------------------------------------------------------------
!****   CALINCWDM : LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****   ---------   
!****     Auteur :      D. GIARD 09/96
!****--------------------------------------------------------------------------

!  BUT : LECTURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE :  CHIEN et routines d'utilisation des fichiers LFI
!  ---------------------    SC2RDG  SC2WRG  DISGRID

!  MODIFICATIONS :
!  -------------
!     E. BAZILE   01/97  Lecture du biais moyen de temperature et d'humidite
!     F.Taillefer 02/98  Utilisation GPPBUF pour stocker les champs lus
!     F.Taillefer 02/98  Codage cas LMESSP=.T.
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NFLEVG   ,NSMAX    ,NPROMA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LRPOLE   ,LELAM    ,
     &            LIOGPP
      USE YOMSC2   , ONLY : NLATPBF
      USE YOMDPHY  , ONLY : NGP      ,NVCAN
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,NGPTOT   ,NGPTOTG
      USE YOMOP    , ONLY : CNMCA
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU
      USE YOMMP    , ONLY : MYPROC
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : CCANRI   ,NFLDPTP
      USE QACVEG   , ONLY : NLISSEW
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      INTEGER IDATEF(11)
      CHARACTER CLNOMF*16,CLMESS(3)*40
      REAL ZREAL(NDLON*(NDGLG+2),5),ZFIELD(NGPTOT,5),ZFIELDBUF(NGPTOTG)
      REAL,ALLOCATABLE :: ZGPP(:,:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!**----------------------------------------------------------------------------
!**   0.    Test sur le processeur de lecture.
!**         ---------------------------------

!            nombre de champs pour ISBA
      IFLD=5
!            position dans le buffer GPPBUF parmi les champs speciaux CANARI
      ISBA=NVCAN-IFLD+1
!            adresse dans GPPBUF
      IBUF=MCANRI0+ISBA-1

      IF (MYPROC.EQ.1) THEN

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

        IREP = 0
        IARP = 3
        ILEN = 0
        IPOS = 0
        IUNIT= 64 
        ZREAL(:,:)=0.

        LLFILE=.FALSE.
        LLPOLE=.FALSE.

        CLNOMF='ICMSH'//CNMEXP(1:4)//'LISSE  '
        CLMESS(1)=' CHAMP 1 MANQUANT - PAS DE LISSAGE'
        CLMESS(2)=' CHAMP 2 MANQUANT - PAS DE LISSAGE'
        CLMESS(3)=' CHAMP 3 MANQUANT - PAS DE LISSAGE'

!**----------------------------------------------------------------------------
!**   2.    Ouverture du fichier.
!**         --------------------

!*    2.1.  Ouverture du fichier 

        WRITE(NULOUT,*) 
     &        ' LISSAGE DES INCREMENTS DE CONTENU EN EAU DU SOL'
        INQUIRE(FILE=CLNOMF,EXIST=LLFILE)
        IF ( .NOT. LLFILE ) THEN
          WRITE(NULOUT,*) ' FICHIER INCREMENTS ABSENT - PAS DE LISSAGE'
          RETURN
        ENDIF
        WRITE(NULOUT,*) ' OUVERTURE DU FICHIER D INCREMENTS'
 
!   dans le cas Aladin on lit le fichier avec CNMCA='CADRE ISBA'
 
        IF (LELAM) THEN
          CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,
     &                1,IARP,IARI,'CADRE ISBA      ')
        ELSE
          CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,
     &                1,IARP,IARI,CNMCA)
        ENDIF

!*    2.2.  Test de la geometrie 

        IF ( .NOT.LELAM )  THEN
          CALL CHIEN(CNMCA,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,
     &               NDLON,NLOENG,NMENG,ZGAUSS,NHTYP,NFLEVG,VP00,VALH,
     &               VBH,LRPOLE,NQUAD,-1,NDGSAG,NDGENG,1.E-7,LLPOLE,
     &               NULOUT)
        ELSE
          CALL CCHIEN('CADRE ISBA      ',IUNIT,-1)
          LLPOLE= .FALSE.
        ENDIF

        IF ( LLPOLE ) THEN
          WRITE(NULOUT,*) ' POINTS AUX POLES PRESENTS DANS LE FICHIER '
          INDEX1=NLOENG(1)
        ELSE
          WRITE(NULOUT,*) ' POINTS AUX POLES ABSENTS DANS LE FICHIER !'
          INDEX1=0
        ENDIF

!*    2.3.  Test date

        CALL FADIES(IREP,IUNIT,IDATEF)
        IDATF = IDATEF(1)*10000 + IDATEF(2)*100 + IDATEF(3)
        IRESF = IDATEF(4)*100 + IDATEF(5)
        WRITE(NULOUT,*) '  DATE INCREMENTS : ',IDATF
        WRITE(NULOUT,*) '  DATE ANALYSE    : ',NDATGU
        WRITE(NULOUT,*) '  RESEAU INCREMENTS : ',IRESF
        WRITE(NULOUT,*) '  RESEAU ANALYSE    : ',NRESGU
        IF ( IDATF.NE.NDATGU .OR. IRESF.NE.NRESGU ) THEN
          WRITE(NULOUT,*) ' DATE DES INCREMENTS ERRONEE: PAS DE LISSAGE'
          RETURN  
        ENDIF 

!**----------------------------------------------------------------------------
!**   3.    Lecture des increments.
!**         ----------------------

        WRITE(NULOUT,*) 
     &        ' LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL'

        NLISSEW=0

        DO J = 1 , 3
          ILEC=ISBA-1+J
          CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
          IF ( ILEN.GT.0 ) THEN
            NLISSEW= NLISSEW + 1
            CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                  ZREAL(1,J),.FALSE.)
          ELSE
            IFLD=MAX(1,J-1)
            WRITE(NULOUT,*) CLMESS(J)
            GOTO 500
          ENDIF
        ENDDO

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen de temperature.
!**         -------------------------------------------

        WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE T2M'

        ILEC=ILEC+1
        IND=J+1
        CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                ZREAL(1,IND),.FALSE.)
        ELSE
          IFLD=IND-1
          WRITE(NULOUT,*) 'PAS INCREMENT DE TEMPERATURE'
          GOTO 500
        ENDIF

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen d'humidite.
!**         ---------------------------------------

        WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE Hu2M'

        ILEC=ILEC+1
        IND=J+1
        CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                ZREAL(1,IND),.FALSE.)
        ELSE
          IFLD=IND-1
          WRITE(NULOUT,*) 'PAS INCREMENT D HUMIDITE'
          GOTO 500
        ENDIF

!**----------------------------------------------------------------------------
!**   5.    Fin lecture physique du fichier.
!**         -------------------------------

      ENDIF

 500  CALL FAIRME(IREP,IUNIT,'UNKNOWN')

!**----------------------------------------------------------------------------
!**   6.    Ecriture dans le buffer des champs point de grille.
!**         --------------------------------------------------

      DO JFLD = 1 , IFLD
        IF ( MYPROC.EQ.1 ) THEN
          INDEX=INDEX1
          IROF=1
          DO JGL = 1 , NDGLG
            DO JLON = 1 , NLOENG(JGL)
              ZFIELDBUF(IROF)=ZREAL(INDEX+JLON,JFLD)
              IROF=IROF+1
            ENDDO
            INDEX=INDEX+NLOENG(JGL)
          ENDDO
          CALL DISGRID(1,0,NGPTOTG,ZFIELDBUF)
          ZFIELD(1:NGPTOT,JFLD)=ZFIELDBUF(1:NGPTOT)
        ELSE
          CALL DISGRID(1,1,NGPTOT,ZFIELD(1,JFLD))
        ENDIF
      ENDDO

      ALLOCATE(ZGPP(NPROMA,NGP))
      DO JSTGLO = 1 , NGPTOT , NPROMA
        IPCT=NLATPBF(1)
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,
     &              NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-IST)*NGP,LIOGPP,
     &              IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
        DO JFLD = 1 , IFLD
          DO JL = IST , IEND
            ZGPP(JL,IBUF+JFLD-1)=ZFIELD(JSTGLO+JL-1,JFLD)
          ENDDO
        ENDDO
        CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,
     &              NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-IST)*NGP,LIOGPP,
     &              IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
      ENDDO
      DEALLOCATE(ZGPP)

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALINCWDM
