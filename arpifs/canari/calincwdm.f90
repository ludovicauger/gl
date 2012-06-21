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
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - LRPOLE removed from YOMCT0 and 'CALL CHIEN'.
!      - LLPOLE renamed into LLFICP.
!      - ZREAL can still contain or not polar values according to LLFICP
!        after reading the ARPEGE files, but these polar values are ignored
!        after.
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,
     &            NDGSA    ,NFLEVG   ,NSMAX    ,NPROMA
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : CNMEXP   ,NQUAD    ,LELAM    ,
     &            LIOGPP
      USE YOMSC2   , ONLY : NLATPBF
      USE YOMDPHY  , ONLY : NGP      ,NVCAN
      USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,VALH     ,VBH      ,
     &            NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            VP00     ,NGPTOT   ,NGPTOTG
      USE YOMDAG   , ONLY : NDATGU   ,NRESGU
      USE YOMMP    , ONLY : MYPROC
      USE YOMMPI   , ONLY : MINTET
      USE YOMTAG   , ONLY : MTAGGSUM
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMPHYDS , ONLY : CCANRI   ,NFLDPTP
      USE QACVEG   , ONLY : NLISSEW
      USE PTRGP0   , ONLY : MCANRI0

      IMPLICIT LOGICAL (L)

      INTEGER IDATEF(11)
      CHARACTER CLNOMF*16,CLMESS(3)*40
!     * Pour le moment on laisse la premiere dimension de ZREAL a NDLON*(NDGL+2)
!       par coherence avec le code de 'CALINCWSM', mais la dimension utile est:
!       - NLOEN(1)+NLOEN(NDGL)+NGPTOTG s'il y a des poles dans le fichier lu.
!       - NGPTOTG s'il n'y a pas de poles dans le fichier lu.
      REAL ZREAL(NDLON*(NDGLG+2),5)
      REAL ZFIELD(NGPTOT,5),ZFIELDBUF(NGPTOTG)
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

      IPROLEC=1
      ITAG=MTAGGSUM+128
      ITAG2=MTAGGSUM+129

      IF (MYPROC.EQ.IPROLEC) THEN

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
        LLFICP=.FALSE.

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
          ICOD=1
          CALL MPE_BROADCAST(ICOD,1,MINTET,IPROLEC,ITAG2,0,0,0,IERR)
          RETURN
        ENDIF
        WRITE(NULOUT,*) ' OUVERTURE DU FICHIER D INCREMENTS'
 
        CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,
     &              1,IARP,IARI,'CADRE ISBA      ')

!*    2.2.  Test de la geometrie 

        IF ( .NOT.LELAM )  THEN
          CALL CHIEN('CADRE ISBA      ',NSTTYP,RMUCEN,RLOCEN,RSTRET,
     &               NSMAX,NDGLG,NDLON,NLOENG,NMENG,ZGAUSS,NHTYP,NFLEVG,
     &               VP00,VALH,VBH,NQUAD,-1,NDGSAG,NDGENG,1.E-7,
     &               LLFICP,NULOUT)
        ELSE
          CALL CCHIEN('CADRE ISBA      ',IUNIT,-1)
          LLFICP= .FALSE.
        ENDIF

        IF ( LLFICP ) THEN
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
          CALL FAIRME(IREP,IUNIT,'UNKNOWN')
          ICOD=1
          CALL MPE_BROADCAST(ICOD,1,MINTET,IPROLEC,ITAG2,0,0,0,IERR)
          RETURN  
        ENDIF 

!**----------------------------------------------------------------------------
!**   3.    Lecture des increments.
!**         ----------------------

        WRITE(NULOUT,*) 
     &        ' LECTURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
        ICOD=0
        CALL MPE_BROADCAST(ICOD,1,MINTET,IPROLEC,ITAG2,0,0,0,IERR)

        DO J = 1 , 3
          ILEC=ISBA-1+J
          CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
          IF ( ILEN.GT.0 ) THEN
            NLISSEW=NLISSEW+1
            CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                  ZREAL(1,J),.FALSE.)
          ELSE
            WRITE(NULOUT,*) CLMESS(J)
          ENDIF
        ENDDO

! Envoi de NLISSEW aux autres processeurs
        CALL MPE_BROADCAST(NLISSEW,1,MINTET,IPROLEC,ITAG,0,0,0,IERR)

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen de temperature.
!**         -------------------------------------------

        WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE T2M'

        ILEC=ILEC+1
        CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                ZREAL(1,4),.FALSE.)
        ELSE
          WRITE(NULOUT,*) 'PAS INCREMENT DE TEMPERATURE'
        ENDIF

!**----------------------------------------------------------------------------
!**   4.    Lecture de l'increment moyen d'humidite.
!**         ---------------------------------------

        WRITE(NULOUT,*) ' LECTURE DE INCREMENT MOYEN DE Hu2M'

        ILEC=ILEC+1
        CALL LFINFO(IREP,IUNIT,CCANRI(ILEC),ILEN,IPOS)
        IF ( ILEN.GT.0 ) THEN
          CALL FACILE(IREP,IUNIT,CCANRI(ILEC)(1:4),0,CCANRI(ILEC)(5:),
     &                ZREAL(1,5),.FALSE.)
        ELSE
          WRITE(NULOUT,*) 'PAS INCREMENT D HUMIDITE'
        ENDIF

!**----------------------------------------------------------------------------
!**   5.    Fin lecture physique du fichier.
!**         -------------------------------

        CALL FAIRME(IREP,IUNIT,'UNKNOWN')

!**----------------------------------------------------------------------------
!**   6.    Reception de NLISSEW par les processeurs concernes.
!**         --------------------------------------------------

      ELSE
        CALL MPE_RECV(ICOD,1,MINTET,IPROLEC,ITAG2,0,0,0,IMSGLEN,
     &                ISENDR,ITAGR,IERR)
        IF (ICOD.EQ.0) THEN
          CALL MPE_RECV(NLISSEW,1,MINTET,1,ITAG,0,0,0,IMSGLEN,ISENDR,
     &                  ITAGR,IERR)
        ELSE
          WRITE(NULOUT,*)
     &          ' FICHIER INCREMENTS INCORRECT - PAS DE LISSAGE'
          RETURN
        ENDIF
      ENDIF

!**----------------------------------------------------------------------------
!**   7.    Ecriture dans le buffer des champs point de grille.
!**         --------------------------------------------------

      DO JFLD = 1 , IFLD
        IF ( MYPROC.EQ.IPROLEC ) THEN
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
      IPCT=NLATPBF(1)
      IST=1
      DO JSTGLO = 1 , NGPTOT , NPROMA
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,
     &              NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &              IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
        DO JFLD = 1 , IFLD
          DO JL = IST , IEND
            ZGPP(JL,IBUF+JFLD-1)=ZFIELD(JSTGLO+JL-1,JFLD)
          ENDDO
        ENDDO
        CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,GPPBUF,
     &              NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &              IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
      ENDDO
      DEALLOCATE(ZGPP)

!**----------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CALINCWDM
