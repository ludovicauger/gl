SUBROUTINE CACLSST
!****--------------------------------------------------------------------------
!****   CACLSST : CONSTITUTION D'UN CHAMP DE RAPPEL CLIMATOLOGIQUE 
!****   -------    POUR LA TEMPERATURE DE SURFACE DE LA MER
!****
!****   Auteur :       F. TAILLEFER  07/99
!****--------------------------------------------------------------------------
!  BUT : LECTURE DANS LE FICHIER "ICMSHxxxxSST" D'UN CHAMP REFERENCE DE SST
!  ---   (L'ANALYSE NESDIS, RECUPEREE DANS LA BDAP ET INTERPOLEE SUR LA GRILLE
!         DU MODELE PAR UNE CONFIGURATION 931, EXECUTEE AU PREALABLE).
!        MISE A JOUR AVEC NOTRE CLIM SUR LA BANQUISE.
!        LE CHAMP AINSI ELABORE SERVIRA DE RAPPEL AU CHAMP DE SST ANALYSE ICI
!        DANS CANARI.
!        CE CHAMP EST STOCKE DANS LE BUFFER DES CHAMPS POINT DE GRILLE DU
!        MODELE.
!        SI LE SWITCH QUI COMMANDE L'ELABORATION DE CE CHAMP (NSSTLIS) N'EST
!        PAS ACTIVE, ON PREND LA CLIMATOLOGIE (CONF. 923) PARTOUT.

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMMES APPELES :  routines d'utilisation des fichiers LFI
!  -----------------------    EXTGPF INCGPF SC2RDG SC2WRG DISGRID
!                             FAITOU FADIES FACILE FAIRME
!                             CHIEN CCHIEN UPDCAL

!  ARGUMENT D'ENTREE :
!  -----------------

!  ARGUMENT DE SORTIE :
!  ------------------

!  MODIFICATIONS :
!  -------------
!    R. El Khatib : 99-12-28 remove poles rows for extgpf.
!****--------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NPROMA   ,NDGSAL   ,NSMAX    , &
                    & NFLEVG   ,NDGSAG   ,NDGENG
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NLOENG   ,NMENG    ,NSTAGP   , &
                    & VALH     ,VBH      ,NSTTYP   ,NHTYP    ,RMUCEN   , &
                    & RLOCEN   ,RSTRET   ,VP00
USE YOMLUN   , ONLY : NULOUT   ,NULCL1
USE YOMSC2   , ONLY : NLATPBF
USE YOMMP    , ONLY : MYPROC
USE YOMCT0   , ONLY : LMESSP   ,LIOGPP   ,CNMEXP   ,NQUAD    ,LELAM
USE YOMDPHY  , ONLY : NGP
USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,NEXPBGP
USE YOMPHYDS , ONLY : NFLDPTP
USE YOMRIP   , ONLY : NINDAT
USE YOMMPI   , ONLY : MINTET
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMSTA   , ONLY : RDTDZ1
USE YOMCST   , ONLY : RG
USE PTRGP0   , ONLY : MCANRI0
USE PTRGPD   , ONLY : MVXTSC   ,MVCLIX
USE QACTEX   , ONLY : NSSTLIS  ,RCLISST
USE QACLIM   , ONLY : LCLIM


IMPLICIT NONE

REAL_B :: ZHIS(NDLON*(NDGLG+2)), ZFIELD(NGPTOT), ZFIELDBUF(NGPTOTG), &
        & ZCLIM(NGPTOT), ZGAUSS(NDGSAG:NDGENG), ZGEO(NGPTOT)
REAL_B,ALLOCATABLE :: ZGPP(:,:)

INTEGER_M :: IDATEF(11), ILMO(12)
CHARACTER *12 CLNOMF
LOGICAL LLEX

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IDIMG, IEND, IFLD, IHIS, INIV, IPCT, INDEX, &
           & IPROLEC, IREP, IST, JL, JSTGLO, IADAT, IFDAT, IA1, IM1, IJ1, &
           & IA2, IM2, IJ2, ILDAT, ITAG, IERR, ICOD, JGL, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZSEUIL1, ZSEUIL2, ZSEUIL3


INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!**----------------------------------------------------------------------------
!**   1.    Recuperation du champ climatologique de SST.
!**         -------------------------------------------

WRITE(NULOUT,'(/,''entree subroutine CACLSST '')')

IF (RCLISST == _ZERO_ ) THEN
  WRITE(NULOUT,*) '   on ne veut pas faire de rappel climatologique '
  WRITE(NULOUT,*) '     --> inutile d''elaborer le champ ! '
  WRITE(NULOUT,*) '  '
  RETURN
ENDIF

IF (.NOT.LCLIM) THEN
  WRITE(NULOUT,*) '   la lecture des fichiers climatologiques a ete impossible'
  WRITE(NULOUT,*) '     --> aucun rappel ne sera applique !'
  WRITE(NULOUT,*) '  '
  RETURN
ENDIF

IFLD=1

IF ( LMESSP ) THEN

  ALLOCATE(ZGPP(NPROMA,NGP))
  IPCT=NLATPBF(1)
  IST=1
  DO JSTGLO = 1 , NGPTOT , NPROMA
    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,NLENGPPB,NSTAGPPB(IPCT),&
               &JSTGLO,LIOGPP,IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
    DO JL = IST , IEND
      ZCLIM(JSTGLO+JL-1)=ZGPP(JL,MVXTSC)
      ZGEO(JSTGLO+JL-1)=ZGPP(JL,MVCLIX)
    ENDDO
  ENDDO

ELSE

  IBUF=MVXTSC
  CALL EXTGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,NLENGPPB,&
             &NSTAGPPB,NFLDPTP,IBUF,NPCKFGP,NEXPBGP,ZCLIM)
  IBUF=MVCLIX
  CALL EXTGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF,NLENGPPB,&
             &NSTAGPPB,NFLDPTP,IBUF,NPCKFGP,NEXPBGP,ZHIS)
  DO JL = 1 , NGPTOT
    ZGEO(JL)=ZHIS(JL)
  ENDDO

ENDIF

!**----------------------------------------------------------------------------
!**   2.    Controle sur champ de rappel climatologique voulu.
!**         -------------------------------------------------

!**   2.1  on ne veut pas utiliser de SST NESDIS

IF (NSSTLIS == 0) THEN
  ZFIELD = ZCLIM
  ICOD=1
ELSE

!**   2.2  ouverture fichier SST et controles validite

  CLNOMF='ICMSH'//CNMEXP(1:4)//'SST'

  INQUIRE(FILE=CLNOMF,EXIST=LLEX)
  IF (.NOT.LLEX) THEN
    WRITE(NULOUT,*)'   fichier SST reference (NESDIS) absent'
    WRITE(NULOUT,*)'     application rappel climatologique partout !'
    ZFIELD = ZCLIM
    ICOD=1
  ELSE
    INDEX=10
    IPROLEC=1
    ITAG=MTAGGSUM+147
    IF (MYPROC == IPROLEC) THEN
      WRITE(NULOUT,*)'   controle fichier fourni '
      CALL FAITOU(IREP,NULCL1,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.FALSE.,0, &
                 &INDEX,IHIS,'CADRE SST')
      IF (.NOT.LELAM) THEN
        CALL CHIEN('CADRE SST',NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,NDGLG,NDLON, &
                  &NLOENG,NMENG,ZGAUSS,NHTYP,NFLEVG,VP00,VALH,VBH,NQUAD,-1, &
                  &NDGSAG,NDGENG,1.0E-7_JPRB,LLEX,NULOUT)
      ELSE
        CALL CCHIEN('CADRE SST',NULCL1,0)
        LLEX=.FALSE.
      ENDIF
      CALL FADIES(IREP,NULCL1,IDATEF)
      IFDAT=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
      IA1=NINT(FLOAT(NINDAT)/10000.)
      IM1=NINT(FLOAT(NINDAT-IA1*10000)/100.)
      IJ1=MOD(NINDAT,100)
      IADAT=IA1*10000+IM1*100+IJ1
      CALL UPDCAL(IA1,IM1,IJ1,-NSSTLIS,IJ2,IM2,IA2,ILMO,99)
      ILDAT=IA2*10000+IM2*100+IJ2
      WRITE(NULOUT,'(''   date ANALYSE: '',I8,''   date SST NESDIS: '', &
           &       I8)') IADAT,IFDAT
      IF ( IFDAT < ILDAT .OR. IFDAT > IADAT ) THEN
        WRITE(NULOUT,'(''  retard autorise: '',I2,'' jours donc '', &
             &         ''MAUVAISE DATE fichier'',/,''    --> application '', &
             &         ''rappel climatologique classique !'')') NSSTLIS
        ICOD=1
      ELSE
        WRITE(NULOUT,'(''  retard autorise: '',I2,'' jours donc OK '')') NSSTLIS
        ICOD=0
      ENDIF
      CALL MPE_BROADCAST(ICOD,1,MINTET,IPROLEC,ITAG,0,0,0,IERR)

!**   2.3  lecture champ SST de rappel

      IF (ICOD == 0) THEN
        CALL FACILE(IREP,NULCL1,'SURF',0,'SST.CLIM.',ZHIS,.FALSE.)

        INDEX=0
        DO JGL = 1 , NDGLG
          DO JLON = 1 , NLOENG(JGL)
            INDEX=INDEX+1
            ZFIELDBUF(INDEX)=ZHIS(INDEX)
          ENDDO
        ENDDO
        CALL DISGRID(1,0,NGPTOTG,ZFIELDBUF)
        ZFIELD(1:NGPTOT)=ZFIELDBUF(1:NGPTOT)
      ENDIF
      CALL FAIRME(IREP,NULCL1,'UNKNOWN')

    ELSE
      
      CALL MPE_BROADCAST(ICOD,1,MINTET,IPROLEC,ITAG,0,0,0,IERR)
      IF (ICOD == 1) THEN
        ZFIELD = ZCLIM
      ELSE
        CALL DISGRID(1,1,NGPTOT,ZFIELD)
      ENDIF

    ENDIF

  ENDIF             ! fin fichier present
ENDIF               ! fin NSSTLIS /= 0

!**----------------------------------------------------------------------------
!**   3.    Elaboration du champ de rappel definitif.
!**         ----------------------------------------

IF (ICOD == 0) THEN
  ZSEUIL1=271.4_JPRB          ! equivalent -1.75°C (limite glace nesdis interpole)
  ZSEUIL2=271.15_JPRB         ! equivalent -2°C    (transformation mer en banquise)
  ZSEUIL3=271.3_JPRB          ! equivalent -1.85°C (transformation mer en eau)
!    - la SST NESDIS ne contenant pas de valeur sur glace (limite a ZSEUIL1),
!      on met la climatologie a la place des "valeurs manquantes"
!    - on ne fait pas de distinction terre/mer car les valeurs sur terre ne
!      sont pas importantes (elles ne seront jamais utilisees !)
  DO JL = 1 , NGPTOT
    IF (ZFIELD(JL) < ZSEUIL1) THEN
      ZFIELD(JL)=MIN(ZCLIM(JL),ZSEUIL2)
    ELSE
      ZFIELD(JL)=MAX(ZSEUIL3,ZFIELD(JL)+RDTDZ1/RG*ZGEO(JL))
    ENDIF
  ENDDO
ENDIF

!**----------------------------------------------------------------------------
!**   4.    Ecriture du champ dans le buffer.
!**         --------------------------------

! position du champ de rappel SST dans le buffer
IHIS=8
IBUF=MCANRI0+IHIS-1

IF (LMESSP) THEN
  DO JSTGLO = 1 , NGPTOT , NPROMA
    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,NLENGPPB,NSTAGPPB(IPCT), &
               &JSTGLO,LIOGPP,IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
    DO JL = IST , IEND
      ZGPP(JL,IBUF)=ZFIELD(JSTGLO+JL-1)
    ENDDO
    CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSAL,GPPBUF,NLENGPPB,NSTAGPPB(IPCT), &
               &JSTGLO,LIOGPP,IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
  ENDDO
  DEALLOCATE(ZGPP)
ELSE
  CALL INCGPF(IFLD,NGP,NIOGPP,NIOBFGP,NBLIOGP,LIOGPP,GPPBUF, &
             &NLENGPPB,NSTAGPPB(NDGSAL),NFLDPTP,IBUF,NPCKFGP,NEXPBGP,ZFIELD)
ENDIF

WRITE(NULOUT,'(''   ecriture champ de rappel SST terminee'',/)')

!**----------------------------------------------------------------------------
RETURN
END SUBROUTINE CACLSST
