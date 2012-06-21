SUBROUTINE CANARI
!****-----------------------------------------------------------------------
!****  CANARI : Controle de l'analyse par interpolation optimale
!****           (called by CAN1).
!****-----------------------------------------------------------------------
!  But : Controle de l'analyse par interpolation optimale
!  ---
!  Arguments de sortie  : fichiers ARPEGE contenant :
!  -------------------      1 : les champs analyses par I.O.
!                           2 : historique analyse (stat)
!  Algorithme :
!  ----------
!    - mise a jour si necessaire de l'ebauche (incremental)
!    - initialisation des statistiques liees a l'ebauche
!    - initialisation parametres relatifs aux observations
!    - calcul des residus observes ou initialises
!    - controle de la qualite des observations
!    - analyse Ps, UVT, Hu, T2m, H2m, V1m, PR, CS, SST, CD
!    - mise a jour des constantes de surface (pour ISBA)
!    - ecriture des champs analyses
!    - visualisation  des tableaux  d'observations et statistiques
!      sur l'utilisation des observations
!    - alimentation fichier historique analyse
!    - calcul des residus analyses
!---------------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO  , ONLY : JPNOTP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCMA   , ONLY : LECFIO
USE YOMDB    , ONLY : MDBOMN   ,MDBOMF
USE YOMCT0   , ONLY : NTASKS   ,LELAM    ,LCASIG   ,LMESSP   ,NPROC
USE YOMLUN   , ONLY : NULOUT   ,NULASE   ,NULASS   ,NULERR
USE YOMMP    , ONLY : MYPROC   ,NSTRIN   ,NSTROUT
USE QAPABL   , ONLY : JP3KSE
USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE QACTEX   , ONLY : LAEINC   ,LAEOBS   ,LAEOMF   ,&
                     &LAEOMN   ,LAECHK   ,LAEPDS   ,LAEUVT   ,LAEHUM   ,&
                     &LAET2M   ,LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST   ,&
                     &LAEICS   ,LAECDS   ,LAESTA   ,LAEWIO   ,LAERFO   ,&
                     &NAEINC
USE QAIMPO   , ONLY : LAVISO   ,LAVOLO   ,LAVORO   ,LAVOCQ   ,          &
                     &LAVOAN   ,NBSYVO   ,NBAIVO   ,NBSBVO   ,NBDRVO   ,&
                     &NBTPVO   ,NBPLVO   ,NBSTVO   ,NINDVO
USE QALBAR   , ONLY : LRESCPL  ,NRESECR
USE QACVEG   , ONLY : LISSEW


IMPLICIT NONE

!     EXTERNAL REAL FUNCTIONS
REAL_B, EXTERNAL :: second

REAL_B ::      ZXCPU
CHARACTER CLDAT*8, CLTIM*10, CLCONF*9

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMOMF, ICOM, IDLON, IREP, IREPN, IREPO

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLANA


!  CLCONF(x) :  x = 1 ecriture d'une trajectoire
!               x = 2 transformee de Legendre inverse
!               x = 3 transformee de Fourier inverse
!               x = 5 calculs en point de grille
!               x = 7 transformee de Fourier directe
!               x = 8 transformee de Legendre directe

!---------------------------------------------------------------------------
!  - 1 -  Mise a jour de l'ebauche si mode incremental
!         --------------------------------------------

IF ( LAEINC ) THEN

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  ZXCPU = second()
  WRITE(NULERR,'(A2,A1,A2,A1,A2,A27)') CLTIM(1:2),':',CLTIM(3:4), &
       &':',CLTIM(5:6),'         Debut maj ebauche '

  CALL RDFPINC

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A17)') CLTIM(1:2),':', &
       &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,' Fin maj ebauche '

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 2 -  Initialisation des statistiques liees a l'ebauche
!         -------------------------------------------------

CALL DATE_AND_TIME (CLDAT,CLTIM)
ZXCPU = second()
WRITE(NULERR,'(A2,A1,A2,A1,A2,A29)') CLTIM(1:2),':',CLTIM(3:4), &
     &':',CLTIM(5:6),'         Debut stat. ebauche '

IREPO=0
IREPN=0
CALL CALIFE(IREPO,IREPN)

CALL DATE_AND_TIME (CLDAT,CLTIM)
WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A19)') CLTIM(1:2),':', &
     &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,' Fin stat. ebauche '

CALL FLUSH(NULOUT)

!---------------------------------------------------------------------------
!  - 3 -  Initialisations supplementaires sur les observations
!         ----------------------------------------------------

CALL DATE_AND_TIME (CLDAT,CLTIM)
ZXCPU = second()
WRITE(NULERR,'(A2,A1,A2,A1,A2,A33)') CLTIM(1:2),':',CLTIM(3:4), &
     &':',CLTIM(5:6),'         Initialisations sur obs.'

CALL CASINO
CALL CAMELO

CALL DATE_AND_TIME (CLDAT,CLTIM)
WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A29)') CLTIM(1:2),':', &
     &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU, &
     &' Fin initialisation sur obs. '

IF ( LAVOLO ) THEN
  CALL CAVISO ( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , &
              & NBPLVO , NBSTVO , NINDVO )
ENDIF

CALL FLUSH(NULOUT)

!---------------------------------------------------------------------------
!  - 4 -  Initialisations necessaires aux differentes analyses
!         ----------------------------------------------------

!  - 4.1 -  Initialisation des tableaux de calculs des statistiques imprimees

CALL CA0DGU

!  - 4.2 -  Lecture increments pour lissage champs de surface

IF ( LAEICS ) THEN
  CALL CAVEGI
  CALL UPDTIM (0,_ZERO_,_ZERO_,.FALSE.)
  IF ( LISSEW ) THEN
    IF ( LMESSP ) THEN
      CALL CALINCWDM
    ELSE
      CALL CALINCWSM
    ENDIF
  ENDIF
ENDIF

!  - 4.3 -  Fabrication du champ de rappel climatologique de SST

CALL CACLSST

!---------------------------------------------------------------------------
!  - 5 -  Premier calcul des residus (avec toutes les interpolations)
!         -----------------------------------------------------------

IF ( LAEOMF ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  ZXCPU = second()
  WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4), &
       &':',CLTIM(5:6),'         1er calcul des residus '

  NRESECR = 1
  IF ( NAEINC == 2 ) NRESECR = 2

  LRESCPL = .TRUE.
  LCASIG  = .TRUE.

  CALL CADAVR

  IF ( NAEINC == 1 ) CALL CAIFC1

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A24)') CLTIM(1:2),':', &
       &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,' Fin 1er calcul residus '

  IF ( LAVORO ) THEN
    CALL CAVISO ( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , &
                & NBPLVO , NBSTVO , NINDVO )
  ENDIF

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 6 -  Allocation tableaux de travail pour checking et analyse.
!         -------------------------------------------------------

LLANA = LAEPDS .OR. LAEUVT .OR. LAEHUM .OR. LAET2M .OR. &
      & LAEH2M .OR. LAEV1M .OR. LAESNM .OR. LAESST .OR. &
      & LAEICS .OR. LAECDS
IF ( LLANA ) THEN
  IDLON = NPROMA
ELSE
  IDLON = 1
ENDIF

IF ( LAECHK .OR. LLANA ) THEN
  WRITE (NULOUT,*) '  '
  ALLOCATE(NINSELG(JPNOTP,IDLON,NTASKS))
  WRITE(NULOUT,9990) 'NINSELG   ', SIZE(NINSELG), SHAPE(NINSELG)
  ALLOCATE(NIASELG(JP3KSE,IDLON,NTASKS))
  WRITE(NULOUT,9990) 'NIASELG   ', SIZE(NIASELG), SHAPE(NIASELG)
  ALLOCATE(RZDSELG(JP3KSE,IDLON,NTASKS))
  WRITE(NULOUT,9990) 'RZDSELG   ', SIZE(RZDSELG), SHAPE(RZDSELG)
ENDIF

!---------------------------------------------------------------------------
!  - 7 -  Controle de la qualite des observations
!         ---------------------------------------

!  - 7.1 -  Controle de coherence spatiale

IF ( LAECHK ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  ZXCPU = second()
  WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4), &
       &':',CLTIM(5:6),'         Debut controle qualite '

  WRITE (NULOUT,702)
  CALL CAVODK
  WRITE (NULOUT,703)

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A22)') CLTIM(1:2),':', &
       &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,&
       &' Fin controle qualite '

ELSE
  WRITE (NULOUT,701)
ENDIF

!  - 7.2 -  Synthese des codes qualite

CALL CANTIK

!  - 7.3 -  Impressions

IF ( LAVOCQ ) THEN
  CALL CAVISO ( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , &
              & NBPLVO , NBSTVO , NINDVO )
ENDIF

CALL FLUSH(NULOUT)

701 FORMAT(/,/,3X,'**********************************',/, &
          &    3X,'*   pas de controle de qualite   *',/, &
          &    3X,'**********************************')

702 FORMAT(/,/,3X,'************************************',/, &
          &    3X,'*   debut du controle de qualite   *',/, &
          &    3X,'************************************',/)

703 FORMAT(/,3X,'**********************************',/, &
          &  3X,'*   fin du controle de qualite   *',/, &
          &  3X,'**********************************')

!---------------------------------------------------------------------------
!  - 8 -  Analyses
!         --------

IF ( LLANA ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  ZXCPU = second()
  WRITE(NULERR,'(A2,A1,A2,A1,A2,A24)') CLTIM(1:2),':',CLTIM(3:4), &
       &':',CLTIM(5:6),'         Debut analyses '

  WRITE (NULOUT,801)
  ALLOCATE(RCATSL(NPROMA,NFLEVG,NTASKS))
  WRITE(NULOUT,9990) 'RCATSL    ', SIZE(RCATSL ), SHAPE(RCATSL )
  ALLOCATE(RCARES(NPROMA,NFLEVG,NTASKS))
  WRITE(NULOUT,9990) 'RCARES    ', SIZE(RCARES ), SHAPE(RCARES )
  ALLOCATE(RCASIG(NPROMA,NFLEVG,NTASKS))
  WRITE(NULOUT,9990) 'RCASIG    ', SIZE(RCASIG ), SHAPE(RCASIG )
  WRITE(NULOUT,*) '   '

  IF (.NOT.LELAM) THEN
    CALL STEPO('0M1001AA0')
  ELSE
    CALL STEPO('0M2001AA0')
  ENDIF

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A18)') CLTIM(1:2),':', &
       &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,' Fin analyses !!! '

  WRITE(NULOUT,*) '     '
  CALL CAIDGU

  IF ( LAVOAN ) THEN
    CALL CAVISO ( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , &
                & NBPLVO , NBSTVO , NINDVO )
  ENDIF

  CALL FLUSH(NULOUT)

  WRITE (NULOUT,802)
  DEALLOCATE(RCATSL)
  DEALLOCATE(RCARES)
  DEALLOCATE(RCASIG)
ENDIF

IF (ALLOCATED(NINSELG)) DEALLOCATE(NINSELG)
IF (ALLOCATED(NIASELG)) DEALLOCATE(NIASELG)
IF (ALLOCATED(RZDSELG)) DEALLOCATE(RZDSELG)

801 FORMAT(/,3X,'**********************',/, &
          &  3X,'*   debut analyses   *',/, &
          &  3X,'**********************',/)

802 FORMAT(3X,'********************',/, &
          &3X,'*   fin analyses   *',/, &
          &3X,'********************',/)

!---------------------------------------------------------------------------
!  - 9 -  Ecriture du fichier analyse
!         ---------------------------

IF ( LAEWIO ) THEN
  CALL CARCLI
  CLCONF(1:9) = 'A00000000'
  CALL STEPO(CLCONF)
ELSE
  CALL SPNORM(0)
ENDIF

!---------------------------------------------------------------------------
!  - 10 -  Statistiques sur l'utilisation des observations
!          et gestion des ecart-types d'erreur d'analyse
!          -----------------------------------------------

IF ( LLANA ) THEN
  CALL CAVIAR(4)
  CALL CAAPAR
  CALL FLUSH(NULOUT)
ENDIF

ICOM=0
IF ( LAESTA ) THEN
  IF (IREPN /= 1) CALL CAOHIS(.TRUE.,IREPN)
  ICOM=ICOM+1
  WRITE(NULOUT,'(//,''REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
  IF (LMESSP) THEN
    CALL CALICEDM
  ELSE
    CALL CALICESM
  ENDIF
  IF (MYPROC <= NSTROUT) CALL FAIRME(IREP,NULASS,'KEEP')
ENDIF

!---------------------------------------------------------------------------
!  - 11 -  Gestion des increments de lissage des champs de surface
!          -------------------------------------------------------

IF ( LAEICS .AND. LISSEW ) THEN
  IF (LMESSP) THEN
    CALL CAEINCWDM
  ELSE
    CALL CAEINCWSM
  ENDIF
ENDIF

!---------------------------------------------------------------------------
!  - 12 -  Second calcul des residus 
!          -------------------------

IF ( LAEOMN ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  ZXCPU = second()
  WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4), &
       &':',CLTIM(5:6),'         Debut residus analyses '

  NRESECR = 2
  LRESCPL = .NOT.LAEOMF
  LCASIG  = .NOT.LAEOMF
  CALL CADAVR

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  WRITE(NULERR,'(A2,A1,A2,A1,A2,F8.2,A22)') CLTIM(1:2),':', &
       &CLTIM(3:4),':',CLTIM(5:6),second()-ZXCPU,' Fin residus analyses '

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 13 -  Visualisation des obs. en fin d'analyse
!          ---------------------------------------

IF ( LAVISO ) THEN
  CALL CAVISO ( NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , &
              & NBPLVO , NBSTVO , NINDVO )
  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE CANARI
