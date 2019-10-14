SUBROUTINE CANARI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDODB)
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
!    - analyse Ps, UVT, Hu, T2m, H2m, V1m, Snow, SST
!    - smoothing of SWI changing of Wp, but only if enter in CAVEGI
!    - mise a jour des champs de surface Ts, Tp, Ws, Wp et Snow
!    - mise a jour des constantes de surface (pour ISBA)
!    - visualisation  des tableaux  d'observations et statistiques
!      sur l'utilisation des observations
!    - ecriture des champs analyses
!    - alimentation fichier historique analyse
!    - calcul des residus analyses
!  MODIFICATIONS :
!  -------------
!        M.Hamrud      01-Jul-2006 Revised surface fields
!        F.Taillefer   10-Aug-2009 Blacklisting of the duplicated SHIPs
!        F.Taillefer   12-Nov-2009 Use LOBS to run without any obs file
!        K. Yessad        Jan 2010 Revised code for obs interpolator (first draft)
!        L. Berre         Mar 2011 Introduce optional call to inflation_pert
!        R. El Khatib  11-Aug-2011 More robust dimensionnings
!        G.Mozdzynski     Feb 2011 OOPS cleaning, use of derived type TGSGEOM
!        C. Soci          Feb 2012 Orog +lsm part for Mesan corr fct.
!        J.Hague    i (Aub 2011): SUOBB moved to GOMS-MIX
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        K. Yessad (July 2014): Rename some variables.
!        A. Geer      27-Jul-2015  VarBC is now an object passed by argument, for OOPS
!        Y. Michel        Feb 2016 Introduce optional call to einflation_pert (LAM inflation)
!        O. Marsden   August 2016  Removed use of SPA3
!        D.Puech     03/2019  Cleaning
!---------------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARDIMO  , ONLY : JPNOTP
USE YOMDIMO  , ONLY : NOBTOTG, NOBTOT, NACTIM, NOBPROF, NOBPROFG
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0   , ONLY : NTASKS_CANARI   ,LOBS ,LINFLAT, LELAM
USE YOMLUN   , ONLY : NULOUT   ,NULASS   ,NULERR
USE YOMMP0   , ONLY : MYPROC   ,NSTROUT
USE YOMANCS  , ONLY : RDEGREES
USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG   ,RZDOROG , RZDLSMG
USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
USE QACTEX   , ONLY : LAEINC   ,LAEOMF   ,&
 & LAEOMN   ,LAECHK   ,LAEPDS   ,LAEUVT   ,LAEHUM   ,&
 & LAET2M   ,LAEH2M   ,LAEV1M   ,LAESNM   ,LAESST   ,&
 & LAEICS   ,LAECDS   ,LAESTA   ,LAEWIO   ,LAERFO   ,&
 & LVERAL   ,LAEICS_SX,LL_SODA  ,NAEINC   ,RCLISST
USE QAIMPO   , ONLY : LAVISO   ,LAVOLO   ,LAVORO   ,LAVOCQ   ,LAVOAN   ,&
 & NBSYVO   ,NBAIVO   ,NBSBVO   ,NBDRVO   ,NBTPVO   ,&
 & NBPLVO   ,NBSTVO
USE QALBAR   , ONLY : LRESCPL  ,NRESECR
USE QACVEG   , ONLY : LISSEW   ,L_SM_WP
USE QACTAN   , ONLY : LANMASK  ,ALATNB   ,ALATSB   ,ALONWB   ,ALONEB
USE QALORI   , ONLY : LMESCAN
USE VARBC_CLASS, ONLY : CLASS_VARBC
<<<<<<< HEAD
USE YOMJG, ONLY : JB_STRUCT
=======
USE DBASE_MOD, ONLY : DBASE
USE YOMJG              , ONLY : JB_STRUCT
USE YOMLOCS, ONLY : TOBSLOCS,OBSLOCS_CREATE,OBSLOCS_DESTROY
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM

>>>>>>> mf-CY46T1_bf.02
!---------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to RDFPINC
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB

REAL(KIND=JPRB),ALLOCATABLE :: ZLON(:),ZLAT(:)

TYPE(CLASS_SUPERGOM) :: YGOM5
REAL(KIND=JPRB) :: ZTLON, ZDLON
INTEGER(KIND=JPIM) :: IDLON, IREP, IREPN, IREPO
INTEGER(KIND=JPIM) :: IBLK, IEND, IOFF, IPCT, IST, JSTGLO, JL
LOGICAL :: LLANA, LLPR
CHARACTER :: CLDAT*8, CLTIM*10, CLCONF*9, CLFORM*50
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(TOBSLOCS)                  :: YOBSLOCS
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


!---------------------------------------------------------------------------

#include "canari_sx_ics.h"

#include "ca0dgu.intfb.h"
#include "caclsst.intfb.h"
#include "cadavr.intfb.h"
#include "caeincw.intfb.h"
#include "caidgu.intfb.h"
#include "caifc1.intfb.h"
#include "calice.intfb.h"
#include "calife.intfb.h"
#include "calincw.intfb.h"
#include "camelo.intfb.h"
#include "canaco.intfb.h"
#include "caredo.intfb.h"
#include "cantik.intfb.h"
#include "caohis.intfb.h"
#include "carcfo.intfb.h"
#include "carcli.intfb.h"
#include "casino.intfb.h"
#include "casmswi.intfb.h"
#include "cavegi.intfb.h"
#include "caviso.intfb.h"
#include "carnak.intfb.h"
#include "rdfpinc.intfb.h"
#include "inflation_pert.intfb.h"
#include "einflation_mean.intfb.h"
#include "einflation_pert.intfb.h"
#include "einflation_mean.intfb.h"
#include "spnorm.intfb.h"
#include "stepo.intfb.h"
#include "updtim.intfb.h"

!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANARI',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDPHY=>YDMODEL%YRML_PHY_MF%YRPHY)

ASSOCIATE(SP_CI=>YDSURF%SP_CI, YSP_CI=>YDSURF%YSP_CI, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & LSOLV=>YDPHY%LSOLV)
!---------------------------------------------------------------------------
!  - 1 -  Mise a jour de l'ebauche si mode incremental
!         --------------------------------------------

LLPR = (MYPROC <= 1)
CLFORM = "(1X,'ARRAY ',A10,' ALLOCATED ',8I8)"

IF ( LAEINC ) THEN

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A27)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         Debut maj ebauche '

  IF (LINFLAT) THEN
     IF (LELAM) THEN
        IF (JB_STRUCT%CONFIG%LENSMEAN_CALC) THEN
<<<<<<< HEAD
           CALL EINFLATION_MEAN(YDGEOMETRY,YDGFL,YDGFL5,YDGMV,YDGMV5,YDFIELDS%YRSURF)
        ELSE
           CALL EINFLATION_PERT(YDGEOMETRY,YDGFL,YDGFL5,YDGMV,YDGMV5,YDFIELDS%YRSURF)
=======
           CALL EINFLATION_MEAN(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,&
                & YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
        ELSE
           CALL EINFLATION_PERT(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRGMV,YDMTRAJ%YRGMV5,&
                & YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
>>>>>>> mf-CY46T1_bf.02
        ENDIF
     ELSE
       CALL INFLATION_PERT(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,YDFIELDS%YRSPEC, &
 &                         YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
     ENDIF
  ELSE
    CALL RDFPINC(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL)
  ENDIF

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A17)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),' Fin maj ebauche '

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 2 -  Initialisation des statistiques liees a l'ebauche
!         -------------------------------------------------

IF (LOBS) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A29)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         Debut stat. ebauche '

  IREPO=0
  IREPN=0
  CALL CALIFE(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,IREPO,IREPN)

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A19)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),' Fin stat. ebauche '

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 3 -  Initialisations supplementaires sur les observations
!         ----------------------------------------------------

IF (LOBS) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A33)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         Initialisations sur obs.'

  CALL CASINO
  CALL CAMELO(YDGEM, YDODB)
  CALL CAREDO(YDODB)  

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A29)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),&
   & ' Fin initialisation sur obs. '
ENDIF

IF ( LAVOLO ) THEN
  CALL CAVISO (YDODB,NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,NBPLVO,NBSTVO)
ENDIF

CALL FLUSH(NULOUT)

!---------------------------------------------------------------------------
!  - 4 -  Initialisations necessaires aux differentes analyses
!         ----------------------------------------------------

!  - 4.1 -  Initialisation des tableaux de calculs des statistiques imprimees

CALL CA0DGU(YDDIMV)

!  - 4.2 -  Lecture increments pour lissage champs de surface

IF ( LAEICS ) THEN
  CALL CAVEGI(YDPHY,YDMODEL%YRML_PHY_MF%YRPHY1)
  CALL UPDTIM(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL,0,0.0_JPRB,0.0_JPRB,.FALSE.)
  IF ( LISSEW ) CALL CALINCW(YDGEOMETRY,YDSURF)
ENDIF

!  - 4.3 -  Fabrication du champ de rappel climatologique de SST

IF (RCLISST > 0.0_JPRB) CALL CACLSST(YDGEOMETRY,YDSURF,YDMODEL%YRML_PHY_MF%YRPHY1)

!  - 4.4 -  Mise a jour du masque d'analyse

IF (LANMASK) THEN

  IPCT=SIZE(YDGSGEOM_NB%GELAM)
  ALLOCATE(ZLON(IPCT))
  ALLOCATE(ZLAT(IPCT))
  ZLON(:)=YDGSGEOM_NB%GELAM(:) * RDEGREES
  ZLAT(:)=YDGSGEOM_NB%GELAT(:) * RDEGREES

  ZDLON=ALONEB-ALONWB

  IST=1
  DO JSTGLO = 1 , NGPTOT , NPROMA
    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    IBLK=(JSTGLO-1)/NPROMA+1
    IOFF=JSTGLO-1
    DO JL = IST , IEND
      IOFF=IOFF+1
      ZTLON=(ZLON(IOFF)-ALONWB)*(ZLON(IOFF)-ALONEB)*ZDLON
      IF (ZTLON > 0.0_JPRB .OR. ZLAT(IOFF) > ALATNB .OR. ZLAT(IOFF) < ALATSB)&
       & SP_CI(JL,YSP_CI%YCI(3)%MP0,IBLK)=0.0_JPRB
    ENDDO
  ENDDO
  IF (ALLOCATED(ZLON)) DEALLOCATE(ZLON)
  IF (ALLOCATED(ZLAT)) DEALLOCATE(ZLAT)

ENDIF

!---------------------------------------------------------------------------
!  - 5 -  Premier calcul des residus (avec toutes les interpolations)
!         -----------------------------------------------------------

IF ( LAEOMF ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         1er calcul des residus '

  NRESECR = 1
  IF ( NAEINC == 2 ) NRESECR = 2
  
  LRESCPL = .TRUE.

! GOM init moved here cause we need it after in stepo
  CALL OBSLOCS_CREATE(YOBSLOCS,YDGEOMETRY,NACTIM,NOBPROF,NOBPROFG,NOBTOT)
  CALL YGOM5%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.FALSE.,LDCASIG=.TRUE.)

  CALL CADAVR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDODB,YGOM5)

  IF ( NAEINC == 1 ) CALL CAIFC1(YDODB)

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A24)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),' Fin 1er calcul residus '

  IF ( LAVORO ) THEN
    CALL CAVISO (YDODB,NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,NBPLVO,NBSTVO)
  ENDIF

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 6 -  Allocation tableaux de travail pour checking et analyse.
!         -------------------------------------------------------

LLANA = LAEPDS .OR. LAEUVT .OR. LAEHUM .OR. LAET2M .OR.&
 & LAEH2M .OR. LAEV1M .OR. LAESNM .OR. LAESST .OR.&
 & LAEICS .OR. LAECDS
IF ( LLANA ) THEN
  IDLON = NPROMA
ELSE
  IDLON = 1
ENDIF

IF ( LAECHK .OR. LLANA ) THEN
  WRITE (NULOUT,*) '  '
  ALLOCATE(NINSELG(JPNOTP,IDLON,NTASKS_CANARI))
  WRITE(NULOUT,CLFORM) 'NINSELG   ', SIZE(NINSELG), SHAPE(NINSELG)
  ALLOCATE(NIASELG(NOBTOTG,IDLON,NTASKS_CANARI))
  WRITE(NULOUT,CLFORM) 'NIASELG   ', SIZE(NIASELG), SHAPE(NIASELG)
  ALLOCATE(RZDSELG(NOBTOTG,IDLON,NTASKS_CANARI))
  WRITE(NULOUT,CLFORM) 'RZDSELG   ', SIZE(RZDSELG), SHAPE(RZDSELG)
  IF (LMESCAN) THEN
    ALLOCATE(RZDOROG(NOBTOTG,IDLON,NTASKS_CANARI))
    WRITE(NULOUT,CLFORM) 'RZDOROG  ', SIZE(RZDOROG), SHAPE(RZDOROG)
    ALLOCATE(RZDLSMG(NOBTOTG,IDLON,NTASKS_CANARI))
    WRITE(NULOUT,CLFORM) 'RZDLSMG  ', SIZE(RZDLSMG), SHAPE(RZDLSMG)
  ENDIF
ENDIF

!---------------------------------------------------------------------------
!  - 6 -  Controle de la qualite des observations
!         ---------------------------------------

!  - 6.1 -  Controle de coherence spatiale

IF ( LAECHK ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         Debut controle qualite '

  WRITE(NULOUT,"(//,3X,36('*'),/,3X,'*   debut du controle de qualite   *',/,3X,36('*'),/)")
  CALL CARNAK(YDODB)
  WRITE(NULOUT,"(/,3X,34('*'),/,3X,'*   fin du controle de qualite   *',/,3X,34('*'))")

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A22)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),&
   & ' Fin controle qualite '
ELSE
  WRITE(NULOUT,"(//,3X,34('*'),/,3X,'*   pas de controle de qualite   *',/,3X,34('*'))")
ENDIF

!  - 6.2 -  Synthese des codes qualite

IF (.NOT.LVERAL .AND. LOBS) CALL CANTIK(YDODB)

!  - 6.3 -  Impressions

IF ( LAVOCQ ) THEN
  CALL CAVISO (YDODB,NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,NBPLVO,NBSTVO)
ENDIF

CALL FLUSH(NULOUT)

!---------------------------------------------------------------------------
!  - 7 -  Analyses
!         --------

IF ( LLANA ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A24)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         Debut analyses '

  WRITE(NULOUT,"(/,3X,22('*'),/,3X,'*   debut analyses   *',/,3X,22('*'),/)")

  ALLOCATE(RCATSL(NPROMA,NFLEVG,NTASKS_CANARI))
  WRITE(NULOUT,CLFORM) 'RCATSL    ', SIZE(RCATSL ), SHAPE(RCATSL )

  ALLOCATE(RCARES(NPROMA,NFLEVG,NTASKS_CANARI))
  WRITE(NULOUT,CLFORM) 'RCARES    ', SIZE(RCARES ), SHAPE(RCARES )

  ALLOCATE(RCASIG(NPROMA,NFLEVG,NTASKS_CANARI))
  WRITE(NULOUT,CLFORM) 'RCASIG    ', SIZE(RCASIG ), SHAPE(RCASIG )

  WRITE(NULOUT,*) '   '

  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'0M1101AA0',YDVARBC=YDVARBC,YDGOM5=YGOM5,YDODB=YDODB)!

  WRITE(NULOUT,*) '     '
  CALL CAIDGU(YDDIMV)

  CALL CANACO(YDODB)

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A18)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),' Fin analyses ! '

  IF ( LAVOAN ) THEN
    CALL CAVISO (YDODB,NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,NBPLVO,NBSTVO)
  ENDIF

  CALL FLUSH(NULOUT)

  WRITE(NULOUT,"(/,3X,19('*'),/,3X,'*   fin analyses   *',/,3X,19('*'),/)")

  DEALLOCATE(RCATSL)
  DEALLOCATE(RCARES)
  DEALLOCATE(RCASIG)
ENDIF

IF (ALLOCATED(NINSELG)) DEALLOCATE(NINSELG)
IF (ALLOCATED(NIASELG)) DEALLOCATE(NIASELG)
IF (ALLOCATED(RZDSELG)) DEALLOCATE(RZDSELG)
IF (ALLOCATED(RZDOROG)) DEALLOCATE(RZDOROG)
IF (ALLOCATED(RZDLSMG)) DEALLOCATE(RZDLSMG)

!---------------------------------------------------------------------------
!  - 8 -  Smoothing of SWI changing of Wp
!         -------------------------------

IF (L_SM_WP) CALL CASMSWI(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL%YRML_PHY_MF%YRPHY1)

!---------------------------------------------------------------------------
!  - 9 -  Ecriture du fichier analyse
!         ---------------------------

IF ( LAEWIO ) THEN
  IF (LSOLV) CALL CARCLI(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL%YRML_GCONF%YRRIP,YDMODEL%YRML_LBC)
  CLCONF(1:9) = 'A00000000'
  CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CLCONF,YDVARBC=YDVARBC)
ELSE
  CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
ENDIF

!---------------------------------------------------------------------------
!  - 10 -  Gestion des ecart-types d'erreur d'analyse
!          ------------------------------------------

IF ( LAESTA ) THEN
  IF (IREPN /= 1) CALL CAOHIS(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,.TRUE.,IREPN)
  WRITE(NULOUT,'(//,''REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
  CALL CALICE(YDGEOMETRY)
  IF (MYPROC <= NSTROUT) CALL FAIRME(IREP,NULASS,'KEEP')
ENDIF

!---------------------------------------------------------------------------
!  - 11 -  Gestion des increments de lissage des champs de surface
!          -------------------------------------------------------

IF ( LAEICS .AND. LISSEW ) CALL CAEINCW(YDGEOMETRY,YDSURF)

!---------------------------------------------------------------------------
!  - 12 -  Second calcul des residus
!          -------------------------

IF ( LAEOMN ) THEN
  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A32)') CLTIM(1:2),':',CLTIM(3:4),&
   & ':',CLTIM(5:6),'         Debut residus analyses '

  NRESECR = 2
  LRESCPL = .NOT.LAEOMF
  CALL CADAVR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDODB,YGOM5)!,LDCASIG=.NOT.LAEOMF)!

  CALL DATE_AND_TIME (CLDAT,CLTIM)
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A22)') CLTIM(1:2),':',&
   & CLTIM(3:4),':',CLTIM(5:6),' Fin residus analyses '

  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 13 -  Visualisation des obs. en fin d'analyse
!          ---------------------------------------

IF ( LAVISO ) THEN
  CALL CAVISO (YDODB,NBSYVO,NBAIVO,NBSBVO,NBDRVO,NBTPVO,NBPLVO,NBSTVO)
  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
!  - 14 -  Mise a jour finale des observations
!          -----------------------------------

IF ( LAERFO ) CALL CARCFO(YDODB,YDGEOMETRY)
CALL FLUSH(NULOUT)

IF ( LAEOMF ) CALL OBSLOCS_DESTROY(YOBSLOCS)
!---------------------------------------------------------------------------
!  - 15-   Mise a jour des champs de surface par SURFEX
!          --------------------------------------------

IF (LAEICS_SX.OR.LL_SODA) THEN
  IF(LLPR) WRITE(NULERR,'(A2,A1,A2,A1,A2,A30)') CLTIM(1:2),':',CLTIM(3:4), &
   & ':',CLTIM(5:6),'         Appel a SURFEX       '
  IF (LL_SODA) THEN
<<<<<<< HEAD
    CALL CANARI_SX_ICS(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF)
  ELSEIF (LAEICS_SX) THEN
    CALL CANARI_SFX(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF)
=======
    CALL CANARI_SX_ICS(YDGEOMETRY,YDMODEL,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,&
      & YDFIELDS%YRCFU,YDFIELDS%YRXFU)
  ELSEIF (LAEICS_SX) THEN
    CALL CANARI_SFX(YDGEOMETRY,YDMODEL,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU)
>>>>>>> mf-CY46T1_bf.02
  ENDIF
  CALL FLUSH(NULOUT)
ENDIF

!---------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CANARI',1,ZHOOK_HANDLE)

END SUBROUTINE CANARI

