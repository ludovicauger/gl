SUBROUTINE CAN1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDODB)
!--------------------------------------------------------------------
! CAN1 : Controle au niveau 1 de l'analyse par interpolation optimale
!--------------------------------------------------------------------
!  But : Controle au niveau 1 de l'analyse par interpolation opt.
!  ---
!  Sequence d'appel     : CALL CAN1
!  ----------------
!  Sous-programme amont : CNT0 
!  --------------------
!  Sous-programmes aval :
!  --------------------
!    - SU1YOM : initialisation COMMON et variables de niveau 1
!    - SU2YOM : initialisation COMMON et variables de niveau 2
!    - SU3YOM : initialisation COMMON et variables de niveau 3
!    - SUOBS  : chargement des observations en memoire
!    - SUINIF : initialisation des champs du modele
!    - CANALI : lecture des NAMELIST necessaires a CANARI
!    - CANARI : analyse par interpolation optimale
!    - CAPRSURF : impression des champs de surface
!    - SPNORM : impression des normes des champs spectraux
!    - ABOR1  : arret si erreur d'execution

!  COMMON utilises : YOMCT0 - YOMCT3 - YOMLUN - YOMMP - YOMTAG -
!  ---------------   YOMDAG

!  Algorithme :  - controle de la configuration
!  ----------    - initialisation des COMMON et autres variables
!                - chargement des observations
!                - chargement de l'ebauche
!                - initialisations specifiques a CANARI
!                - execution de l'analyse

!  Modifications :
!   P. Marguinaud : 11/12 Call CANAMI only when LOBS
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   O. Marsden    : Sept 2016 Removed use of SPA3
!   T. Montmerle : June 2018 : Switch SUOBS and SU1YOM to allocate YDJOT sooner
!--------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0   , ONLY : NCONF    ,LELAM    ,LOBS
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NSTRIN   ,MYPROC   ,NPRCIDS  ,NPROC
USE YOMTAG   , ONLY : MTAGGLOBSI
USE YOMDAG   , ONLY : NDATGU, NRESGU, NECHGU, NTYPGU
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV
USE QACTEX   , ONLY : RCLIMCA  ,RCLISST
USE QACLIM   , ONLY : LCLIM
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE DBASE_MOD, ONLY : DBASE

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB

INTEGER(KIND=JPIM) :: IBUFR(4), IBUFS(4)
INTEGER(KIND=JPIM) :: IKFILE, ITAG, JP
CHARACTER(LEN=600) :: CL_FMT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "canali.intfb.h"
#include "canami.intfb.h"
#include "canari.intfb.h"
#include "caprsurf.intfb.h"
#include "elsac.intfb.h"
#include "spnorm.intfb.h"
#include "su1yom.intfb.h"
#include "su2yom.intfb.h"
#include "su3yom.intfb.h"
#include "suinif.intfb.h"
#include "suobs.intfb.h"
#include "suobs_legacy.intfb.h"
#include "suobsb.intfb.h"
#include "casetup.intfb.h"

!-----------------------------------------------------------------------
!  - 1 -  CONTROLE DE LA CONFIGURATION
!         ----------------------------

IF (LHOOK) CALL DR_HOOK('CAN1',0,ZHOOK_HANDLE)
IF ( NCONF /= 701 ) THEN
  CALL ABOR1 (' Configuration interdite  (s/p CAN1) ')
ELSE
  CL_FMT="('    *********************************************',/,&
     & '    *                                           *',/,&
     & '    * BIENVENUE DANS L''ANALYSE OBJECTIVE CANARI *',/,&
     & '    *                                           *',/,&
     & '    *********************************************',/,&
     & ' DEBUT D''ANALYSE  configuration demandee ',I6)"  
  WRITE (NULOUT,CL_FMT) NCONF
ENDIF

!-----------------------------------------------------------------------
!  - 2 -  CHARGEMENT DES OBSERVATIONS
!         ---------------------------

IF (LOBS) THEN
  CALL SUOBS(YDGEOMETRY,YDODB,YDJOT)
  CALL SUOBS_LEGACY(YDGEOMETRY,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_AER%YREAERLID,YDMODEL%YRML_GCONF,&
   & YDMODEL%YRML_PHY_MF%YRPHY2, YDODB)
  CALL SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL%YRML_GCONF%YRRIP,YDVARBC)
ENDIF

!-----------------------------------------------------------------------
!  - 3 -  INITIALISATIONS DE COMMON ET AUTRES VARIABLES
!         ---------------------------------------------

!  - 3.1 -  initialisation des COMMON et var. de niveaux 1, 2 et 3

CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
CALL SU2YOM(YDMODEL%YRML_GCONF%YRRIP)
CALL SU3YOM
CALL CASETUP

NSTEP = 0

!-----------------------------------------------------------------------
!  - 4 -  LECTURE ET IMPRESSIONS DES NAMELISTS NECESSAIRES A CANARI
!         ---------------------------------------------------------

IF (LOBS) CALL CANAMI
CALL CANALI(YDGEOMETRY%YRDIMV,YDFIELDS%YRSURF,YDGEOMETRY%YREGEO)

!-----------------------------------------------------------------------
!  - 5 -  CHARGEMENT DE L'EBAUCHE
!         -----------------------

IF ( LELAM ) THEN
  CALL ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)
ELSE
  IKFILE = 0
  CALL SUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,IKFILE)
ENDIF
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)

! plantage si rappel clim demande et fichier absent !
IF ((RCLIMCA /= 0.0_JPRB .OR. RCLISST /= 0.0_JPRB).AND..NOT.LCLIM) THEN
  WRITE(NULOUT,'(/,'' INCOHERENCE POUR LA SURFACE: RAPPEL CLIM DEMANDE'',&
   & '' ET FICHIER ABSENT !'')')  
  CALL ABOR1('CANARI : PB CLIM')
ENDIF

! Mise a jour common YOMDAG selon nb de processeurs de lecture
IF (NSTRIN < NPROC) THEN
  IF (MYPROC == 1) THEN
    IBUFR(1)=NDATGU
    IBUFR(2)=NRESGU
    IBUFR(3)=NECHGU
    IBUFR(4)=NTYPGU
    DO JP = NSTRIN+1,NPROC
      ITAG=MTAGGLOBSI+JP
      CALL MPL_SEND(IBUFR(1:4),KDEST=NPRCIDS(JP),KTAG=ITAG,CDSTRING='CAN1:')
    ENDDO
  ENDIF
  IF (MYPROC > NSTRIN) THEN
    ITAG=MTAGGLOBSI+MYPROC
    CALL MPL_RECV(IBUFS(1:4),KSOURCE=NPRCIDS(1),KTAG=ITAG,CDSTRING='CAN1:')
    NDATGU=IBUFS(1)
    NRESGU=IBUFS(2)
    NECHGU=IBUFS(3)
    NTYPGU=IBUFS(4)
  ENDIF
ENDIF

!-----------------------------------------------------------------------
!  - 6 -  LANCEMENT DE L'ANALYSE
!         ----------------------

CALL CANARI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDODB)

CALL CAPRSURF(YDGEOMETRY,YDFIELDS%YRSURF)
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)

CL_FMT="(/,' ANALYSE TERMINEE  configuration demandee ',I6,//,&
 & '    *********************************************',/,&
 & '    *                                           *',/,&
 & '    * A BIENTOT DANS L''ANALYSE OBJECTIVE CANARI *',/,&
 & '    *                                           *',/,&
 & '    *********************************************')"  
WRITE (NULOUT,CL_FMT) NCONF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAN1',1,ZHOOK_HANDLE)
END SUBROUTINE CAN1


