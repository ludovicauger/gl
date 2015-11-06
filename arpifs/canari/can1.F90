SUBROUTINE CAN1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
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
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!--------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMCT0   , ONLY : NCONF    ,LELAM    ,LOBS
USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NSTRIN   ,MYPROC   ,NPRCIDS  ,NPROC
USE YOMTAG   , ONLY : MTAGGLOBSI
USE YOMDAG
USE YOMCMA   , ONLY : LECFIO
USE MPL_MODULE
USE QACTEX   , ONLY : RCLIMCA  ,RCLISST
USE QACLIM
USE YOMSP    , ONLY : SPA3
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
INTEGER(KIND=JPIM) :: IBUFR(4), IBUFS(4)

INTEGER(KIND=JPIM) :: IKFILE, ITAG, JP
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
#include "suobsb.intfb.h"

!-----------------------------------------------------------------------
!  - 1 -  CONTROLE DE LA CONFIGURATION
!         ----------------------------

IF (LHOOK) CALL DR_HOOK('CAN1',0,ZHOOK_HANDLE)
IF ( NCONF /= 701 ) THEN
  CALL ABOR1 (' Configuration interdite  (s/p CAN1) ')
ELSE
  WRITE (NULOUT,701) NCONF
ENDIF

!-----------------------------------------------------------------------
!  - 2 -  INITIALISATIONS DE COMMON ET AUTRES VARIABLES
!         ---------------------------------------------

!  - 2.1 -  initialisation des COMMON et var. de niveaux 1, 2 et 3

CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
CALL SU2YOM
CALL SU3YOM

NSTEP = 0

!-----------------------------------------------------------------------
!  - 3 -  CHARGEMENT DES OBSERVATIONS
!         ---------------------------

IF (LOBS) THEN
  CALL SUOBS(YDGEOMETRY)
  CALL SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
ENDIF

!-----------------------------------------------------------------------
!  - 4 -  LECTURE ET IMPRESSIONS DES NAMELISTS NECESSAIRES A CANARI
!         ---------------------------------------------------------

IF (LOBS) CALL CANAMI
CALL CANALI(YDGEOMETRY%YRDIMV,YDFIELDS%YRSURF)

!-----------------------------------------------------------------------
!  - 5 -  CHARGEMENT DE L'EBAUCHE
!         -----------------------

IF ( LELAM ) THEN
  CALL ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
ELSE
  IKFILE = 0
  CALL SUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,IKFILE,SPA3)
ENDIF
CALL SPNORM(YDGEOMETRY,SPA3)

! plantage si rappel clim demande et fichier absent !
IF ((RCLIMCA /= 0.0_JPRB .OR. RCLISST /= 0.0_JPRB).AND..NOT.LCLIM) THEN
  WRITE(NULOUT,'(/,'' INCOHERENCE POUR LA SURFACE: RAPPEL CLIM DEMANDE'',&
   & '' ET FICHIER ABSENT !'')')  
!'')')  
!'')')  
!'')')  
!'')')  
!'')')  
!'')')  
!'')')  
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

IF (LECFIO .OR. .NOT.LOBS) CALL CANARI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

CALL CAPRSURF(YDGEOMETRY,YDFIELDS%YRSURF)
CALL SPNORM(YDGEOMETRY,SPA3)

WRITE (NULOUT,702) NCONF

!-----------------------------------------------------------------------
!  - 7 -  FORMATS
!         -------

701 FORMAT(/,'    *********************************************',/,&
 & '    *                                           *',/,&
 & '    * BIENVENUE DANS L''ANALYSE OBJECTIVE CANARI *',/,&
 & '    *                                           *',/,&
 & '    *********************************************',/,&
 & ' DEBUT D''ANALYSE  configuration demandee ',I6)  

702 FORMAT(/,' ANALYSE TERMINEE  configuration demandee ',I6,//,&
 & '    *********************************************',/,&
 & '    *                                           *',/,&
 & '    * A BIENTOT DANS L''ANALYSE OBJECTIVE CANARI *',/,&
 & '    *                                           *',/,&
 & '    *********************************************')  
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAN1',1,ZHOOK_HANDLE)
END SUBROUTINE CAN1
