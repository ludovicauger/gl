SUBROUTINE CADAVR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDODB,YGOM5)!,LDCASIG)!
!-----------------------------------------------------------------------
! DK CADAVR : DETERMINATION, ADAPTATION ET VERIFICATION DES RESIDUS
!    ------
!  Auteurs : AAD team
!-----------------------------------------------------------------------
!   BUT   : ROUTINE DE CONTROLE DES RESIDUS OBSERVES DE NIVEAU 4
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      A. Geer      08-Mar-2016   Canari GOMs seem to have a short lifetime and would
!                                 best live here now?
!      O. Marsden   August 2016   Removed use of SPA3
!-----------------------------------------------------------------------

USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPRB,JPIM,JPRD
USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
USE YOMDIMO       , ONLY : NOBTOT, NACTIM, NOBPROF, NOBPROFG
USE YOMLUN        , ONLY : NULOUT
USE QALBAR        , ONLY : LRESCPL
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE YOMLOCS, ONLY : TOBSLOCS,OBSLOCS_CREATE,OBSLOCS_DESTROY
USE DBASE_MOD, ONLY : DBASE
!USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW
!USE LL_MOD,    ONLY : LL

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to STEPO
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB
!LOGICAL          ,INTENT(IN)    :: LDCASIG
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YGOM5 !
!TYPE(LL)                        :: WHERE_CONDS
!TYPE(IFS_DBASE_VIEW)                :: ROBHDR,ROBODY
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
CHARACTER :: CLCONF*9
!TYPE(CLASS_SUPERGOM) :: YGOM5
TYPE(TOBSLOCS) :: YOBSLOCS

#include "cancer.intfb.h"
#include "stepo.intfb.h"

!-----------------------------------------------------------------------
!  - 1 -  Impressions suivant le type des residus calcules
!         ------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CADAVR',0,ZHOOK_HANDLE)
WRITE (NULOUT,101)
101 FORMAT(//,5X,' ************************************** ',/,&
 & 5X,' *      Initialisation de NCMxxx      * ',/,&
 & 5X,' ************************************** ',/)  

! Make the GOM arrays (model-to-observation space interpolation)
! Reason to do it here, "GOMs must be remade each time LCASIG is modified."
! because interpolation behaviour, set up in sugoms.F90, has to change.
! LCASIG is 
!CALL OBSLOCS_CREATE(YOBSLOCS,YDGEOMETRY,NACTIM,NOBPROF,NOBPROFG,NOBTOT)
!CALL YGOM5%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.FALSE.,LDCASIG=LDCASIG)

!-----------------------------------------------------------------------
!  - 2 -  Appel a STEPO dans la configuration 'OBS'
!         -----------------------------------------

IF ( LRESCPL ) THEN
  WRITE(NULOUT,'('' Interpolation guess (s/p STEPO)'')')
ELSE
  WRITE(NULOUT,'('' Interpolation analyse (s/p STEPO)'')')
ENDIF

CLCONF(1:9)='0M100C000'

CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CLCONF,YDVARBC=YDVARBC,YDGOM5=YGOM5,YDODB=YDODB)

!-----------------------------------------------------------------------
!  - 3 -  Verification des residus et ecriture des flags
!         ----------------------------------------------

WRITE(NULOUT,'(/,'' Verification des residus (s/p CANCER)'')')
CALL CANCER(YGOM5)

! Supergom is automatically destroyed through "final" routine. Manually destroy obs locations:
!CALL OBSLOCS_DESTROY(YOBSLOCS)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CADAVR',1,ZHOOK_HANDLE)
END SUBROUTINE CADAVR
