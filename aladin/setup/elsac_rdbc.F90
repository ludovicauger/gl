SUBROUTINE ELSAC_RDBC (LDSKFR, YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,KRSTEP)

!**** *ELSAC_RDBC*  - Read LBC files on restart

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-06-2018


USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE VARBC_CLASS  , ONLY : CLASS_VARBC
USE YOMINI       , ONLY : LDFI     ,LBIAS
USE YEMLBC_INIT  , ONLY : LQCPL    ,LCCPL   
USE YOMCT0       , ONLY : NCONF   

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

LOGICAL,                  INTENT (IN)    :: LDSKFR
TYPE(GEOMETRY),           INTENT (INOUT) :: YDGEOMETRY
TYPE(FIELDS),             INTENT (INOUT) :: YDFIELDS
TYPE(MTRAJ),              INTENT (INOUT) :: YDMTRAJ
TYPE(MODEL),              INTENT (INOUT) :: YDMODEL
TYPE(CLASS_VARBC),        INTENT (INOUT) :: YDVARBC
INTEGER(KIND=JPIM),       INTENT (IN)    :: KRSTEP

#include "sueinif.intfb.h"
#include "elswa3.intfb.h"

INTEGER (KIND=JPIM) :: ISTEP, IFIC, JFIC, IDD01, IFILE0

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ELSAC_RDBC',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------
!*    2. Compute the number of initial and boundary data files
!        and initialize some logicals
!    -----------------------------------------------------
IFILE0 = KRSTEP/MAX (YDMODEL%YRML_LBC%NEFRCL, 1) ! NEFRCL=0 in the case of the 1D model

ISTEP=1

IF (YDMODEL%YRML_LBC%LECOBI.AND.(YDMODEL%YRML_GCONF%YRRIP%NSTOP /= 0.OR.LDFI) ) THEN
  !ms  if LBIAS I have to read LBC for date & date-6h (for this in loop JFIC=0)
  IF ( LBIAS ) THEN
    IFIC=0
    ISTEP=-1
  ELSEIF (LCCPL) THEN
    IFIC=3
  ELSE
    IFIC=2
  ENDIF
ELSEIF (YDMODEL%YRML_LBC%LECOBI .AND. NCONF  ==  701) THEN
  IFIC=1
ELSE
  IFIC=0
ENDIF

!----------------------------------------------------------------------
!*    3. Loop on the boundary data files: Read/Write.
!    ------------------------------------------------

IDD01=0

DO JFIC=IFILE0+1,IFILE0+IFIC,ISTEP

  IF ((JFIC > 1) .OR. (.NOT. LDSKFR)) &
 & CALL SUEINIF (YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDMODEL,JFIC,.FALSE.,&
               & YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU)

  !*  IDD01 indicates the part of gt3buf, where 0 and T lbc will be written
  IF ((LQCPL.OR.LCCPL).AND.((IFIC == 2).OR.(IFIC == 3))) THEN
    IDD01=JFIC
  ENDIF
  CALL ELSWA3(YDGEOMETRY,YDMODEL,YDFIELDS,YDMTRAJ,IDD01)

ENDDO

IF (LHOOK) CALL DR_HOOK('ELSAC_RDBC',1,ZHOOK_HANDLE)

END SUBROUTINE ELSAC_RDBC

