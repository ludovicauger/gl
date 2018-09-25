SUBROUTINE CASGRA (ROBHDR,KTYPA,KTYPO,KNBPH,KTSK,PLAT,PLON,PMORO,PMLSM,PDISTR,KMXGSL)
!-------------------------------------------------------------------
!    CASGRA : Extraction des observations dans le rayon PDISTR
!    ------   (sur la sphere reelle) autour du point (PLAT,PLON)

!    auteur : M.C. Pierrard 03/90
!--------------------------------------------------------------------
!   CACHBU indique les boites concernees
!   Dans chaque boite on prend les adresses des obs. du type KTYPO
!   comprises dans le cercle de rayon PDISTR sur la sphere geographique reelle

!  Arguments d'entree   :
!  ------------------
!    KTYPO  : type des observations a selectionner
!    KNBPH  : nombre de points traites
!    KTSK   : numero de tache
!    PLAT   : latitude du point en radians
!    PLON   : longitude du point en radians
!    PDISTR : distance maximale de recherche des observations
!    KMXGSL : nombre maximum d'obs. du type KTYPO a selectionner

!  Arguments de sortie  : implicite dans common QANADA
!  -------------------
!  Sous-programme amont : CASGVA
!  --------------------
!  Sous-programmes aval : CACHBU
!  --------------------
!  COMMON utilises      : QABOIT QANADA
!  ---------------        YOMCST YOMLUN YOMDB YOMANCS YOMCT0

!  Modifications:
!  -------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   R. El Khatib  16-Aug-2011 Optimizations
!   F. Taillefer  21-Feb-2012 Blacklisted obs no use (ROBHDR%REPORT_BLACKLIST_AT_HDR)
!   C. Soci       28-Feb-2012 Orog + lsm diff for Mesan corr fct
!   F.Suzat       08-Apr-2018 ROBHDR by argument
!--------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE QAPABO   , ONLY : NBONBT
USE YOMCST   , ONLY : RA
USE YOMDB
USE YOMCOCTP , ONLY : NTEMP    ,NSATEM
USE QABOIT   , ONLY : MPROBO   ,MNBOBO
USE QANADA   , ONLY : NINSELG  ,NIASELG  ,RZDSELG  ,RZDOROG  , RZDLSMG
USE QALORI   , ONLY : LMESCAN
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW
IMPLICIT NONE
TYPE(IFS_DBASE_VIEW)  ,INTENT(IN)    :: ROBHDR
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPA
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPO
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPH
INTEGER(KIND=JPIM),INTENT(IN)    :: KTSK
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMORO(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMLSM(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDISTR
INTEGER(KIND=JPIM),INTENT(OUT)   :: KMXGSL

LOGICAL :: LLTYP

!  NOMBRE MIMIMUM DE TEMP DISPONIBLES AUTOUR D'UN SATEM A CONTROLER
!  A PARTIR DUQUEL ON N'UTILISE PAS D'AUTRES SATEM POUR LE CONTROLER :
INTEGER(KIND=JPIM),PARAMETER :: JPSATE=3

INTEGER(KIND=JPIM) ::   INUMB(NBONBT), IAD

INTEGER(KIND=JPIM) :: IBOITE, IDEC, ILNBB, INBOBS, JB, JOB, JTYPO, JH, IMXGSL

REAL(KIND=JPRB) :: ZD, ZDORO, ZDLSM
REAL(KIND=JPRB) :: ZDISTR2
REAL(KIND=JPRB) :: ZLAT, ZLON, ZLN, ZLNR, ZMORO, ZMLSM

CHARACTER(LEN=20) :: CL_DBNAME

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cachbu.intfb.h"

#include "qadits.func.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASGRA',0,ZHOOK_HANDLE)

! test type base
CALL GET_ENVIRONMENT_VARIABLE('ODB_CMA', CL_DBNAME)

IF (CL_DBNAME == 'CCMA') THEN
  ZLNR=-1._JPRB
ELSE
  ZLNR=1._JPRB
ENDIF

DO JH = 1 , KNBPH

!-----------------------------------------------------------------------
!  - 0 -  Initializations
!         ---------------

  IF (KTYPA==NSATEM .AND. KTYPO==NSATEM .AND. NINSELG(NTEMP,JH,KTSK) > JPSATE) CYCLE

  LLTYP = (KTYPA /= KTYPO) .AND. (KTYPA /= KTYPO+10)
  ZDISTR2=PDISTR**2

  IDEC = 0
  DO JTYPO = 1 , KTYPO-1
    IDEC = IDEC + NINSELG(JTYPO,JH,KTSK)
  ENDDO
  IMXGSL=0

!-----------------------------------------------------------------------
!  - 1 -  Quelles sont les boites qui coupent le cercle de recherche ?
!         ------------------------------------------------------------

  ILNBB = 0
  CALL CACHBU (PLAT(JH), PLON(JH), PDISTR, INUMB, ILNBB)

!-----------------------------------------------------------------------
!  - 2 -  Extraction des observations
!         ---------------------------

  DO JB = 1 , ILNBB
    IBOITE = INUMB(JB)
    INBOBS = MNBOBO(IBOITE,KTYPO)
    DO JOB = 1 , INBOBS
      IAD = MPROBO(IBOITE,KTYPO)+JOB-1
      IF (ZLNR > 0._JPRB) THEN
        ZLN = ROBHDR%HDR%REPORT_BLACKLIST(IAD)
      ELSE
        ZLN = 0._JPRB
      ENDIF
      IF ( ZLN < 0.5_JPRB ) THEN
        ZLAT = ROBHDR%HDR%LAT(IAD)
        ZLON = ROBHDR%HDR%LON(IAD) 
        ZD = CADIT2(ZLAT,ZLON,PLAT(JH),PLON(JH))

        ZMORO = ROBHDR%MODSURF%OROGRAPHY(IAD)
        ZMLSM = ROBHDR%MODSURF%LSM(IAD)
        ZDORO = ABS(PMORO(JH)-ZMORO)
        ZDLSM = ABS(PMLSM(JH)-ZMLSM)
        IF ( (LLTYP.OR.ZD > 0.0_JPRB) .AND. ZD <= ZDISTR2 ) THEN
          IDEC=IDEC+1
          IMXGSL=IMXGSL+1
          NIASELG(IDEC,JH,KTSK)=IAD
          RZDSELG(IDEC,JH,KTSK)=ZD
          IF (LMESCAN) THEN
            RZDOROG(IDEC,JH,KTSK)=ZDORO
            RZDLSMG(IDEC,JH,KTSK)=ZDLSM
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  NINSELG(KTYPO,JH,KTSK)=IMXGSL

ENDDO

KMXGSL=MAXVAL(NINSELG(KTYPO,1:KNBPH,KTSK))

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASGRA',1,ZHOOK_HANDLE)


END SUBROUTINE CASGRA
