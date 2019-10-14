SUBROUTINE CASINO
!-----------------------------------------------------------------------
!   CASINO : Initialisations de variables relatives aux observations
!   ------   et a leur utilisation dans CANARI
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE QAPABO   , ONLY : JPBLAN   ,JPBLAS   ,JPBLOE   ,JPBLOW   ,&
 & NBODLA   ,NBODLO   ,NBONLB   ,NBONLP  
USE YOMLUN   , ONLY : NULOUT
USE YOMOBA   , ONLY : MNBOTP
USE YOMANCS  , ONLY : RADIANS
USE QAKEKI   , ONLY : NDBCVF, NFLFINAL, NFLFG, NFLDEPAR, NFLBLACK, NFLCAN
USE QABOIT   , ONLY : MPROBO   ,MNBOBO
USE QALOLA   , ONLY : RLAB     ,RLOB

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ILAR, ILOT, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=600) :: CL_FMT

!----------------------------------------------------------------------

#include "abor1.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASINO',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!----------------------------------------------------------------------
!  - 1 -  Initialisation partielle du common "YOMOBA"
!         -------------------------------------------

MNBOTP(:) = 0

!----------------------------------------------------------------------
!  - 2 -  Initialisation du common "QABOIT"
!         ---------------------------------

MNBOBO(:,:) = 0
MPROBO(:,:) = 0

!-----------------------------------------------------------------------
!  - 3 -  Initialisation du common "QALOLA"
!         ---------------------------------

!  - 3.1 -  test sur la repartition des boites

ILOT = MOD( (JPBLOE-JPBLOW) , NBODLO )
ILAR = MOD( (JPBLAN-JPBLAS) , NBODLA )

IF ( ILOT /= 0 .OR. ILAR /= 0 ) THEN
  CL_FMT="(/,' ***** CASINO : PB DEFINITION BOITE *****',&
   & /,10X,'Latitude maximale nord    : ',I5,&
   & /,10X,'Latitude minimale sud     : ',I5,&
   & /,10X,'Longitude maximale est    : ',I5,&
   & /,10X,'Longitude maximale ouest  : ',I5,&
   & /,10X,'Long. boite sur meridien  : ',I5,&
   & /,10X,'Long. boite sur parallele : ',I5,/)"  
  WRITE (NULOUT,CL_FMT) JPBLAN,JPBLAS,JPBLOE,JPBLOW,NBODLA,NBODLO
  CALL ABOR1 (' ***** CASINO : PROBLEME BOITE ***** ')
ENDIF

!  - 3.2 -  calcul des latitudes et longitudes des bords des boites

DO J = 1 , NBONLB
  RLAB(J) = REAL( JPBLAN-((J-1)*NBODLA) ,JPRB) * RADIANS
ENDDO

DO J = 1 , NBONLP
  RLOB(J) = REAL( JPBLOW+((J-1)*NBODLO) ,JPRB) * RADIANS
ENDDO

!-----------------------------------------------------------------------
!  - 5 -  Initialisation du common "QAKEKI"
!         ---------------------------------

NDBCVF   =  3


NFLFINAL   = 0
NFLFG      = 4
NFLDEPAR   = 8
NFLBLACK   = 16
NFLCAN   = 21

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CASINO',1,ZHOOK_HANDLE)
END SUBROUTINE CASINO
