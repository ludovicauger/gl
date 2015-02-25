!#####################################################################

!  Objet : Initialisations

!  Modules :
!     fcqodb_init_0  : initialisations common
!     fcqodb_init_1  : initialisation des positions de flag

!  Auteur : Puech D.   CNRM/GMAP/AAD

!====================================================================
!  22/05/2001 : V01 : adaptation pour odb 
!  23/01/2015 : F. Guillaume - ajout de lecture de namelist et
!               initialisation des variables.
!               adaptations de IPOS pour les nouvelles subroutines
!#####################################################################

SUBROUTINE fcqodb_init_0

!==========================================================================
!  Objet : initialisations generales
!==========================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE FCQODB_MODULE
implicit none

#include "abor1.intfb.h"

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=jpim) :: iret

#include "fcqodb_namelist.nam.h"

IF (LHOOK) CALL DR_HOOK('FCQODB_INIT_0',0,ZHOOK_HANDLE)

NULOUT =  6
NULCQ  = 11
NULNAM =  4
RMDI   = -2147483647_JPRB
RADDEG = 180._JPRB /(2._JPRB * asin(1._JPRB))

! initialisation qakeki
NCUT2M = 24
NCUH2M = 25
NCUSST = 29  

! initialisation Namelist
Modele      = ''
LSolVerif   = .FALSE.
LTempVerif  = .TRUE.
LPilotVerif = .FALSE.
LBiasCorr   = .TRUE.     ! avec correction de biais si = .TRUE.

! lecture Namelist
  OPEN (NULNAM,FILE='NAMELIST',STATUS='OLD',FORM='FORMATTED',IOSTAT=iret)
  IF (iret == 0) THEN
    READ (NULNAM,NADIRS,IOSTAT=iret)
    IF (iret > 0) THEN
      CALL Abor1('fcqodb_init_0 : Error while reading NAMELIST')
    ENDIF
  ELSE
    CALL Abor1('fcqodb_init_0 : cannot open NAMELIST file')
  ENDIF

! initialisation NVNUMB
  call suvnmb(NULOUT)

  IF (LHOOK) CALL DR_HOOK('FCQODB_INIT_0',1,ZHOOK_HANDLE)

END SUBROUTINE fcqodb_init_0

!#####################################################################

SUBROUTINE fcqodb_init_1

!=====================================================================
!  Objet : initialisation des prositions de flag
!=====================================================================

!  - 0 -  Declaration des variables
!----------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE FCQODB_MODULE
implicit none

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FCQODB_INIT_1',0,ZHOOK_HANDLE)
IPOS(:,:) = 20

IF (LSolVerif) THEN
  IPOS(1, 1) =  11 
  IPOS(1,39) =  5 
  IPOS(1,41:42) = (/ 1, 3/) 
  IPOS(1,58) =  7 
  IPOS(1,80) = 14
  IPOS(1,91) = 9 
ELSE
  IPOS(1, 1: 4) = (/ 9, 5, 1, 3/) 
  IPOS(1,11) = 11
  IPOS(1,39) =  5 
  IPOS(1,41:42) = (/ 1, 3/) 
  IPOS(1,58) =  7 
  IPOS(1,80) = 16 
  IPOS(1,91) = 13 
  IPOS(1,92) = 18
ENDIF

IPOS(2, 2: 4) =  (/ 5, 1, 3/)
IPOS(2,29) =  7

IPOS(3, 3: 4) =  (/ 3, 5/)

IPOS(4,  1) =  7
IPOS(4, 3: 4) =  (/ 1, 3/)
IPOS(4, 11) =  9
IPOS(4, 39) =  5
IPOS(4,41:42) =  (/ 1, 3/)
IPOS(4, 58) = 11

IPOS(5, 1: 4) =  (/ 6, 8, 2, 4/)
IF (LTempVerif) IPOS(5,  7) = 12
IPOS(5, 29) = 10

IPOS(6, 3: 4) =  (/ 3, 5/)
IPOS(7, 9) =  6
IPOS(7,56:57) =  (/ 4, 4/)
IPOS(7,119) =  8

IDEM(0,0:2)    =  (/ 0, 1, 2/)
IDEM(1,0:2)    =  (/ 1, 1, 2/)
IDEM(2,0:2)    =  (/ 2, 2, 2/)

IF (LHOOK) CALL DR_HOOK('FCQODB_INIT_1',1,ZHOOK_HANDLE)
END SUBROUTINE fcqodb_init_1
