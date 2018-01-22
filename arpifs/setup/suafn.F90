SUBROUTINE SUAFN(LDNEWCL,YGFL,KSFXPRE_CNT,KFPCONF)

!**** *SUAFN*  - INITIALIZE ARPEGE FIELD DESCRIPTORS

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMAFN.

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFN*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KSFXPRE_CNT : number of 'PREP' fields for Surfex (if active)
!           KFPCONF : configuration of the post-processing :
!                     0 : vertical interpolation only (<CFPFMT='MODEL'>)
!                     1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!                     2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS. 

!     EXTERNALS.
!     ----------
!        Calls SUAFN1 and SUAFN2.
!        Is called by SU0YOMA.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 17-Aug-2016 No printouts if no Fullpos
!     ------------------------------------------------------------------

USE YOM_YGFL , ONLY : TYPE_GFLD
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULNAM
USE YOMAFN
USE YOMFPC   , ONLY : NFPSURFEX
USE YOMFPIOS , ONLY : CFPSFXFNAME

IMPLICIT NONE

LOGICAL            ,INTENT(IN) :: LDNEWCL
TYPE(TYPE_GFLD)    ,INTENT(IN) :: YGFL
INTEGER(KIND=JPIM), INTENT(OUT) :: KSFXPRE_CNT
INTEGER(KIND=JPIM), INTENT(IN) :: KFPCONF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "namafn.nam.h"

#include "posnam.intfb.h"
#include "sufpcsfx.h"
#include "suafn1.intfb.h"
#include "suafn2.intfb.h"
#include "suafn3.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUAFN',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF (NFPSURFEX >= 2) THEN
  CALL SUFPCSFX(CFPSFXFNAME,KSFXPRE_CNT)
ELSE
  KSFXPRE_CNT = 0
ENDIF

!*       1. SET DEFAULT VALUES
!           -------------------

CALL SUAFN1(LDNEWCL,YGFL,KFPCONF)

!*       2. READ NAMELIST
!           -------------

CALL POSNAM(NULNAM,'NAMAFN')
READ(NULNAM,NAMAFN)


!*       3. SET EQUIVALENCES
!           ----------------

CALL SUAFN2(KSFXPRE_CNT,KFPCONF)

!*       4. PRINT OUT FINAL VALUES
!           ----------------------

CALL SUAFN3(KSFXPRE_CNT)

IF (LHOOK) CALL DR_HOOK('SUAFN',1,ZHOOK_HANDLE)
END SUBROUTINE SUAFN
