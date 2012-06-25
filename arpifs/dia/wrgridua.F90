SUBROUTINE WRGRIDUA(KNUMER)

!**** *WRGRIDUA*  - Write out grid-point fields (GFL) to FA file

!     Purpose.
!     --------
!        To write out grid-point fields (GFL) to FA file           

!**   Interface.
!     ----------
!        *CALL* *WRGRIDUA*

!        Explicit arguments :  
!        ------------------

!        KFILE : an indicator for which  file is to be read         

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Revised data flow in IFS/Arpege (By Mats Hamrud)
!        Arpege/Aladin files package (J. Clochard, R. El Khatib, D. Paradis)

!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 01-03-21 S. Ivatek-Sahdan
!        02-09-30 P. Smolikova - interface to INI2SCAN2M for d4 in NH
!        R. El Khatib 03-08-06 gfl.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Marguinaud  14-Jan-2011 Use WRGRIDUA_MOD
!------------------------------------------------------------------------------

USE PARKIND1    , ONLY : JPIM     ,JPRB
USE YOMHOOK     , ONLY : LHOOK,   DR_HOOK
USE YOMGEM      , ONLY : NGPTOT
USE WRGRIDUA_MOD, ONLY : WRGRIDUA_COUNT, WRGRIDUA_SELECT


IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: KNUMER 

REAL (KIND=JPRB),    ALLOCATABLE :: ZREAL (:,:)       ! data fields to be written to file
CHARACTER (LEN=8),   ALLOCATABLE :: CLPREF(:)         ! fields name prefix
CHARACTER (LEN=16),  ALLOCATABLE :: CLSUFF(:)         ! fields name suffix
INTEGER (KIND=JPIM), ALLOCATABLE :: ILEV(:)           ! fields levels

INTEGER (KIND=JPIM) :: IFNUM, IFCUR

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrgp2fa.intfb.h"

!------------------------------------------------------------------------------

!        1.    SETUP DESCRIPTORS ARRAYS
!              ------------------------

IF (LHOOK) CALL DR_HOOK('WRGRIDUA',0,ZHOOK_HANDLE)

IFNUM = 0
CALL WRGRIDUA_COUNT (IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (ZREAL (NGPTOT, IFNUM), CLPREF (IFNUM), CLSUFF (IFNUM), ILEV (IFNUM))

  IFCUR = 0
  CALL WRGRIDUA_SELECT (ZREAL, CLPREF, CLSUFF, ILEV, IFCUR)

  CALL WRGP2FA (ZREAL, CLPREF, ILEV, CLSUFF, IFNUM, KNUMER)

  DEALLOCATE (ZREAL, CLPREF, CLSUFF, ILEV)

ENDIF

IF (LHOOK) CALL DR_HOOK('WRGRIDUA',1,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

END SUBROUTINE WRGRIDUA


