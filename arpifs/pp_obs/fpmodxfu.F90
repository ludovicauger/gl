SUBROUTINE FPMODXFU


#include "tsmbkind.h"

USE YOMAFN   , ONLY : GFP_XLSP ,GFP_XCP  ,GFP_XLSS ,GFP_XCSF
USE YOMFPC   , ONLY : C1FPXFU
USE YOMXFU   , ONLY : NFDXFU
USE YOMXFUB  , ONLY : XFUBUF
USE PTRXFU   , ONLY : MXPLCL   ,MXPLSL   ,MXPLCN   ,MXPLSN

#ifdef DOC

!**** *FPMODXFU*  - Preliminary modification of instantaneous fluxes 
!                   for Post-Processing
!     PURPOSE.
!     --------
!        To prepare input fields before horizontal interpolations

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODXFU*

!        EXPLICIT ARGUMENTS
!        --------------------
!           None

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-08-06
!        R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M :: IFLDPTR(NFDXFU)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLD



!*    1. FIND FIELDS TO MODIFY 
!        ---------------------

IFLD=0
IF (INDEX(C1FPXFU,GFP_XLSP%CLNAME) /= 0) THEN   ! Large scale rain
  IFLD=IFLD+1
  IFLDPTR(IFLD)=MXPLSL
ENDIF
IF (INDEX(C1FPXFU,GFP_XCP%CLNAME) /= 0) THEN    ! Convective rain
  IFLD=IFLD+1
  IFLDPTR(IFLD)=MXPLCL
ENDIF
IF (INDEX(C1FPXFU,GFP_XLSS%CLNAME) /= 0) THEN   ! Large Scale Snow fall
  IFLD=IFLD+1
  IFLDPTR(IFLD)=MXPLSN
ENDIF
IF (INDEX(C1FPXFU,GFP_XCSF%CLNAME) /= 0) THEN   ! Convective  Snow fall
  IFLD=IFLD+1
  IFLDPTR(IFLD)=MXPLCN
ENDIF

!*    2. MODIFY FIELDS 
!        -------------

IF (IFLD > 0) THEN
  CALL FPMODPREC(IFLD,XFUBUF,IFLDPTR)
ENDIF


RETURN
END SUBROUTINE FPMODXFU
