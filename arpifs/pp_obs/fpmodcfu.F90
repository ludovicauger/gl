SUBROUTINE FPMODCFU


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMAFN   , ONLY : CNCLSP   ,CNCCP    ,CNCLSS   ,CNCCSF
USE YOMFPC   , ONLY : C1FPCFU
USE YOMCFU   , ONLY : NFDCFU   ,LTFPLC   ,LTFPLS
USE YOMGFUB  , ONLY : GFUBUF
USE PTRGFU   , ONLY : MFPLCL   ,MFPLSL   ,MFPLCN   ,MFPLSN

#ifdef DOC

!**** *FPMODCFU*  - Preliminary modification of cumulated fluxes 
!                   for Post-Processing
!     PURPOSE.
!     --------
!        To prepare input fields before horizontal interpolations

!**   INTERFACE.
!     ----------
!       *CALL* *FPMODCFU*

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M :: IFLDPTR(NFDCFU)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLD



!*    1. FIND FIELDS TO MODIFY 
!        ---------------------

IFLD=0
IF (INDEX(C1FPCFU,CNCLSP) /= 0) THEN   ! Large scale rain
  IFLD=IFLD+1
  IF (LTFPLS)THEN
    IFLDPTR(IFLD)=NFLEVG+MFPLSL
  ELSE
    IFLDPTR(IFLD)=MFPLSL
  ENDIF
ENDIF
IF (INDEX(C1FPCFU,CNCCP) /= 0) THEN    ! Convective rain
  IFLD=IFLD+1
  IF (LTFPLC)THEN
    IFLDPTR(IFLD)=NFLEVG+MFPLCL
  ELSE
    IFLDPTR(IFLD)=MFPLCL
  ENDIF
ENDIF
IF (INDEX(C1FPCFU,CNCLSS) /= 0) THEN   ! Large Scale Snow fall
  IFLD=IFLD+1
  IF (LTFPLS)THEN
    IFLDPTR(IFLD)=NFLEVG+MFPLSN
  ELSE
    IFLDPTR(IFLD)=MFPLSN
  ENDIF
ENDIF
IF (INDEX(C1FPCFU,CNCCSF) /= 0) THEN   ! Convective  Snow fall
  IFLD=IFLD+1
  IF (LTFPLC)THEN
    IFLDPTR(IFLD)=NFLEVG+MFPLCN
  ELSE
    IFLDPTR(IFLD)=MFPLCN
  ENDIF
ENDIF

!*    2. MODIFY FIELDS 
!        -------------

IF (IFLD > 0) THEN
  CALL FPMODPREC(IFLD,GFUBUF,IFLDPTR)
ENDIF


RETURN
END SUBROUTINE FPMODCFU
