SUBROUTINE SSMIBE (KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
 & KPOINT  ,&
 & KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,&
 & PVOERR  ,PVPERR  ,PVFERR  ,PVRERR  ,&
 & PVFGERR ,PVFGCC1 ,PVFGCC2 ,&
 & PVFGDEP ,PVANDEP ,&
 & KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL  ,&
 & PCHCEFR ,PCHBAWI ,PANTPO  ,PRADCOST,PRADDEP   )  

!**** SUBROUTINE SSMIBE  - CREATE SSMI BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE SSMI BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL SSMIBE (KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                     KPOINT  ,
!                     KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
!                     PVOERR  ,PVPERR  ,PVFERR  ,PVRERR  ,
!                     PVFGERR ,PVFGCC1 ,PVFGCC2 ,
!                     PVFGDEP ,PVANDEP ,
!                     KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL  ,
!                     PCHCEFR ,PCHBAWI ,PANTPO  PRADCOST,PRADDEP   )
!     WHERE:
!            KOBTYP  = CMA OBS. TYPE
!            KCDTYP  = CMA CODE TYPE
!            KOBSQNO = CMA OBS. TYPE SQ. NO.
!            KCDSQNO = CMA CODE TYPE SQ. NO.
!            KPOINT  = REPORT'S BODY
!            KVNM    = VARIABLE NO.
!            KVERC   = VERTICAL COORDINATE IND.
!            PREFV1  = VERTICAL REFERENCE VALUE 1
!            PREFV2  = VERTICAL REFERENCE VALUE 2
!            PVAL    = OBSERVED VALUE
!            PVOERR  = OBSERVED VALUE OBS. ERROR
!            PVPERR  = OBSERVED VALUE PERSISTENCE ERROR
!            PVFERR  = OBSERVED VALUE FINAL ERROR
!            PVRERR  = OBSERVED VALUE REPRESENTATIVNESS ERROR
!            PVFGERR = FG ERROR
!            PVFGCC1 = FG CHECK CONSTANT 1
!            PVFGCC2 = FG CHECK CONSTANT 2
!            PVFGDEP = FG DEPARTURE
!            PVANDEP = ANALYSIS DEPARTURE
!            KVSTAT  = VARIABLE STATUS
!            KVEV1   = VARIABLE EVENTS 1
!            KVEV2   = VARIABLE EVENTS 2
!            KVRDBFL = VARIABLE RDB FLAGS
!            KVANFL  = VARIABLE ANALYSIS FLAGS
!            PCHCEFR = FREQUENCY
!            PCHBAWI = BANDWIDTH
!            PANTPO  = POLARISATION
!            PRADCOST= 1DVAR RADIANCE COST
!            PRADDEP = RADIANCE DEPARTURE

!        SSMIBE  IS CALLED BY SUBROUTINE SSMIIN

!     METHOD
!     ------

!        FIRST OPEN UP BODY ENTRY AND THEN FILL UP APPROPRIATE WORDS.

!     EXTERNALS
!     ---------

!        FILFBDE  - CREATE COMMON BODY ENTRY

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KOBTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCDTYP ! Argument NOT used
INTEGER(KIND=JPIM)               :: KOBSQNO ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCDSQNO ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOINT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVNM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVERC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFV1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFV2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVAL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVOERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVPERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVFERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVFGERR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVFGCC1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVFGCC2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVFGDEP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVANDEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVSTAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVEV1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVEV2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVRDBFL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVANFL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCHCEFR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCHBAWI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PANTPO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRADCOST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRADDEP 
LOGICAL :: LLRETURN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "filfbde.intfb.h"

!-----------------------------------------------------------------------
#include "openmp_obs.h"

!        1.             GENERAL OBSERVATION BODY ENTRY UPDATE/CREATION 
!                       ----------------------------------------------

IF (LHOOK) CALL DR_HOOK('SSMIBE',0,ZHOOK_HANDLE)
LLRETURN = .TRUE.
CALL FILFBDE(KPOINT  ,&
 & KVNM   ,KVERC  ,PREFV1 ,PREFV2 ,PVAL  ,&
 & PVFERR ,PVOERR ,PVRERR ,PVPERR ,&
 & PVFGERR,PVFGCC1,PVFGCC2,&
 & PVANDEP,PVFGDEP,&
 & KVSTAT ,KVEV1  ,KVEV2  ,KVRDBFL,KVANFL,&
 & LLRETURN                                )  
IF( .NOT. LLRETURN ) THEN
  CALL ABOR1(' SSMIBE  : ')
ENDIF

!-----------------------------------------------------------------------

!        2.             SSMI SPECIFIC BODY ENTRY UPDATE/CREATION 
!                       ----------------------------------------

!*          2.1         FREQUENCY

SATBODY(KPOINT,MDBSSCCF) = PCHCEFR

!*          2.2         BANDWIDTH

SATBODY(KPOINT,MDBSSCBW)= PCHBAWI

!*          2.3         POLARISATION

SATBODY(KPOINT,MDBSSANP)= PANTPO

!*          2.4         1D VAR RADIANCE COST

SATBODY(KPOINT,MDBS1DVC)= PRADCOST

!*          2.5         RADIANCE DEPARTURE

!==SATBODY(KPOINT,MDBSSRDE)= PRADDEP

!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

IF (LHOOK) CALL DR_HOOK('SSMIBE',1,ZHOOK_HANDLE)
END SUBROUTINE SSMIBE
