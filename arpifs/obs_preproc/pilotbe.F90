SUBROUTINE PILOTBE(KPOINT  ,&
 & KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,&
 & PVOERR  ,PVPERR  ,PVFERR  ,PVRERR  ,&
 & PVFGERR ,PVFGCC1 ,PVFGCC2 ,&
 & PVFGDEP ,PVANDEP ,&
 & KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL  ,&
 & KLEVID                                        )  

!**** SUBROUTINE PILOTBE - CREATE PILOT BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE PILOT BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL PILOTBE(KPOINT  ,
!                     KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
!                     PVOERR  ,PVPERR  ,PVFERR  ,PVRERR  ,
!                     PVFGERR ,PVFGCC1 ,PVFGCC2 ,
!                     PVFGDEP ,PVANDEP ,
!                     KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL  ,
!                     KLEVID                                       )
!     WHERE:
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
!            KLEVID  = LEVEL ID

!        PILOTBE IS CALLED BY SUBROUTINE PILOTIN

!     METHOD
!     ------

!        FIRST OPEN UP BODY ENTRY AND THEN FILL UP APPROPRIATE WORDS.

!     EXTERNALS
!     ---------

!       FILFBDE - CREATE COMMON BODY ENTRY

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB

IMPLICIT NONE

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
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEVID 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "filfbde.intfb.h"

!-----------------------------------------------------------------------
#include "openmp_obs.h"

!        1.             GENERAL OBSERVATION BODY ENTRY UPDATE/CREATION 
!                       ----------------------------------------------

IF (LHOOK) CALL DR_HOOK('PILOTBE',0,ZHOOK_HANDLE)
CALL FILFBDE(KPOINT  ,&
 & KVNM   ,KVERC  ,PREFV1 ,PREFV2 ,PVAL  ,&
 & PVFERR ,PVOERR ,PVRERR ,PVPERR ,&
 & PVFGERR,PVFGCC1,PVFGCC2,&
 & PVANDEP,PVFGDEP,&
 & KVSTAT ,KVEV1  ,KVEV2  ,KVRDBFL,KVANFL)  

!-----------------------------------------------------------------------

!        2.             PILOT SPECIFIC BODY ENTRY UPDATE/CREATION 
!                       -----------------------------------------

ROBODY(KPOINT,MDB_LEVEL_AT_CONV_BODY) = KLEVID

!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

IF (LHOOK) CALL DR_HOOK('PILOTBE',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE PILOTBE
