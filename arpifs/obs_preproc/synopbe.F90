SUBROUTINE SYNOPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                  &KPOINT  ,&
                  &KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,&
                  &PVOERR  ,PVPERR  ,PVFERR  ,PVRERR  ,&
                  &PVFGERR ,PVFGCC1 ,PVFGCC2 ,&
                  &PVFGDEP ,PVANDEP ,&
                  &KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL  ,&
                  &KPRESCD                                       )

!**** SUBROUTINE SYNOPBE - CREATE SYNOP BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE SYNOP BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL SYNOPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                     KPOINT  ,
!                     KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
!                     PVOERR  ,PVPERR  ,PVFERR  ,PVRERR  ,
!                     PVFGERR ,PVFGCC1 ,PVFGCC2 ,
!                     PVFGDEP ,PVANDEP ,
!                     KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL  ,
!                     KPRESCD                                      )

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
!            PVFERR  = BSERVED VALUE FINAL ERROR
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
!            KPRESCD = PRESSURE CODE

!        SYNOPBE IS CALLED BY SUBROUTINE SYNOPIN

!     METHOD
!     ------

!        FIRST OPEN UP BODY ENTRY AND THEN FILL UP APPROPRIATE WORDS.


!     EXTERNALS
!     ---------

!        CRECBODE - CREATE COMMON (FIXED, RUN DEP. PARTS) BODY ENTRY
!        CRSYBODE - CREATE SYNOP DEP. PART BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KVERC
INTEGER_M :: KVFLG
INTEGER_M :: KVNM
INTEGER_M :: KPOINT
INTEGER_M :: KPRESCD
INTEGER_M :: KVSTAT  ,KVEV1   ,KVEV2   ,KVRDBFL ,KVANFL

!     DUMMY REAL SCALARS
REAL_B :: PREFV1
REAL_B :: PREFV2
REAL_B :: PVAL
REAL_B :: PVFERR, PVOERR, PVPERR, PVRERR
REAL_B :: PVFGERR ,PVFGCC1 ,PVFGCC2
REAL_B :: PVFGDEP ,PVANDEP


LOGICAL LLRETURN


!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             SYNOP BODY ENTRY CREATION
!                       -------------------------


!*          1.1         GENERAL OBSERVATION BODY ENTRY UPDATE/CREATION

LLRETURN = .TRUE.
CALL FILFBDE(KPOINT  ,&
             &KVNM   ,KVERC  ,PREFV1 ,PREFV2 ,PVAL  ,&
             &PVFERR ,PVOERR ,PVRERR ,PVPERR ,&
             &PVFGERR,PVFGCC1,PVFGCC2,&
             &PVANDEP,PVFGDEP,&
             &KVSTAT ,KVEV1  ,KVEV2  ,KVRDBFL,KVANFL,&
             &LLRETURN                                )
IF( .NOT. LLRETURN ) THEN
  CALL ABOR1(' SYNOPBE : ')
ENDIF

!*          1.2         SYNOP SPECIFIC BODY ENTRY UPDATE/CREATION

!*          1.2.2       PRESSURE CODE

MOBODY(KPOINT,MDBSYPC) = KPRESCD
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SYNOPBE
