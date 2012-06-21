SUBROUTINE CRECBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
                   &KPOINT  ,&
                   &KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL   ,&
                   &PVOERR  ,PVPERR  ,PVFERR  ,KPFLG   ,KVFLG  ,&
                   &LDRETURN                                     )

!**** SUBROUTINE CRECBODE - BODY ENTRY CREATION FOR A GIVEN LEVEL/PARAM.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY (FOR FIXED AND RUN DEPENDENT PARTS)

!**   INTERFACE
!     ---------

!        CALL CRECBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
!                      KPOINT  ,
!                      KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL   ,
!                      PVOERR  ,PVPERR  ,PVFERR  ,KPFLG   ,KVFLG   )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KPOINT  = REPORT'S POINTER
!            KVNM    = VARIABLE NO.
!            KVERC   = VERTICAL COORDINATE
!            PREFV1  = VERTICAL REFERENCE VALUE 1
!            PREFV2  = VERTICAL REFERENCE VALUE 2
!            PVAL    = OBSERVED VALUE
!            PVOERR  = OBSERVED VALUE OBS. ERROR
!            PVPERR  = OBSERVED VALUE PERSISTENCE ERROR
!            PVFERR  = OBSERVED VALUE FINAL ERROR
!            KPFLG   = VERTICAL REFERENCE VALUE FLAG
!            KVFLG   = VARIABLE FLAG

!        CRECBODE IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.


!     EXTERNALS
!     ---------

!        FILFBDE  - FILL UP FIXED PART OF CMA BODY ENTRY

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
INTEGER_M :: KPFLG
INTEGER_M :: KVERC
INTEGER_M :: KVFLG
INTEGER_M :: KVNM
INTEGER_M :: KPOINT

!     DUMMY REAL SCALARS
REAL_B :: PREFV1
REAL_B :: PREFV2
REAL_B :: PVAL
REAL_B :: PVFERR
REAL_B :: PVOERR
REAL_B :: PVPERR

LOGICAL LDRETURN


!-----------------------------------------------------------------------


!     LOCAL INTEGER SCALARS
INTEGER_M :: IPPVAFL


!-----------------------------------------------------------------------
#include "openmp_obs.h"

!*

!        1.             CREATE A BODY ENTRY (FIXED PART)
!                       --------------------------------


!*          1.1         SET PRESSURE (VERTICAL COORDINATE)/VARIABLE
!                       RDB FLAGS

IPPVAFL = 0
CALL PPVAFL(KPFLG,KVFLG,IPPVAFL)

!*          1.2         FILL UP FIXED BODY ENTRY PART

CALL FILFBDE(KPOINT          ,&
             &KVNM           ,&
             &KVERC          ,PREFV1         ,PREFV2,&
             &PVAL           ,&
             &ROBODY(KPOINT,MDBOMN ),ROBODY(KPOINT,MDBOMF ),&
             &PVFERR         ,PVOERR         ,ROBODY(KPOINT,MDBRER ),&
             &PVPERR         ,ROBODY(KPOINT,MDBFGE ),&
             &IPPVAFL        ,MOBODY(KPOINT,MDBFLG ),&
             &MOBODY(KPOINT,MDBDSTA),MOBODY(KPOINT,MDBDEV1),&
             &ROBODY(KPOINT,MDBFGC1),ROBODY(KPOINT,MDBFGC2),&
             &LDRETURN                                        )
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE CRECBODE
