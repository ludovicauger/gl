SUBROUTINE SYNOPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,&
                   &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
                   &PBODYE  ,KBODYE  ,KBODYEL ,&
                   &KBODYEFL,KBODYERL,KBODYETL,&
                   &KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL ,&
                   &PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG,&
                   &KDATEV2 ,&
                   &KPRESCD                                   )

!**** SUBROUTINE SYNOPBE - CREATE SYNOP BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE SYNOP BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL SYNOPBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
!                     PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                     PBODYE  ,KBODYE  ,KBODYEL ,
!                     KBIDYEFL,KBODYERL,KBODYETL,
!                     KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
!                     PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG   ,
!                     KDATEV2 ,
!                     KPRESCD                                      )
!     WHERE:
!            KOBTYP  = CMA OBS. TYPE
!            KCDTYP  = CMA CODE TYPE
!            KOBSQNO = CMA OBS. TYPE SQ. NO.
!            KCDSQNO = CMA CODE TYPE SQ. NO.
!            KNOBDYE = BODY ENTRY NO.
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            KREPLEN = CMA REPORT'S LEN.
!            KHEADERL= CMA REPORT'S HEADER LEN.
!            PBODYE  = CMA REPORT'S BODY ENTRY
!            KBODYE  = CMA REPORT'S BODY ENTRY
!            KBODYEL = CMA REPORT'S BODY ENTRY LEN.
!            KBODYEFL= CMA REPORT'S BODY (FIXED PART) ENTRY LEN.
!            KBODYERL= CMA REPORT'S BODY (RUN DEP. PART) ENTRY LEN.
!            KBODYETL= CMA REPORT'S BODY (TYPE DEP. PART) ENTRY LEN.
!            KVNM    = VARIABLE NO.
!            KVERC   = VERTICAL COORDINATE IND.
!            PREFV1  = VERTICAL REFERENCE VALUE 1
!            PREFV2  = VERTICAL REFERENCE VALUE 2
!            PVAL    = OBSERVED VALUE
!            PVOERR  = OBSERVED VALUE OBS. ERROR
!            PVPERR  = OBSERVED VALUE PERSISTENCE ERROR
!            PVFERR  = BSERVED VALUE FINAL ERROR
!            KREFFL  = VERTICAL REFERENCE VALUE FLAG
!            KVFLG   = VARIABLE FLAG
!            KDATEV2 = DATUM EVENT (PART 2)
!            KPRESCD = PRESSURE CODE

!        SYNOPBE IS CALLED BY SUBROUTINES: SHIPSIN AND LANSUIN

!     METHOD
!     ------

!        FIRST OPEN UP BODY ENTRY AND THEN FILL UP APPROPIRIATE WORDS.


!     EXTERNALS
!     ---------

!        GETBODY  - GET CMA BODY ENTRY
!        CRECBODE - CREACTE COMMON (FIXED, RUN DEP. PARTS) BODY ENTRY
!        CRSYBODE - CREACTE SYNOP  DEPENDENT PART BODY ENTRY
!        ADDBODY  - ADD BODY ENTRY TO REPORT
!        BODYST   - ACCOUNT FOR NEW BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBODYEFL
INTEGER_M :: KBODYEL
INTEGER_M :: KBODYERL
INTEGER_M :: KBODYETL
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KDATEV2
INTEGER_M :: KHEADERL
INTEGER_M :: KNOBDYE
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP
INTEGER_M :: KPRESCD
INTEGER_M :: KREFFL
INTEGER_M :: KREPLEN
INTEGER_M :: KVERC
INTEGER_M :: KVFLG
INTEGER_M :: KVNM

!     DUMMY REAL SCALARS
REAL_B :: PREFV1
REAL_B :: PREFV2
REAL_B :: PVAL
REAL_B :: PVFERR
REAL_B :: PVOERR
REAL_B :: PVPERR

REAL_B ::PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

INTEGER_M ::KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL_B :: PCONF, PDD, PFF, PTARG

!     LOCAL INTEGER FUNCTIONS
INTEGER_M :: ICN2FL
INTEGER_M :: INSERT


!     LOCAL REAL FUNCTIONS
REAL_B :: FOEALFA
REAL_B :: FOEEWM
REAL_B :: UCOM
REAL_B :: VCOM



!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             SYNOP BODY ENTRY CREATION
!                       -------------------------


!*          1.1         GET A BODY ENTRY FILLED UP WITH DEFAULT
!                       VALUES WHICH ARE EITHER MISSING (REAL OR
!                       INTEGER) INDICATORS OR ZEROS

CALL GETBODY(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,&
             &KBODYE  ,PBODYE  ,&
             &KBODYEFL,KBODYERL,KBODYETL,KBODYEL  )

!*          1.2         COMMON PART (FIXED AND RUN DEPENDENT)

CALL CRECBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,&
              &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
              &PBODYE  ,KBODYE  ,KBODYEL ,&
              &KBODYEFL,KBODYERL,KBODYETL,  &
              &KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,&
              &PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG    )

!*          1.3         SYNOP PART

CALL CRSYBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,&
              &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
              &PBODYE  ,KBODYE  ,KBODYEL ,&
              &KBODYEFL,KBODYERL,KBODYETL,  &
              &KDATEV2 ,&
              &KPRESCD                                      )

!*          1.4         ADD BODY ENTRY TO THE REPORTS ARRAY AND
!                       ACCOUNT FOR A NEW BODY ENTRY

CALL ADDBODY(PREPORT,KREPORT,KREPLEN,PBODYE,KBODYE,KBODYEL)
CALL BODYST (KNOBDYE,KREPLEN,KBODYEL)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE SYNOPBE
