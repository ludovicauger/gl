SUBROUTINE PILOTBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,&
                   &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
                   &PBODYE  ,KBODYE  ,KBODYEL ,&
                   &KBODYEFL,KBODYERL,KBODYETL,&
                   &KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,&
                   &PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG   ,&
                   &KDATEV2 ,&
                   &KLEVID                                       )

!**** SUBROUTINE PILOTBE - CREATE PILOT BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE PILOT BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL PILOTBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
!                     PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                     PBODYE  ,KBODYE  ,KBODYEL ,
!                     KBODYEFL,KBODYERL,KBODYETL,
!                     KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
!                     PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG   ,
!                     KDATEV2 ,
!                     KLEVID                                       )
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
!            KLEVID  = LEVEL ID

!        PILOTBE IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        FIRST OPEN UP BODY ENTRY AND THEN FILL UP APPROPIRIATE WORDS.


!     EXTERNALS
!     ---------

!        GETBODY  - GET CMA BODY ENTRY
!        CRECBODE - CREACTE COMMON (FIXED, RUN DEP. PARTS) BODY ENTRY
!        CRPIBODE - CREACTE PILOT DEPENDENT PART BODY ENTRY
!        ADDBODY  - ADD BODY ENTRY TO REPORT
!        BODYST   - ACCOUNT FOR NEW BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,&
            &R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,&
            &EPSMAC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBODYEFL
INTEGER(KIND=JPIM) :: KBODYEL
INTEGER(KIND=JPIM) :: KBODYERL
INTEGER(KIND=JPIM) :: KBODYETL
INTEGER(KIND=JPIM) :: KCDSQNO
INTEGER(KIND=JPIM) :: KCDTYP
INTEGER(KIND=JPIM) :: KDATEV2
INTEGER(KIND=JPIM) :: KHEADERL
INTEGER(KIND=JPIM) :: KLEVID
INTEGER(KIND=JPIM) :: KNOBDYE
INTEGER(KIND=JPIM) :: KOBSQNO
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KREFFL
INTEGER(KIND=JPIM) :: KREPLEN
INTEGER(KIND=JPIM) :: KVERC
INTEGER(KIND=JPIM) :: KVFLG
INTEGER(KIND=JPIM) :: KVNM

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PREFV1
REAL(KIND=JPRB) :: PREFV2
REAL(KIND=JPRB) :: PVAL
REAL(KIND=JPRB) :: PVFERR
REAL(KIND=JPRB) :: PVOERR
REAL(KIND=JPRB) :: PVPERR

REAL(KIND=JPRB) ::PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: KBP, KVAL, KVAR

!     LOCAL REAL SCALARS
REAL(KIND=JPRB) :: PCONF, PDD, PFF, PTARG






!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             PILOT BODY ENTRY CREATION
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

!*          1.3         PILOT PART

CALL CRPIBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,&
              &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
              &PBODYE  ,KBODYE  ,KBODYEL ,&
              &KBODYEFL,KBODYERL,KBODYETL,  &
              &KDATEV2 ,&
              &KLEVID                                       )

!*          1.4         ADD BODY ENTRY TO THE REPORTS ARRAY AND
!                       ACCOUNT FOR A NEW BODY ENTRY

CALL ADDBODY(PREPORT,KREPORT,KREPLEN,PBODYE,KBODYE,KBODYEL)
CALL BODYST (KNOBDYE,KREPLEN,KBODYEL)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE PILOTBE
