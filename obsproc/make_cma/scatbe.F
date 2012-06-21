      SUBROUTINE SCATBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
     &                  PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &                  PBODYE  ,KBODYE  ,KBODYEL ,
     &                  KBODYEFL,KBODYERL,KBODYETL,
     &                  KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
     &                  PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG   ,
     &                  KDATEV2 ,
     &                  PBEAZAN ,PBEINAN ,PKP     ,
     &                  PINREFS ,PINRESS ,PDIRSKIL                   )

!**** SUBROUTINE SCATBE - CREATE SCAT. BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE SCAT. BODY ENTRYETERS

!**   INTERFACE
!     ---------

!        CALL SCATBE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
!                    PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                    PBODYE  ,KBODYE  ,KBODYEL ,
!                    KBODYEFL,KBODYERL,KBODYETL,
!                    KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
!                    PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG   ,
!                    KDATEV2 ,
!                    PBEAZAN ,PBEINAN ,PKP     ,
!                    PINREFS ,PINRESS ,PDIRSKIL                   )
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
!            PBEAZAN = BEAM AZIMUTH ANGLE
!            PBEINAN = BEAM INCIDENCE ANGLE
!            PKP     = Kp (NOISE FIGURE)
!            PINREFS = INVERSION RESIDUAL OF FIRST SOLUTION
!            PINRESS = INVERSION RESIDUAL OF SECOND SOLUTION
!            PDIRSKIL= DIRECTIONAL SKILL

!        SCATBE IS CALLED BY SUBROUTINE SCATSIN

!     METHOD
!     ------

!        FIRST OPEN UP BODY ENTRY AND THEN FILL UP APPROPIRIATE WORDS.


!     EXTERNALS
!     ---------

!        GETBODY  - GET CMA BODY ENTRY
!        CRECBODE - CREACTE COMMON (FIXED, RUN DEP. PARTS) BODY ENTRY
!        CRSCBODE - CREACTE SCAT.  (FIXED, RUN DEP. PART) BODY ENTRY
!        ADDBODY  - ADD BODY ENTRY TO REPORT
!        BODYST   - ACCOUNT FOR NEW BODY ENTRY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.             SCATTEROMETER BODY ENTRY CREATION
!                       ---------------------------------


!*          1.1         GET A BODY ENTRY FILLED UP WITH DEFAULT
!                       VALUES WHICH ARE EITHER MISSING (REAL OR
!                       INTEGER) INDICATORS OR ZEROS

      CALL GETBODY(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,
     &             KBODYE  ,PBODYE  ,
     &             KBODYEFL,KBODYERL,KBODYETL,KBODYEL  )

!*          1.2         COMMON PART (FIXED AND RUN DEPENDENT)

      CALL CRECBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
     &              PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &              PBODYE  ,KBODYE  ,KBODYEL ,
     &              KBODYEFL,KBODYERL,KBODYETL,  
     &              KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL    ,
     &              PVOERR  ,PVPERR  ,PVFERR  ,KREFFL  ,KVFLG    )

!*          1.3         SCATTEROMETER PART

      CALL CRSCBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
     &              PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &              PBODYE  ,KBODYE  ,KBODYEL ,
     &              KBODYEFL,KBODYERL,KBODYETL,  
     &              KDATEV2 ,
     &              PBEAZAN ,PBEINAN ,PKP     ,
     &              PINREFS ,PINRESS ,PDIRSKIL                   )

!*          1.4         ADD BODY ENTRY TO THE REPORTS ARRAY AND
!                       ACCOUNT FOR A NEW BODY ENTRY

      CALL ADDBODY(PREPORT,KREPORT,KREPLEN,PBODYE,KBODYE,KBODYEL)
      CALL BODYST (KNOBDYE,KREPLEN,KBODYEL)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SCATBE
