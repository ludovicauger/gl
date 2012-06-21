      SUBROUTINE CRECBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
     &                    PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &                    PBODYE  ,KBODYE  ,KBODYEL ,
     &                    KBODYEFL,KBODYERL,KBODYETL,
     &                    KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL   ,
     &                    PVOERR  ,PVPERR  ,PVFERR  ,KPFLG   ,KVFLG   )

!**** SUBROUTINE CRECBODE - BODY ENTRY CREATION FOR A GIVEN LEVEL/PARAM.

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY (FOR FIXED AND RUN DEPENDENT PARTS)

!**   INTERFACE
!     ---------

!        CALL CRECBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
!                      PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                      PBODYE  ,KBODYE  ,KBODYEL ,
!                      KBODYEFL,KBODYERL,KBODYETL,
!                      KVNM    ,KVERC   ,PREFV1  ,PREFV2  ,PVAL   ,
!                      PVOERR  ,PVPERR  ,PVFERR  ,KPFLG   ,KVFLG   )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
!            KOBSQNO = OBS. TYPY SQ. NO.
!            KCDSQNO = CODE TYPE SQ. NO.
!            KNOBDYE = BODY ENTRY NO.
!            PREPORT = CMA REPORT
!            KREPORT = CMA REPORT
!            KREPLEN = REPORT'S LEN.
!            KHEADERL= REPORT'S HEADER LEN.
!            PBODYE  = BODY ENTRY ARRAY
!            KBODYE  = BODY ENTRY ARRAY
!            KBODYEL = BODY ENTRY LEN.
!            KBODYEFL= BODY ENTRY FIXED PART LEN.
!            KBODYERL= BODY ENTRY RUN DEPANDENT PART LEN.
!            KBODYETL= BODY ENTRY TYPE DEPENDENT PART LEN.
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


      USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
      USE YOMCMBDY , ONLY : NCMFLG   ,NCMDSTA  ,NCMDEV1  ,NCMOMN   ,
     &            NCMOMF   ,NCMRER   ,NCMFGE   ,NCMFGC1  ,NCMFGC2

#include "implic.h"
      REAL
     & PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!-----------------------------------------------------------------------

!*

!        1.             CREATE A BODY ENTRY (FIXED PART)
!                       --------------------------------


!*          1.1         SET PRESSURE (VERTICAL COORDINATE)/VARIABLE
!                       RDB FLAGS

      IPPVAFL = 0
      CALL PPVAFL(KPFLG,KVFLG,IPPVAFL)

!*          1.2         FILL UP FIXED BODY ENTRY PART

      INOBDYE = KNOBDYE + 1
      CALL FILFBDE(KBODYE,PBODYE,
     &             KVNM           ,
     &             KVERC          ,PREFV1         ,PREFV2,
     &             PVAL,
     &             PBODYE(NCMOMN ),PBODYE(NCMOMF ),
     &             PVFERR         ,PVOERR         ,PBODYE(NCMRER ),
     &             PVPERR         ,PBODYE(NCMFGE ),
     &             IPPVAFL        ,KBODYE(NCMFLG ),
     &             KBODYE(NCMDSTA),KBODYE(NCMDEV1),
     &             PBODYE(NCMFGC1),PBODYE(NCMFGC2),
     &             INOBDYE                                         )
!*
!-----------------------------------------------------------------------

!        2.             RUN TYPE DEPENDENT BODY ENTRY PART
!                       ----------------------------------

      IPOS = KBODYEFL

!*          2.1         NOTHING TO DO

!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CRECBODE
