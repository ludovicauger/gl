      SUBROUTINE CRPABODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
     &                    PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &                    PBODYE  ,KBODYE  ,KBODYEL ,
     &                    KBODYEFL,KBODYERL,KBODYETL,
     &                    KDATEV2                                     )

!**** SUBROUTINE CRPABODE - BODY ENTRY (PAOB DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR PAOB DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRPABODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
!                      PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                      PBODYE  ,KBODYE  ,KBODYEL ,
!                      KBODYEFL,KBODYERL,KBODYETL,
!                      KDATEV2                                     )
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
!            KBODYERL= BODY ENTRY RUN DEPENDENT PART LEN.
!            KBODYETL= BODY ENTRY TYPE DEPENDENT PART LEN.
!            KDATEV2 = DATUM EVENTS (PART 2)

!        CRPABODE IS CALLED BY SUBROUTINE PAOBBE

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
      USE YOMCOCTP , ONLY : NPAOB
      USE YOMCMBDY , ONLY : NCMDEV2
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!-----------------------------------------------------------------------

!*

!        1.             CREATE A BODY ENTRY (PAOB DEPENDENT PART)
!                       -----------------------------------------


!*          1.1         GET A BODY ENTRY POSITION

      IPOS = KBODYEFL + KBODYERL

!*          1.2         PAOB

      IF(KOBTYP.EQ.NPAOB )      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

        KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.3         UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRPABODE'')')
        WRITE(NOUT,'('' OBS. TYPE NOT PAOB:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CRPABODE
