      SUBROUTINE CRSYBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
     &                    PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &                    PBODYE  ,KBODYE  ,KBODYEL ,
     &                    KBODYEFL,KBODYERL,KBODYETL,
     &                    KDATEV2 ,
     &                    KPRESCD                                     )

!**** SUBROUTINE CRSYBODE - BODY ENTRY (SYNOP DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SYNOP DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSYBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
!                      PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                      PBODYE  ,KBODYE  ,KBODYEL ,
!                      KBODYEFL,KBODYERL,KBODYETL,
!                      KDATEV2 ,
!                      KPRESCD                                     )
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
!            KPRESCD = PRESSURE CODE

!        CRSYBODE IS CALLED BY SUBROUTINE SYNOPBE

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
      USE YOMCOCTP , ONLY : NSYNOP
      USE YOMCMBDY , ONLY : NCMDEV2  ,NCMSYPC
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!-----------------------------------------------------------------------

!*

!        1.             CREATE A BODY ENTRY (SYNOP DEPENDENT PART)
!                       ------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION

      IPOS = KBODYEFL + KBODYERL

!*          1.2         SYNOP

      IF(KOBTYP.EQ.NSYNOP)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

        KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.2.2       PRESSURE CODE

        KBODYE(IPOS+NCMSYPC) = KPRESCD

!*          1.3         UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRSYBODE'')')
        WRITE(NOUT,'('' OBS. TYPE NOT SYNOP:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CRSYBODE
