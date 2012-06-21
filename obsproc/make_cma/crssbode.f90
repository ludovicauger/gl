      SUBROUTINE CRSSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
     &                    PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
     &                    PBODYE  ,KBODYE  ,KBODYEL ,
     &                    KBODYEFL,KBODYERL,KBODYETL,
     &                    KDATEV2 ,PCHCEFR ,PCHBAWI ,PANTPO           )

!**** SUBROUTINE CRSSBODE - BODY ENTRY (SSMI/TRMM DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SSMI/TRMM DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
!                      PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                      PBODYE  ,KBODYE  ,KBODYEL ,
!                      KBODYEFL,KBODYERL,KBODYETL,
!                      KDATEV2 ,PCHCEFR ,PCHBAWI ,PANTPO           )
!     WHERE:
!            KOBTYP  = OBS. TYPY
!            KCDTYP  = CODE TYPE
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
!            PCHCEFR = CHANNEL CENTRE FREQUENCY
!            PCHBAWI = CHANNEL BAND WIDTH
!            PANTPO  = ANTENNA POLARISATION

!        CRSSBODE IS CALLED BY SUBROUTINE SSMIBE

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
      USE YOMCOCTP , ONLY : NSATEM   ,NSSMI
      USE YOMCMBDY , ONLY : NCMDEV2  ,NCMSSCCF ,NCMSSCBW ,NCMSSANP
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!-----------------------------------------------------------------------

!*

!        1.             CREATE A BODY ENTRY (SSMI/TRMM DEPENDENT PART)
!                       ----------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION

      IPOS = KBODYEFL + KBODYERL

!*          1.2         SSMI/TRMM

      IF(KOBTYP.EQ.NSATEM.AND.
     &   KCDTYP.EQ.NSSMI      )      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

        KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.2.2       CHANNEL CENTRE FREQUENCY

        PBODYE(IPOS+NCMSSCCF                ) = PCHCEFR

!*          1.2.3       CHANNEL BAND WIDTH

        PBODYE(IPOS+NCMSSCBW                ) = PCHBAWI

!*          1.2.4       ANTENNA POLARISATION

        PBODYE(IPOS+NCMSSANP                ) = PANTPO

!*          1.3         UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRSSBODE'')')
        WRITE(NOUT,'('' OBS./CODE TYPE NOT SSMI/TRMM'')')
        WRITE(NOUT,'('' OBS. TYPE: '',I10)') KOBTYP
        WRITE(NOUT,'('' CODE TYPE: '',I10)') KCDTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CRSSBODE
