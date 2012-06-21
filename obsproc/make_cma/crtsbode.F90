SUBROUTINE CRTSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,&
                    &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
                    &PBODYE  ,KBODYE  ,KBODYEL ,&
                    &KBODYEFL,KBODYERL,KBODYETL,&
                    &KDATEV2                                     )

!**** SUBROUTINE CRTSBODE - BODY ENTRY (SATEM/TOVS DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SATEM/TOVS DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRTSBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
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

!        CRTSBODE IS CALLED BY SUBROUTINES: PWCTSIN

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
USE YOMCOCTP , ONLY : NSATEM   ,NGTHR1   ,NGTHR2
USE YOMCMBDY , ONLY : NCMDEV2
USE YOMIOD   , ONLY : NOUT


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
INTEGER(KIND=JPIM) :: KNOBDYE
INTEGER(KIND=JPIM) :: KOBSQNO
INTEGER(KIND=JPIM) :: KOBTYP
INTEGER(KIND=JPIM) :: KREPLEN

REAL(KIND=JPRB) ::PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IPOS


!-----------------------------------------------------------------------

!*

!        1.             CREATE A BODY ENTRY (SATEM/TOVS DEPENDENT PART)
!                       -----------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION

IPOS = KBODYEFL + KBODYERL

!*          1.2         SATEM

IF(KOBTYP == NSATEM)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.2.2       RADIANCE

  IF(KCDTYP == NGTHR2.OR.KCDTYP == NGTHR1    )  THEN

!*          1.2.2.1     TO BE FILLED AT RUN TIME


!*          1.2.3       NON RADIANCE

  ELSE

!*          1.2.3.1     NOTHING YET

  ENDIF

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRTSBODE'')')
  WRITE(NOUT,'('' OBS. TYPE NOT SATEM/TOVS:'',I10)') KOBTYP
  CALL ABOR1('SUBROUTINE CRTSBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRTSBODE
