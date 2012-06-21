SUBROUTINE CRR1CBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,&
                     &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
                     &PBODYE  ,KBODYE  ,KBODYEL ,&
                     &KBODYEFL,KBODYERL,KBODYETL,&
                     &KDATEV2                                     )

!**** SUBROUTINE CRR1CBODE - BODY ENTRY (1C LEVEL/GEOS RADIANCE
!                            DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR 1C LEVEL/GEOS RADIANCE
!     DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRR1CBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
!                       PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                       PBODYE  ,KBODYE  ,KBODYEL ,
!                       KBODYEFL,KBODYERL,KBODYETL,
!                       KDATEV2                                     )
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

!        CRR1CBODE IS CALLED BY SUBROUTINE RAD1CBE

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
USE YOMCOCTP , ONLY : NSATEM   ,NGTHRB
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

!        1.             CREATE A BODY ENTRY (1C LEVEL/GEOS RADIANCE
!                       -------------------------------------------
!                       DEPENDENT PART)
!                       ---------------


!*          1.1         GET A BODY ENTRY POSITION

IPOS = KBODYEFL + KBODYERL

!*          1.2         LEVEL 1C/GEOS RADIANCE

IF(KOBTYP == NSATEM.AND.KCDTYP == NGTHRB     )       THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRR1CBODE'')')
  WRITE(NOUT,'('' OBS./CODE TYPE NOT TOVS'')')
  WRITE(NOUT,'('' OBS. TYPE: '',I10)') KOBTYP
  WRITE(NOUT,'('' CODE TYPE: '',I10)') KCDTYP
  CALL ABOR1('SUBROUTINE CRR1CBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRR1CBODE
