SUBROUTINE CRRO3BODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,&
                    &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
                    &PBODYE  ,KBODYE  ,KBODYEL ,&
                    &KBODYEFL,KBODYERL,KBODYETL,&
                    &KDATEV2 ,PHEIG                               )

!**** SUBROUTINE CRRO3BODE - BODY ENTRY (RETRIEVED OZONE LAYERS DEPENDENT PART)

!        E. HOLM/D. VASILJEVIC     ECMWF     10/02/2000

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR RETRIEVED OZONE LAYERS DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRRO3BODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE,
!                      PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                      PBODYE  ,KBODYE  ,KBODYEL ,
!                      KBODYEFL,KBODYERL,KBODYETL,
!                      KDATEV2 ,PHEIG                               )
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
!            PHEIG   = (TANGENT) HEIGHT

!        CRRO3BODE IS CALLED BY SUBROUTINE REO3BE

!     METHOD
!     ------

!        SOME CMA BODY ENTRY INFO. ARE STORED AT THEIR PLACES.


!     EXTERNALS
!     ---------

!        ENDRUN   - ABNORMAL ERROR EXIT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXBEL   ,NMXCRL
USE YOMCMBDY , ONLY : NCMDEV2  ,NCMRO3HEI
USE YOMCOCTP , ONLY : NSTRO3
USE YOMIOD   , ONLY : NOUT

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
INTEGER_M :: KREPLEN

!     DUMMY REAL SCALARS
REAL_B :: PHEIG

REAL_B ::PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

INTEGER_M ::KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPOS


!-----------------------------------------------------------------------

!*

!        1. CREATE A BODY ENTRY (RETRIEVED OZONE LAYERS DEPENDENT PART)
!           -----------------------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION

IPOS = KBODYEFL + KBODYERL

!*          1.2         RETRIEVED OZONE LAYERS

IF(KCDTYP == NSTRO3)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.2.2       (TANGENT) HEIGHT

  PBODYE(IPOS+NCMRO3HEI) = PHEIG

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRRO3BODE'')')
  WRITE(NOUT,'('' OBS. TYPE NOT RETRIEVED OZONE LAYERS:'',I10)') KCDTYP
  CALL ABOR1('SUBROUTINE CRRO3BODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRRO3BODE
