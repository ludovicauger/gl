SUBROUTINE CRSCBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,&
                    &PREPORT ,KREPORT ,KREPLEN ,KHEADERL,&
                    &PBODYE  ,KBODYE  ,KBODYEL ,&
                    &KBODYEFL,KBODYERL,KBODYETL,&
                    &KDATEV2 ,&
                    &PBEAZAN ,PBEINAN ,PKP     ,&
                    &PINREFS ,PINRESS ,PDIRSK                     )

!**** SUBROUTINE CRSCBODE - BODY ENTRY (SCAT. DEPENDENT PART)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CREATE A CMA BODY ENTRY FOR SCAT. DEPENDENT PART

!**   INTERFACE
!     ---------

!        CALL CRSCBODE(KOBTYP  ,KCDTYP  ,KOBSQNO ,KCDSQNO ,KNOBDYE ,
!                      PREPORT ,KREPORT ,KREPLEN ,KHEADERL,
!                      PBODYE  ,KBODYE  ,KBODYEL ,
!                      KBODYEFL,KBODYERL,KBODYETL,
!                      KDATEV2 ,
!                      PBEAZAN ,PBEINAN ,PKP     ,
!                      PINREFS ,PINRESS ,PDIRSK                     )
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
!            PBEAZAN = BEAM AZIMUTH ANGLE
!            PBEINAN = BEAM INCIDENCE ANGLE
!            PKP     = Kp (NOISE FIGURE)
!            PINREFS = INVERSION RESIDUAL OF FIRST SOLUTION
!            PINRESS = INVERSION RESIDUAL OF SECOND SOLUTION
!            PDIRSK  = DIRECTIONAL SKILL

!        CRSCBODE IS CALLED BY SUBROUTINE SCATBE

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
USE YOMCOCTP , ONLY : NSCATT
USE YOMCMBDY , ONLY : NCMDEV2  ,NCMSCBAA ,NCMSCBIA ,NCMSCKP  ,&
            &NCMSCIRF ,NCMSCIRS ,NCMSCDIS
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
REAL_B :: PBEAZAN
REAL_B :: PBEINAN
REAL_B :: PDIRSK
REAL_B :: PINREFS
REAL_B :: PINRESS
REAL_B :: PKP

REAL_B ::PREPORT(NMXCRL)   ,   PBODYE (NMXBEL)

!-----------------------------------------------------------------------

INTEGER_M ::KREPORT(NMXCRL)   ,   KBODYE (NMXBEL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IPOS


!-----------------------------------------------------------------------

!*

!        1.             CREATE A BODY ENTRY (SCAT. DEPENDENT PART)
!                       ------------------------------------------


!*          1.1         GET A BODY ENTRY POSITION

IPOS = KBODYEFL + KBODYERL

!*          1.2         SCATT

IF(KOBTYP == NSCATT)      THEN

!*          1.2.1       DATUM EVENTS (PART 2)

  KBODYE(IPOS+NCMDEV2(KCDSQNO,KOBSQNO)) = KDATEV2

!*          1.2.2       BEAM AZIMUTH ANGLE

  PBODYE(IPOS+NCMSCBAA) = PBEAZAN

!*          1.2.3       BEAM INCIDENCE ANGLE

  PBODYE(IPOS+NCMSCBIA) = PBEINAN

!*          1.2.4       Kp (INSTRUMENT NOISE)

  PBODYE(IPOS+NCMSCKP ) = PKP

!*          1.2.5       INVERSION RESIDUAL OF FIRST SOLUTION

  PBODYE(IPOS+NCMSCIRF) = PINREFS

!*          1.2.6       INVERSION RESIDUAL OF SECOND SOLUTION

  PBODYE(IPOS+NCMSCIRS) = PINRESS

!*          1.2.7       DIRECTIONAL SKILL

  PBODYE(IPOS+NCMSCDIS) = PDIRSK

!*          1.3         UNKNOWN OBS. TYPE

ELSE
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE CRSCBODE'')')
  WRITE(NOUT,'('' OBS. TYPE NOT SCAT.:'',I10)') KOBTYP
  CALL ABOR1('SUBROUTINE CRSCBODE')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

RETURN
END SUBROUTINE CRSCBODE
