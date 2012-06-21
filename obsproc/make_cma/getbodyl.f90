SUBROUTINE GETBODYL(KOBTYP ,KCDTYP ,KOBSQNO,KCDSQNO,&
                    &KBODYFL,KBODYRL,KBODYTL,KBODYL  )

!**** SUBROUTINE GETBODYL - CMA REPORT BODY ENTRY LENGTHS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        DEFINE CMA REPORT BODY ENTRY LENGTHS

!**   INTERFACE
!     ---------

!        CALL GETBODYL(KOBTYP,KCDTYP,KBODYFL,KBODYRL,KBODYTL)
!     WHERE:
!           KOBTYP  = OBSERVATION TYPE
!           KCDTYP  = OBSERVATION CODE TYPE
!           KBODYFL = FIXED OBSERVATION BODY ENTRY LEN.
!           KBODYRL = RUN DEPENDENT OBSERVATION BODY ENTRY LEN.
!           KBODYTL = OBS./CODE TYPE OBSERVATION BODY ENTRY LEN.

!        GETBODYL IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        LENGTHS OF THREE PARTS OF A BODY ENTRY ARE WORKED OUT.

!     EXTERNALS
!     ---------

!        ENDRUN - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMBDY , ONLY : NCMFBL   ,NCMRBLN  ,NCMTBLN


!        1.             CMA REPORT BODY ENTRY LENGTHS
!                       -----------------------------


!*          1.1         FIXED LEN.


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBODYFL
INTEGER_M :: KBODYL
INTEGER_M :: KBODYRL
INTEGER_M :: KBODYTL
INTEGER_M :: KCDSQNO
INTEGER_M :: KCDTYP
INTEGER_M :: KOBSQNO
INTEGER_M :: KOBTYP

KBODYFL = NCMFBL

!*          1.2         RUN DEPENDENT LEN.

KBODYRL = NCMRBLN

!*          1.3         OBS./CODE TYPE DEPENDENT LEN.

KBODYTL = NCMTBLN(KCDSQNO,KOBSQNO)

!*          1.4         TOTAL BODY ENTRY LENGTH

KBODYL  = KBODYFL + KBODYRL + KBODYTL
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE GETBODYL
