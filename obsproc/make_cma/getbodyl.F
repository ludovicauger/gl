      SUBROUTINE GETBODYL(KOBTYP ,KCDTYP ,KOBSQNO,KCDSQNO,
     &                    KBODYFL,KBODYRL,KBODYTL,KBODYL  )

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


      USE YOMCMBDY , ONLY : NCMFBL   ,NCMRBLN  ,NCMTBLN

#include "implic.h"

!        1.             CMA REPORT BODY ENTRY LENGTHS
!                       -----------------------------


!*          1.1         FIXED LEN.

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
