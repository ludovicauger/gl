SUBROUTINE FILRDBE

!**** SUBROUTINE FILRDBE - FILL UP CMA REPORT RUN DEPENDENT BODY ENTRY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        CMA REPORT RUN DEPENDENT BODY ENTRY FILL UP

!**   INTERFACE
!     ---------

!        CALL FILRDBE

!        GETHEAD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THERE IS NOTHING TO DO BECAUSE THIS PART IS DONE AT ANAL. RUN
!     TIME.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------



!*
!-----------------------------------------------------------------------

!        1.             RETURN
!                       ------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE
RETURN
END SUBROUTINE FILRDBE
