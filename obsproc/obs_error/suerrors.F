      SUBROUTINE SUERRORS

!**** SUBROUTINE SUERRORS - OBSERVATION AND PERSISTENCE ERRORS

!        D. VASILJEVIC    ECMWF    17/10/1994

!     PURPOSE
!     -------

!        SET OBSERVATION AND PERSISTENCE ERRORS

!**   INTERFACE
!     ---------

!        SUERRORS IS CALLED BY SUBROUTINE MAKECMA

!     METHOD
!     ------

!        SET ALL OBS./PERSISTENCE ERROR CONSTANTS/PARAMETERS.

!**   EXTERNALS
!     ---------

!        READNL  - READ NAMELIST
!        SUPERERR- DEFINE PERSISTENCE ERRORS
!        SUOBSERR- DEFINE OBS. ERRORS

!**   HISTORY
!     -------

!-----------------------------------------------------------------------


      USE YOMERR   , ONLY : LERRTHI  ,LERRPWC  ,LHEAREAD ,LRHERRMO ,
     &            LPERERCO ,LFINERCO
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*

!        1.       GET ERRORS NAMELIST
!                 -------------------

      LERRTHI = .FALSE.
      LERRPWC = .FALSE.
      LHEAREAD= .FALSE.
      LRHERRMO= .TRUE.
      LPERERCO= .FALSE.
      LFINERCO= .FALSE.
      CALL READNL('NAMERR')
!*
!-----------------------------------------------------------------------

!        2.       DEFINE PERSISTENCE ERRORS
!                 -------------------------

      CALL SUPERERR
!*
!-----------------------------------------------------------------------

!        3.       DEFINE OBSERVATION ERRORS
!                 -------------------------

      CALL SUOBSERR
!*
!-----------------------------------------------------------------------

!        4.       SETUP DONE
!                 ----------

      WRITE(NOUT,'(''0OBSERVATION AND PERSISTENCE ERRORS SETUP'')')
!*
!-----------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUERRORS
