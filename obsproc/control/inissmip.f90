      SUBROUTINE INISSMIP

!**** SUBROUTINE INISSMIP - INITIALISE SSMI PROCESSING

!        D. VASILJEVIC    ECMWF   06/09/1994

!**   PURPOSE
!     -------

!        SSMI PROCESSING INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INISSMIP

!        INISSNIP IS CALLED BY MAKECMA

!**   METHOD
!     ------

!        NECESSARY SSMI PARAMETERS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------

!        SSMIMAS - CREATE THINNING MASK FOR SSM/I
!        ENDRUN  - ABORT

!**   MODIFICTIONS
!     ------------

!-----------------------------------------------------------------------


      USE PARSSMI  , ONLY : JPMXSMLI ,JPMXSMEL
      USE YOMSSMI  , ONLY : NMXSMLI  ,NMXSMEL  ,NSSMISKI ,LSSMITHI ,
     &            LSSMILMA ,LSSMIEMA
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
!*
!        1.       GET NAMELIST PARAMETERS
!                 -----------------------

      LSSMITHI = .TRUE.

      NMXSMLI  = JPMXSMLI
      NMXSMEL  = JPMXSMEL

      NSSMISKI = 4

      CALL READNL('NAMSSMI')
!*
!-----------------------------------------------------------------------

!        2.       CROSS-CHECK VALUES
!                 ------------------

      IF(NMXSMLI.GT.JPMXSMLI)      THEN
        WRITE(NOUT,'(''0ERROR IN INISSMIP'')')
        WRITE(NOUT,'('' EXPECTED NMXSMLI: '',I10)') JPMXSMLI
        WRITE(NOUT,'('' FOUND NMXSMLI   : '',I10)') NMXSMLI
        CALL ENDRUN
      ENDIF
      IF(NMXSMEL.GT.JPMXSMEL)      THEN
        WRITE(NOUT,'(''0ERROR IN INISSMIP'')')
        WRITE(NOUT,'('' EXPECTED NMXSMEL: '',I10)') JPMXSMEL
        WRITE(NOUT,'('' FOUND NMXSMEL   : '',I10)') NMXSMEL
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.       INITIALISE ARRAYS
!                 -----------------

      IERR = 0
      CALL SSMIMAS(NSSMISKI,NMXSMLI ,LSSMILMA,
     &             NMXSMEL ,LSSMIEMA,
     &             IERR                       )
      IF(IERR.NE.0)        THEN
        WRITE(NOUT,'(''0ERROR IN INISSMIP'')')
        WRITE(NOUT,'('' IERR ='',I10)') IERR
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE INISSMIP
