SUBROUTINE INITRMMP

!**** SUBROUTINE INITRMMP - INITIALISE TRMM PROCESSING

!        E. GERARD        ECMWF   12/05/1999

!**   PURPOSE
!     -------

!        TRMM PROCESSING INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INITRMMP

!        INISSNIP IS CALLED BY MAKECMA

!**   METHOD
!     ------

!        NECESSARY TRMM PARAMETERS/ARRAYS ARE DEFINED.

!**   EXTERNALS
!     ---------

!        SSMIMAS - CREATE THINNING MASK FOR SSM/I / TRMM
!        ENDRUN  - ABORT

!**   MODIFICTIONS
!     ------------

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARTRMM  , ONLY : JPMXTMLI ,JPMXTMEL
USE YOMTRMM  , ONLY : NMXTMLI  ,NMXTMEL  ,NTRMMSKI ,LTRMMTHI ,&
            &LTRMMLMA ,LTRMMEMA
USE YOMIOD   , ONLY : NOUT

IMPLICIT NONE

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IERR


!*
!        1.       GET NAMELIST PARAMETERS
!                 -----------------------

LTRMMTHI = .TRUE.

NMXTMLI  = JPMXTMLI
NMXTMEL  = JPMXTMEL

NTRMMSKI = 33

CALL READNL('NAMTRMM')
!*
!-----------------------------------------------------------------------

!        2.       CROSS-CHECK VALUES
!                 ------------------

IF(NMXTMLI > JPMXTMLI)      THEN
  WRITE(NOUT,'(''0ERROR IN INITRMMP'')')
  WRITE(NOUT,'('' EXPECTED NMXTMLI: '',I10)') JPMXTMLI
  WRITE(NOUT,'('' FOUND NMXTMLI   : '',I10)') NMXTMLI
  CALL ABOR1('SUBROUTINE INITRMMP')
ENDIF
IF(NMXTMEL > JPMXTMEL)      THEN
  WRITE(NOUT,'(''0ERROR IN INITRMMP'')')
  WRITE(NOUT,'('' EXPECTED NMXTMEL: '',I10)') JPMXTMEL
  WRITE(NOUT,'('' FOUND NMXTMEL   : '',I10)') NMXTMEL
  CALL ABOR1('SUBROUTINE INITRMMP')
ENDIF
!*
!-----------------------------------------------------------------------

!        3.       INITIALISE ARRAYS
!                 -----------------

IERR = 0
CALL SSMIMAS(NTRMMSKI,NMXTMLI ,LTRMMLMA,&
             &NMXTMEL ,LTRMMEMA,&
             &IERR                       )
IF(IERR /= 0)        THEN
  WRITE(NOUT,'(''0ERROR IN INITRMMP'')')
  WRITE(NOUT,'('' IERR ='',I10)') IERR
  CALL ABOR1('SUBROUTINE INITRMMP')
ENDIF
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

RETURN
END SUBROUTINE INITRMMP
