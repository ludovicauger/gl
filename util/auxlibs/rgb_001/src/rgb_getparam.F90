SUBROUTINE RGB_GETPARAM(CDGRIL,KPARAM,KVALUE,KRET)

USE RGB_MODULE, ONLY : NBGRID, NGRIDDES, JPMAXLGRINA, CCNGRID

IMPLICIT NONE

!**** *RGB_GETPARAM*  - GET VARIABLES FROM SOFTWARE
!

!        EXPLICIT ARGUMENTS
!        --------------------
 
CHARACTER(LEN=JPMAXLGRINA) :: CDGRIL ! input: symbolic name of the grid
INTEGER KPARAM         ! input: parameter symbolic number of the grid
INTEGER KVALUE         ! output: parameter actual value of the grid
INTEGER KRET           ! output: return code (negative in case of error)
!                                if IRET=-1, out of range input parameters


!        IMPLICIT ARGUMENTS
!        ------------------
!        NONE

!     EXTERNALS.
!     ----------

!     AUTHOR.
!     -------
!        Ryad El Khatib Meteo-France, CNRM/GMAP

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2004-11-24
!
!     ------------------------------------------------------------------
!
! Local Variables
!
INTEGER ILOOP, IGRIDNB

#ifdef DEBUG
WRITE(*,*) '--------------'
WRITE(*,*) 'RGB_GETPARAM: CALL'
WRITE(*,*) '--------------'
WRITE(*,*) 'CDGRIL = ',CDGRIL
WRITE(*,*) 'KPARAM = ',KPARAM
#endif

KRET = 0

!     ------------------------------------------------------------------

!     -----
! 1/  Tests
!     -----

IGRIDNB=-1
DO ILOOP = 1,NBGRID
  IF ( TRIM(CDGRIL).EQ.TRIM(CCNGRID(ILOOP)) ) THEN
    IGRIDNB=ILOOP
    EXIT
  ENDIF
ENDDO
IF (IGRIDNB.LE.0) THEN
  WRITE(*,*) 'RGB_GETPARAM: YOUR GRID ',TRIM(CDGRIL),' IS NOT REFERENCED'
  WRITE(*,*) ''
  WRITE(*,*) '            -------------------------'
  WRITE(*,*) 'RGB_GETPARAM:  NO DATA IS RETURNED !!!'
  WRITE(*,*) '            -------------------------'
  KRET = -1
  RETURN
ENDIF

IF ( KPARAM < 1 .OR. KPARAM > 13 ) THEN
  WRITE(*,*) '          -------'
  WRITE(*,*) 'RGB_GETPARAM:  ERROR , input argument KPARAM is out of range'
  WRITE(*,*) '          KPARAM should be between 1 and 13'
  WRITE(*,*) '          -------  (KPARAM=',KPARAM,')'
  KRET = -1
  RETURN
ENDIF

!     ----------------
! 2/  Return parameter
!     ----------------

KVALUE=NGRIDDES(IGRIDNB,KPARAM)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RGB_GETPARAM
