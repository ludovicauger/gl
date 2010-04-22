SUBROUTINE WDUGLI(KREPON, CDGRIL, CDMODL, CDPARM, CDTNIV,&
                & KNIDEB, KNIFIN, KLINIV, KDIMLI, KNOMBR)

USE RGB_MODULE

IMPLICIT NONE

!**** *WDUGLI*  - RETURNS THE NUMBER AND THE LIST OF LEVELS AVAILABLE
!                 FOR A TYPE OF GRIB PRODUCT ON FILE(S) AND
!                 INCLUDED IN THE RANGE "KNIDEB" AND "KNIFIN".
!                 ALL DATES AND TIMES ARE MIXED TO GIVE ONE PROFIL.
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER (KIND=JPIM) :: KREPON         ! input/output: if KREPON=0 in input,
                                      !  any encountered error will stop the prg
                                      !  if not, an error code will be generated
                                      !  in KREPON in case of error (-1).
                                      !  If no error, KREPON=1 in output.
CHARACTER(LEN=JPMAXLGRINA) :: CDGRIL  ! input: symbolic name of the grid
CHARACTER(LEN=JPMAXLMODNA) :: CDMODL  ! input: symbolic name of the model
CHARACTER(LEN=JPMAXLPARNA) :: CDPARM  ! input: symbolic name of the parameter
CHARACTER(LEN=JPMAXLLEVNA) :: CDTNIV  ! input: symbolic name of the level
INTEGER (KIND=JPIM) :: KNIDEB         ! input: value of the first asked level
INTEGER (KIND=JPIM) :: KNIFIN         ! input: value of the last asked level
INTEGER (KIND=JPIM) :: KLINIV(KDIMLI) ! output: array containing the KNOMBR
                                      !         level values
INTEGER (KIND=JPIM) :: KDIMLI         ! input: KLINIV dimension
INTEGER (KIND=JPIM) :: KNOMBR         ! output: levels number

!     EXTERNALS.
!     ----------

EXTERNAL WDUGLN

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!     ------------------------------------------------------------------

!
! Local variables
!
INTEGER (KIND=JPIM) :: IOPZON         ! grid option (entire/sub-grid)
INTEGER (KIND=JPIM) :: ICORSG(6)      ! array describing the possible
                                      ! subgrid
!
!
!  1/  INITIALIZATIONS: dummy arguments
!
!
#ifdef DEBUG
WRITE(*,*) '----------------'
WRITE(*,*) 'RGB_WDUGLI: CALL'
WRITE(*,*) '----------------'
#endif

IOPZON = 0
ICORSG = 0

!
!
! 2/  WDUGLN CALL
!
!

CALL  WDUGLN(KREPON, CDGRIL, IOPZON, ICORSG, CDMODL, CDPARM, CDTNIV,&
                & KNIDEB, KNIFIN, KLINIV, KDIMLI, KNOMBR)

IF (KREPON.LT.0) THEN
  WRITE(*,*) ''
  WRITE(*,*) '-----------------------------'
  WRITE(*,*) 'RGB_WDUGLI: ERROR OCCURRED !!'
  WRITE(*,*) '-----------------------------'
  WRITE(*,*) ''
  WRITE(*,*) ''
ENDIF

RETURN
END
