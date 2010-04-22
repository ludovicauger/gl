SUBROUTINE RGB_MODCTRL( KREP, KMODNB, KSEC12, KSEC13, KSEC122 )

USE RGB_MODULE , ONLY : NMODEDES

IMPLICIT NONE

!**** *RGB_MODCTRL*  - VERIFY THAT THE MODEL (NUMBER KMODNB) FIT
!                      KSEC1(2), KSEC1(3) AND KSEC1(22).
!                      IF YES KREP = 0, ELSE KREP = -1 (or -9 if error)
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER KREP                              ! output: response code
                                          !          0: model fit KSEC1*
                                          !         -1: model not suitable
                                          !         -9: model not recognized
INTEGER KMODNB                            ! input: number of the model in the
                                          !        list defined in namelist_rgb
INTEGER KSEC12, KSEC13, KSEC122           ! input: KSEC1(2), KSEC1(3) AND
                                          !        KSEC1(22) of GRIB product
!     EXTERNALS.
!     ----------
!     NONE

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
#ifdef DEBUG
WRITE(*,*) '-----------------'
WRITE(*,*) 'RGB_MODCTRL: CALL'
WRITE(*,*) '-----------------'
#endif

KREP = -1

IF ( KSEC12 .EQ.NMODEDES(KMODNB,1) .AND. &
   & KSEC122.EQ.NMODEDES(KMODNB,2)       ) THEN
  IF ( KSEC13.GE.NMODEDES(KMODNB,3) .AND. &
     & KSEC13.LE.NMODEDES(KMODNB,4)       ) THEN
    KREP=0
  ELSE
    IF ( NMODEDES(KMODNB,5).NE.-1 .AND. &
       & NMODEDES(KMODNB,6).NE.-1       ) THEN
! le second intervalle est defini => on le teste
      IF ( KSEC13.GE.NMODEDES(KMODNB,5) .AND. &
         & KSEC13.LE.NMODEDES(KMODNB,6)       ) KREP=0
    ENDIF
  ENDIF
ENDIF

RETURN
END
