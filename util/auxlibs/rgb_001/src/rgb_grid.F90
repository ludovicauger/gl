SUBROUTINE RGB_GRID(KOPZON, KCORSG, KGRIDNB, KLAT1, KLAT2, KLON1, KLON2, KREPON)
 
USE RGB_MODULE , ONLY : JPIM, NGRIDDES

IMPLICIT NONE

!**** *RGB_GRID*  - RETURNS THE NORTHEST AND SOUTHEST LATITUDES, AND THE
!                   WESTEST AND EASTEST LONGITUDES OF A GRID
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER (KIND=JPIM) :: KOPZON         ! input: grid option (entire/sub-grid)
INTEGER (KIND=JPIM) :: KCORSG(6)      ! input: array describing the possible
                                      !        subgrid
INTEGER KGRIDNB                       ! input: grid number in NAMGRID
INTEGER KLAT1, KLAT2                  ! output: northest and southest latitudes
INTEGER KLON1, KLON2                  ! output: westest and eastest longitudes
INTEGER (KIND=JPIM) :: KREPON         ! output: 0 but -1 if incoherency

!     EXTERNALS.
!     ----------
!        NONE

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!     ------------------------------------------------------------------

!
!  Local variables
!
INTEGER ILOOP, ITEMP
LOGICAL LLERROR

#ifdef DEBUG
WRITE(*,*) '--------------'
WRITE(*,*) 'RGB_GRID: CALL'
WRITE(*,*) '--------------'
#endif

KREPON = 0

!
! The grid points are placed from West to East (KLON1 to KLON2)
!                        and from North to South (KLAT1 to KLAT2).
! But for the grid definition, the min is the SW point, and the max the NE point
!
SELECT CASE (KOPZON)
!
CASE (0)                            !   CASE OF COMPLETE GRID
  KLAT1 = NGRIDDES(KGRIDNB,5)
  KLAT2 = NGRIDDES(KGRIDNB,4)
  KLON1 = NGRIDDES(KGRIDNB,6)
  KLON2 = NGRIDDES(KGRIDNB,7)
!
CASE (1)                            !   CASE OF SUB-ARRAY
  IF (KCORSG(3).LE.0) THEN
!
! If first zonal index is negative, then the basic grid has to be cyclic
!
    IF ( MOD(NGRIDDES(KGRIDNB,7)-NGRIDDES(KGRIDNB,6)+ &
       &     NGRIDDES(KGRIDNB,9),360) .NE. 0) THEN
      WRITE(*,*) 'RGB_GRID: YOU CAN NOT HAVE NEGATIVE INDEX WITH A NON PERIODIC GRID'
      WRITE(*,*) '          KCORSG(3:4) = ',KCORSG(3:4),' and NGRIDDES(6:7) = ',&
      &           NGRIDDES(KGRIDNB,6:7),' for grid nb ',KGRIDNB
      WRITE(*,*) ''
      KREPON = -1
      RETURN
    ENDIF
  ENDIF
! KCORSG(1) is the lowest indice and is the northest
  KLAT1 = NGRIDDES(KGRIDNB,5) - (KCORSG(1)-1)*NGRIDDES(KGRIDNB,8)
  KLAT2 = NGRIDDES(KGRIDNB,5) - (KCORSG(2)-1)*NGRIDDES(KGRIDNB,8)
  KLON1 = NGRIDDES(KGRIDNB,6) + (KCORSG(3)-1)*NGRIDDES(KGRIDNB,9)
  KLON2 = NGRIDDES(KGRIDNB,6) + (KCORSG(4)-1)*NGRIDDES(KGRIDNB,9)
!
CASE (2)                            !   CASE OF SUB-GRID
  KLAT1 = KCORSG(2)
  KLAT2 = KCORSG(1)
  KLON1 = KCORSG(3)
  KLON2 = KCORSG(4)
!
CASE DEFAULT                        !   CASE OF ERROR
  WRITE(*,*) 'RGB_GRID: YOUR ARGUMENT KOPZON = ',KOPZON,' IS NOT REFERENCED'
  WRITE(*,*) '          ONLY 0, 1 and 2 ARE ALLOWED !!'
  WRITE(*,*) ''
  KREPON = -1
!
END SELECT
!
RETURN
END
