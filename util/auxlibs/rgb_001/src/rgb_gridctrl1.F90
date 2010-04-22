SUBROUTINE RGB_GRIDCTRL1( KREP, KLAT1, KLAT2, KLON1, KLON2, &
           &             KLA1, KLA2, KLO1, KLO2, KFLAG)

IMPLICIT NONE

!**** *RGB_GRIDCTRL1*  - VERIFY THAT THE GRID (KLAT1, KLAT2, KLON1, KLON2)
!                        IS THE SAME AS THE ONE DEFINED BY KLA1, KLA2, 
!                        KLO1, KLO2, KFLAG READ ON A GRIB PRODUCT.
!                        IF YES KREP = 0, ELSE KREP = -1 (or -9 if error)
!                        Only lat-lon and gaussian grids are concerned.
!

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER KREP                              ! output: response code
                                          !          0: grids are the same
                                          !         -1: grids are different
                                          !         -9: error encountered
INTEGER KLAT1, KLAT2                      ! input: northest and southest
                                          !        latitudes (millidegree)
INTEGER KLON1, KLON2                      ! input: westest and eastest
                                          !        longitudes (millidegree)
INTEGER KLA1, KLA2                        ! input: first and last latitudes
                                          !        in GRIB product (KSEC2(4)
                                          !        and KSEC2(7)) (millidegree)
INTEGER KLO1, KLO2                        ! input: first and last longitudes
                                          !        in GRIB product (KSEC2(5)
                                          !        and KSEC2(8)) (millidegree)
INTEGER KFLAG                             ! input: scanning mode in GRIB
                                          !        product (KSEC2(11))
!
!     EXTERNALS.
!     ----------
!     NONE

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!                      :2004-02-13  subroutine name change (rgb_gridctrl
!                                   replaced by rgb_gridctrl1)
!
!     ------------------------------------------------------------------

!
! Local variables
!
INTEGER ISCAN1, ISCAN2, ILAT1, ILAT2, ILON1, ILON2

#ifdef DEBUG
WRITE(*,*) '-------------------'
WRITE(*,*) 'RGB_GRIDCTRL1: CALL'
WRITE(*,*) '-------------------'
#endif

KREP = 0

!  KFLAG interpretation

ISCAN1 = KFLAG/128              !  scanning in i direction (0=> West to East)
ISCAN2 = MOD( KFLAG, 128 )/64   !  scanning in j direction (0=> North to South)

!  New lat/lon corner of the GRIB domain with the flag information

ILON1 = (1-ISCAN1)*KLO1+ISCAN1*KLO2
ILON2 = (1-ISCAN1)*KLO2+ISCAN1*KLO1
ILAT1 = (1-ISCAN2)*KLA1+ISCAN2*KLA2
ILAT2 = (1-ISCAN2)*KLA2+ISCAN2*KLA1

!  Comparison between the 2 grids

IF (ILAT1.NE.KLAT1 .OR. ILAT2.NE.KLAT2    .OR.    &
  & MOD( ABS( ILON1-KLON1 ),360000 ).NE.0 .OR.    &
  & MOD( ABS( ILON2-KLON2 ),360000 ).NE.0 )            KREP = -1

RETURN
END
