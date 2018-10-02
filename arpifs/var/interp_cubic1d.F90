SUBROUTINE INTERP_CUBIC1D(PDCOORD,PFIELD_IN,PFIELD_OUT)
  !
  !     *INTERP_CUBIC1D*
  !
  !     PURPOSE.
  !     --------
  !     Interpolation based on cubic convolution
  !
  !     INTERFACE.
  !     ----------
  !
  !     METHOD.
  !     -------
  !     Keys R.G., IEEE 1981
  !
  !     EXTERNALS.
  !     ----------
  !
  !     AUTHORS.
  !     --------
  !     Y. Michel - Meteo-France, 2013 (WRF), 2014 (ARPEGE/IFS).
  !
  !     MODIFICATIONS.
  !     --------------
  !
  !-------------------------------------------------------------------------------
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMCST   , ONLY : RPI
  USE YOMLUN   , ONLY : NULOUT

  IMPLICIT NONE

  REAL(KIND=JPRB), INTENT(IN)    :: PDCOORD(:)       ! INTERPOLATING POINTS (COORDINATE)
  REAL(KIND=JPRB), INTENT(IN)    :: PFIELD_IN(:)     ! ARRAY TO BE INTERPOLATED
  REAL(KIND=JPRB), INTENT(INOUT) :: PFIELD_OUT(:)    ! INTERPOLATED ARRAY

  INTEGER(KIND=JPIM) :: JGRID, JFLOOR_ZC,JNGRID_IN,JNGRID_OUT
  REAL(KIND=JPRB)    :: ZC,ZDZC
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  REAL(KIND=JPRB), PARAMETER :: ZTOL = 1.0E-9
  REAL(KIND=JPRB), DIMENSION(1:4)      :: ZVECTF
  REAL(KIND=JPRB), DIMENSION(1:4,1:4)  :: ZMATCUBIC
  !-------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('INTERP_CUBIC1D',0,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
  ! [1.0] INITIALIZE
  !-------------------------------------------------------------------------
  ZMATCUBIC= TRANSPOSE(RESHAPE((/0,2,0,0,-1,0,1,0,2,-5,4,-1,-1,3,-3,1/),(/4,4/)))
  JNGRID_IN = SIZE(PFIELD_IN,1)
  JNGRID_OUT = SIZE(PFIELD_OUT,1)
  IF (SIZE(PDCOORD,1)/=JNGRID_OUT) CALL ABOR1("INTERP_CUBIC1D:: BAD SHAPE OF ARG.")
  PFIELD_OUT(:)=0.0
  !-------------------------------------------------------------------------
  ! [2.0] INTERPOLATE
  !-------------------------------------------------------------------------
  DO JGRID=1,JNGRID_OUT
     ! NEW COORDINATE
     ZC = MAX(1.0+ZTOL,MIN(REAL(JNGRID_IN,JPRB)-ZTOL,1.0+REAL(JNGRID_IN-1,JPRB)*PDCOORD(JGRID)))
     JFLOOR_ZC = INT(FLOOR(ZC))
     ZDZC = ZC-FLOOR(ZC)
     ! FIND VALUES AT NEIGHBORING POINTS
     IF (JFLOOR_ZC<2) THEN
        ZVECTF=(/3.0*PFIELD_IN(JFLOOR_ZC)-3.0*PFIELD_IN(JFLOOR_ZC+1)+PFIELD_IN(JFLOOR_ZC+2),&
             & PFIELD_IN(JFLOOR_ZC),PFIELD_IN(JFLOOR_ZC+1),PFIELD_IN(JFLOOR_ZC+2)/)
     ELSEIF (JFLOOR_ZC>=(JNGRID_IN-1)) THEN
        ZVECTF=(/PFIELD_IN(JFLOOR_ZC-1),PFIELD_IN(JFLOOR_ZC),PFIELD_IN(JFLOOR_ZC+1),&
             & 3.0*PFIELD_IN(JFLOOR_ZC+1)-3.0*PFIELD_IN(JFLOOR_ZC)+PFIELD_IN(JFLOOR_ZC-1)/)
     ELSE
        ZVECTF=(/PFIELD_IN(JFLOOR_ZC-1),PFIELD_IN(JFLOOR_ZC),PFIELD_IN(JFLOOR_ZC+1),PFIELD_IN(JFLOOR_ZC+2)/)
     ENDIF
     ! CUBIC INTERPOLATION
     ZVECTF=MATMUL(ZMATCUBIC,ZVECTF)
     PFIELD_OUT(JGRID)=0.5*(ZVECTF(1)+ZVECTF(2)*ZDZC+ZVECTF(3)*ZDZC*ZDZC+ZVECTF(4)*ZDZC*ZDZC*ZDZC)
  ENDDO
  !-------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('INTERP_CUBIC1D',1,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
END SUBROUTINE INTERP_CUBIC1D

