SUBROUTINE INTERP_CUBIC1DAD(PDCOORD,PFIELD_IN,PFIELD_OUT)
  !
  !     *INTERP_CUBIC1D*
  !
  !     PURPOSE.
  !     --------
  !     Interpolation based on cubic convolution. Adjoint.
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

  REAL(KIND=JPRB),    INTENT(IN)    :: PDCOORD(:)      ! INTERPOLATING POINTS (COORDINATE)
  REAL(KIND=JPRB),    INTENT(IN)    :: PFIELD_IN(:)    ! ARRAY TO BE INTERPOLATED
  REAL(KIND=JPRB),    INTENT(INOUT) :: PFIELD_OUT(:)   ! INTERPOLATED ARRAY

  INTEGER(KIND=JPIM) :: JGRID,JFLOOR_ZC,JNGRID_IN,JNGRID_OUT
  REAL(KIND=JPRB)    :: ZC,ZDZC
  REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  REAL(KIND=JPRB), PARAMETER :: ZTOL = 1.0E-9
  REAL(KIND=JPRB), DIMENSION(1:4)               :: ZVECTF
  REAL(KIND=JPRB), DIMENSION(1:4,1:4)           :: ZMATCUBIC
  !-------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('INTERP_CUBIC1DAD',0,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
  ! [1.0] INITIALIZE
  !-------------------------------------------------------------------------
  ZMATCUBIC= RESHAPE((/0,2,0,0,-1,0,1,0,2,-5,4,-1,-1,3,-3,1/),(/4,4/))
  JNGRID_IN = SIZE(PFIELD_OUT,1)
  JNGRID_OUT = SIZE(PFIELD_IN,1)
  IF (SIZE(PDCOORD,1)/=JNGRID_OUT) CALL ABOR1("INTERP_CUBIC1DAD:: BAD SHAPE OF ARG.")
  PFIELD_OUT(:)=0.0
  !-------------------------------------------------------------------------
  ! [2.0] INTERPOLATE - ADJOINT
  !-------------------------------------------------------------------------
  DO JGRID=JNGRID_OUT,1,-1
     ! NEW COORDINATE
     ZC = MAX(1.0+ZTOL,MIN(REAL(JNGRID_IN,JPRB)-ZTOL,1.0+REAL(JNGRID_IN-1,JPRB)*PDCOORD(JGRID)))
     JFLOOR_ZC = INT(FLOOR(ZC))
     ZDZC = ZC-FLOOR(ZC)
     ZVECTF(:)=0.5*PFIELD_IN(JGRID)*MATMUL(ZMATCUBIC,(/1.0_JPRB,ZDZC,ZDZC*ZDZC,ZDZC*ZDZC*ZDZC/))
     IF (JFLOOR_ZC<2) THEN
        PFIELD_OUT(JFLOOR_ZC)=PFIELD_OUT(JFLOOR_ZC)+ZVECTF(2)+3*ZVECTF(1)
        PFIELD_OUT(JFLOOR_ZC+1)=PFIELD_OUT(JFLOOR_ZC+1)+ZVECTF(3)-3*ZVECTF(1)
        PFIELD_OUT(JFLOOR_ZC+2)=PFIELD_OUT(JFLOOR_ZC+2)+ZVECTF(4)+ZVECTF(1)
     ELSEIF (JFLOOR_ZC>=(JNGRID_IN-1)) THEN
        PFIELD_OUT(JFLOOR_ZC-1)=PFIELD_OUT(JFLOOR_ZC-1)+ZVECTF(1)+ZVECTF(4)
        PFIELD_OUT(JFLOOR_ZC)=PFIELD_OUT(JFLOOR_ZC)+ZVECTF(2)-3*ZVECTF(4)
        PFIELD_OUT(JFLOOR_ZC+1)=PFIELD_OUT(JFLOOR_ZC+1)+ZVECTF(3)+3*ZVECTF(4)
     ELSE
        PFIELD_OUT(JFLOOR_ZC-1)=PFIELD_OUT(JFLOOR_ZC-1)+ZVECTF(1)
        PFIELD_OUT(JFLOOR_ZC)=PFIELD_OUT(JFLOOR_ZC)+ZVECTF(2)
        PFIELD_OUT(JFLOOR_ZC+1)=PFIELD_OUT(JFLOOR_ZC+1)+ZVECTF(3)
        PFIELD_OUT(JFLOOR_ZC+2)=PFIELD_OUT(JFLOOR_ZC+2)+ZVECTF(4)
     ENDIF
  ENDDO
  !-------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('INTERP_CUBIC1DAD',1,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
END SUBROUTINE INTERP_CUBIC1DAD
