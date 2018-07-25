SUBROUTINE MFDOPPLSIM(RADID,RLON,RLAT,ZSTALT,ZANTENHT,ZDTHETA,ZDISTANCE,ZELEV,ZLON,ZLAT,NLEV,PUF5,PVF5,PGEOPH5,PXPP,lverbose)

!***   DOPPLSIM contain observator operator for
!      radar radial wind  

!      Original: E.Wattrelot (Meteo-France/CNRM/GMAP) 05/11/04
!      T. Montmerle 04/04/06 : Some addings
!      C. Faccani   06/02/08 : Read Beamwidth from odb base instead of constant value

!      ------------------------------------------------------------------------

use mod_kons, only : JPRB, JPIM, missing, RG, RPI, REFF, zd2r, zr2d

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: RADID, NLEV
REAL(KIND=JPRB),INTENT(IN) :: RLON,RLAT ! longitude, latitude du radar (degrees)
REAL(KIND=JPRB),INTENT(IN) :: ZSTALT,ZANTENHT ! radar station altitude and antena height (m)
REAL(KIND=JPRB),INTENT(IN) :: ZDTHETA ! beamwidth (degrees)
REAL(KIND=JPRB),INTENT(IN) :: ZDISTANCE ! ds in meters
REAL(KIND=JPRB),INTENT(IN) :: ZELEV ! elevation en degrees
REAL(KIND=JPRB),INTENT(IN) :: ZLON,ZLAT ! longitude, latitude du point (degrees)
LOGICAL,INTENT(IN) :: lverbose

REAL(KIND=JPRB),INTENT(IN),   DIMENSION(NLEV)      :: PUF5,PVF5
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(0:NLEV)    :: PGEOPH5
REAL(KIND=JPRB),INTENT(OUT)                        :: PXPP

REAL(KIND=JPRB),DIMENSION(NLEV) :: ZDOPW  ! radial velocity
REAL(KIND=JPRB) :: ZDLON,ZDLAT,ZDIST,ZAZIM,ZZELEV 
REAL(KIND=JPRB) :: ZTEMP1,ZTEMP2
REAL(KIND=JPRB),DIMENSION(NLEV) :: ZTHETA ! angle at each model level 
INTEGER(KIND=JPIM) :: JLEV,ILEVTOP             ! Maximum model vertical level for radial wind computation
INTEGER(KIND=JPIM) :: JI,IMIN,IMAX ! min and max levels for vertical interpolation 
                                      ! (grosso modo beam vertical extension at column)
!!! constants
REAL(KIND=JPRB) :: ZRAE ! Earth's effective radius (4a/3)
REAL(KIND=JPRB),PARAMETER :: ZCOEF=1. ! width for vertical interpolation

REAL(KIND=JPRB)  :: ZALPHA          ! angle entre la verticale du radar
                                    ! et la verticale au pixel vent radar 

!      ------------------------------------------------------------------------

!      ------------------------------------------------------------------------
!*
!         1. Initialization of constants 
!         ------------------------------

ZRAE=REFF    ! Earth's effective radius
ILEVTOP=17

ZDOPW(:)=0._JPRB
PXPP=missing
ZTHETA(:)=RPI/2._JPRB

!      ------------------------------------------------------------------------
!*
!         2. Compute radial winds on each model vertical level 
!         ----------------------------------------------------

     if ( lverbose) then
     WRITE(*,*) "Radar to be simulated: ",RADID
     WRITE(*,*) "Position radar:",RLAT,RLON
     WRITE(*,*) "Alt radar:",ZSTALT
     WRITE(*,*) "Alt antenne: ?"
     WRITE(*,*) "Beamwidth:",ZDTHETA
     endif

  ZDLON=(ZLON - RLON)*zd2r
  ZDLAT=(ZLAT - RLAT)*zd2r

!* Azimuth computation
  ZDIST=SQRT(ZDLON**2+ZDLAT**2)
  IF(ZDIST > 0.) THEN
     IF(ZDLAT >= 0.) ZAZIM=ASIN(ZDLON/ZDIST)
     IF(ZDLAT < 0.)  ZAZIM=RPI-ASIN(ZDLON/ZDIST)
  ELSE
     ZAZIM = 0.
  ENDIF

!* Horizontal radial wind 
  DO JLEV=1,NLEV
        ZDOPW(JLEV) = PUF5(JLEV)*SIN(ZAZIM)+PVF5(JLEV)*COS(ZAZIM)
  ENDDO

!      ------------------------------------------------------------------------
!*
!         3. Weight doppler radial winds over the vertical (Gaussian)
!         -----------------------------------------------------------

      ZZELEV=ZELEV*zd2r

!* Angle of the horizontal radial wind with the ray path + earth curvature
         ZALPHA = ATAN(ZDISTANCE*COS(ZZELEV)/&
    &       (ZDISTANCE*SIN(ZZELEV)+ZRAE+ZSTALT+ZANTENHT)) 

         IMIN=1
         IMAX=1
         DO JLEV=ILEVTOP,NLEV

            ZDOPW(JLEV)=ZDOPW(JLEV)*COS(ZZELEV + ZALPHA)

            IF(ZDISTANCE > 0.) THEN
   
            IF ( ABS(( (PGEOPH5(JLEV)/RG-ZSTALT-ZANTENHT+ZRAE)**2 &
                &  - ZDISTANCE**2-ZRAE**2)/2._JPRB/ZDISTANCE/ZRAE) < 1._JPRB) then

          ZTHETA(JLEV)=&
             &  ASIN(((PGEOPH5(JLEV)/RG-ZSTALT-ZANTENHT+ZRAE)**2 &
             &  - ZDISTANCE**2-ZRAE**2)/2._JPRB/ZDISTANCE/ZRAE) - ZZELEV

                ELSE

! Level outside the beamwidth. Angle > 1. ---> CYCLE
!                   WRITE(*,*)"----  Level outside the beamwidth:",JLEV
                   CYCLE
                ENDIF
            ELSE
               ZTHETA(JLEV)=0.
            ENDIF

            IF((ZTHETA(JLEV)*zr2d) >= .5_JPRB*ZCOEF*ZDTHETA) IMIN=JLEV
            IF((ZTHETA(JLEV)*zr2d) >= (-0.5_JPRB)*ZCOEF*ZDTHETA) IMAX=JLEV
         ENDDO


         IF (IMIN < IMAX) THEN 

!* Approximation of integrals by trapezoidal summations
            ZTEMP1=0.0_JPRB
            ZTEMP2=0.0_JPRB
            DO JI=IMIN,IMAX-1
               ZTEMP1 = ZTEMP1 &
                 & + 0.5_JPRB*(PGEOPH5(JI+1)-PGEOPH5(JI))/RG &
                 & * (ZDOPW(JI+1)*EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI+1) &
                 & / ZDTHETA*zr2d)**2)  &
                 & + ZDOPW(JI)*EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI) &
                 & / ZDTHETA*zr2d)**2)) 

               ZTEMP2 = ZTEMP2 &
                 & + 0.5_JPRB*(PGEOPH5(JI+1)-PGEOPH5(JI))/RG &
                 & * (EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI+1) &
                 & / ZDTHETA*zr2d)**2) &
                 & + EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI) &
                 & / ZDTHETA*zr2d)**2)) 
            ENDDO

!* Final radial wind
            PXPP= - ZTEMP1/ZTEMP2
         ELSE
            WRITE(*,*)"!!!! PB Calcul IMIN IMAX !!!!!!!!!!!!!!"
            WRITE(*,*)"IMIN=",IMIN, "IMAX=",IMAX
            WRITE(*,*)"ZTEMP1=",ZTEMP1, "ZTEMP2=",ZTEMP2
         ENDIF

END SUBROUTINE MFDOPPLSIM 
