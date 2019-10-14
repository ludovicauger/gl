SUBROUTINE DOPPLSIM(KFLEVG,ROBODY,SATHDR,SATBODY, &
            & KDLEN,KDBDY,KLEN,KDCOUNT,KCOUNT,KPNLV,PUF5,PVF5,PGEOPH5,PXPP)

!***   DOPPLSIM contain observator operator for
!      radar radial wind  

!      Original: E.Wattrelot (Meteo-France/CNRM/GMAP) 05/11/04
!      T. Montmerle 04/04/06 : Some addings
!      C. Faccani   06/02/08 : Read Beamwidth from odb base instead of constant value
!      T. Montmerle 17/10/12 : Extract azimuth values from odb base
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!      ------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RPI, RA, RG
USE YOMLUN   , ONLY : NULOUT
USE YOMANCS  , ONLY : RMDI, RDEGREES, RADIANS
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFLEVG
TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBODY,SATHDR,SATBODY 
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN,KDBDY,KLEN,KDCOUNT
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KDLEN) :: KCOUNT
INTEGER(KIND=JPIM),INTENT(IN),DIMENSION(KDLEN,KDBDY) :: KPNLV

REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,KFLEVG)  :: PUF5,PVF5
REAL(KIND=JPRB),INTENT(OUT),  DIMENSION(KDLEN,KDCOUNT)   :: PXPP
REAL(KIND=JPRB),INTENT(IN),   DIMENSION(KDLEN,0:KFLEVG)  :: PGEOPH5
REAL(KIND=JPRB)               :: ZHOOK_HANDLE

REAL(KIND=JPRB),DIMENSION(KDLEN,KFLEVG) :: ZDOPW  ! radial velocity
REAL(KIND=JPRB) :: ZDTHETA ! beamwidth
REAL(KIND=JPRB) :: ZTEMP1,ZTEMP2
REAL(KIND=JPRB),DIMENSION(KFLEVG) :: ZTHETA ! angle at each model level 
INTEGER(KIND=JPIM) :: JLEN,JCOUNT,JLEV,JI ! loop dummy counters for column, obs, level and working arrays
INTEGER(KIND=JPIM) :: ILEVTOP             ! Maximum model vertical level for radial wind computation
INTEGER(KIND=JPIM) :: IMIN,IMAX,IBODY ! min and max levels for vertical interpolation 
                                      ! (grosso modo beam vertical extension at column)
!!! constants
REAL(KIND=JPRB) :: ZRAE ! Earth's effective radius (4a/3)
REAL(KIND=JPRB),PARAMETER :: ZCOEF=1. ! width for vertical interpolation

REAL(KIND=JPRB)  :: ZSTALT,ZANTENHT ! radar station altitude and antena height
REAL(KIND=JPRB)  :: ZDISTANCE,ZELEV,ZAZIM
REAL(KIND=JPRB)  :: ZALPHA          ! angle entre la verticale du radar
                                    ! et la verticale au pixel vent radar 

!      ------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DOPPLSIM',0,ZHOOK_HANDLE)

!      ------------------------------------------------------------------------
!*
!         1. Initialization of constants 
!         ------------------------------

ZRAE=4._JPRB/3._JPRB*RA    ! Earth's effective radius
ILEVTOP=17
ZDOPW(:,:)=0._JPRB
!PXPP(:,:)=RMDI
ZTHETA(:)=RPI/2._JPRB

!      ------------------------------------------------------------------------
!*
!         2. Compute radial winds on each model vertical level 
!         ----------------------------------------------------

DO JLEN=1,KLEN ! loop over model columns of observations

   IF(JLEN == 1) THEN
      WRITE(NULOUT,*) "Radar to be simulated: ",SATHDR%RADAR_STATION%IDENT(JLEN)
      WRITE(NULOUT,*) "Beamwidth:",SATHDR%RADAR_STATION%BEAMWIDTH(JLEN)
   ENDIF
   WRITE(NULOUT,*) JLEN,SATHDR%RADAR_STATION%IDENT(JLEN)
   CALL FLUSH(NULOUT)
   ZSTALT=SATHDR%RADAR_STATION%STALT(JLEN)
   ZANTENHT=SATHDR%RADAR_STATION%ANTENHT(JLEN)
   ZDTHETA=SATHDR%RADAR_STATION%BEAMWIDTH(JLEN) ! en degres

   IF (KCOUNT(JLEN) >= 1) THEN
      DO JCOUNT=1,KCOUNT(JLEN) ! loop over each observation data

         IBODY = ROBODY%REPORT_START_ROW(JLEN) + KPNLV(JLEN,JCOUNT) -1

         ZDISTANCE=SATBODY%RADAR_BODY%DISTANCE(IBODY)
         ZELEV=SATBODY%RADAR_BODY%ELEVATION(IBODY)*RADIANS
         ZAZIM=SATBODY%RADAR_BODY%AZIMUTH(IBODY)*RADIANS

!* Angle of the horizontal radial wind with the ray path + earth curvature
         ZALPHA = ATAN(ZDISTANCE*COS(ZELEV)/&
    &       (ZDISTANCE*SIN(ZELEV)+ZRAE+ZSTALT+ZANTENHT))

!* Weight doppler radial winds over the vertical (Gaussian)
         IMIN=1
         IMAX=1
         DO JLEV=ILEVTOP,KFLEVG
            ZDOPW(JLEN,JLEV)=PUF5(JLEN,JLEV)*SIN(ZAZIM) + PVF5(JLEN,JLEV)*COS(ZAZIM)
            ZDOPW(JLEN,JLEV)=ZDOPW(JLEN,JLEV)*COS(ZELEV + ZALPHA)

            IF(ZDISTANCE > 0.) THEN

            IF ( ABS(( (PGEOPH5(JLEN,JLEV)/RG-ZSTALT-ZANTENHT+ZRAE)**2 &
                &  - ZDISTANCE**2-ZRAE**2)/2._JPRB/ZDISTANCE/ZRAE) < 1._JPRB) THEN

               ZTHETA(JLEV)=&
             &  ASIN(((PGEOPH5(JLEN,JLEV)/RG-ZSTALT-ZANTENHT+ZRAE)**2 &
             &  - ZDISTANCE**2-ZRAE**2)/2._JPRB/ZDISTANCE/ZRAE) - ZELEV

                ELSE

! Level outside the beamwidth. Angle > 1. ---> CYCLE
                   WRITE(NULOUT,*)"----  Level outside the beamwidth:",JLEV
                   CYCLE
                ENDIF
            ELSE
               ZTHETA(JLEV)=0.
            ENDIF
            IF((ZTHETA(JLEV)*RDEGREES) >= .5_JPRB*ZCOEF*ZDTHETA) IMIN=JLEV
            IF((ZTHETA(JLEV)*RDEGREES) >= (-0.5_JPRB)*ZCOEF*ZDTHETA) IMAX=JLEV
         ENDDO

         IF (IMIN < IMAX) THEN

!* Approximation of integrals by trapezoidal summations
            ZTEMP1=0.0_JPRB
            ZTEMP2=0.0_JPRB
            DO JI=IMIN,IMAX-1
               ZTEMP1 = ZTEMP1 &
                 & + 0.5_JPRB*(PGEOPH5(JLEN,JI+1)-PGEOPH5(JLEN,JI))/RG &
                 & * (ZDOPW(JLEN,JI+1)*EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI+1) &
                 & / ZDTHETA*RDEGREES)**2)  &
                 & + ZDOPW(JLEN,JI)*EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI) &
                 & / ZDTHETA*RDEGREES)**2))

               ZTEMP2 = ZTEMP2 &
                 & + 0.5_JPRB*(PGEOPH5(JLEN,JI+1)-PGEOPH5(JLEN,JI))/RG &
                 & * (EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI+1) &
                 & / ZDTHETA*RDEGREES)**2) &
                 & + EXP(-8._JPRB*LOG(2._JPRB)*(ZTHETA(JI) &
                 & / ZDTHETA*RDEGREES)**2))
            ENDDO

!* Final radial wind
            PXPP(JLEN,JCOUNT)= - ZTEMP1/ZTEMP2
<<<<<<< HEAD
!            WRITE(NULOUT,*) "Vr_1:",PXPP(JLEN,JCOUNT)
         ENDIF
         IF (IMIN > IMAX) THEN
=======
         ELSE
>>>>>>> mf-CY46T1_bf.02
            WRITE(NULOUT,*)"!!!! PB Calcul IMIN IMAX !!!!!!!!!!!!!!"
            WRITE(NULOUT,*)"IMIN=",IMIN, "IMAX=",IMAX
            !WRITE(NULOUT,*)"JLEN:",JLEN,"JCOUNT:",JCOUNT,"ZTEMP1=",ZTEMP1, "ZTEMP2=",ZTEMP2
         ENDIF
      ENDDO
   ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('DOPPLSIM',1,ZHOOK_HANDLE)

END SUBROUTINE DOPPLSIM
