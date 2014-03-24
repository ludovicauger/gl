SUBROUTINE INTPF(KILON,KILAT,KHOR,PLONF,PLATF,PFLDI,PSLMI,PFLDO)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!*****************************************************************

! SPATIAL INTERPOLATION OF FORCING DATA

!*****************************************************************
USE YOMDPHY  , ONLY : NLON, NLAT, DZLAT,DZLON
USE YOMLOG1S , ONLY : NDIMCDF
USE YOMGC1S  , ONLY : LMASK
     
IMPLICIT NONE

!* Arguments
!
INTEGER(KIND=JPIM) :: KILON, KILAT, KHOR
REAL*4 PFLDI(KILON*KILAT)		! INPUT FIELD
REAL*4 PLATF(KILAT),PLONF(KILON)	! INPUT COORDINATES
REAL(KIND=JPRB) :: PSLMI(KILON*KILAT)
REAL(KIND=JPRB) :: PFLDO(KHOR)		! OUTPUT FIELD

!* Local variables
!
REAL(KIND=JPRB) :: WX(0:3),WY(0:3),WLON,WLAT
REAL(KIND=JPRB) :: FI(0:3,0:3),SL(0:3,0:3),SS(0:3,0:3),SN(0:3,0:3)
REAL(KIND=JPRB) :: AWESI,DLONI,ASTHI,DLATI,ZLAT,ZLON,FLNORM,FSNORM,&
   &               ZEPS,ZLND,ZSEA
INTEGER(KIND=JPIM) :: IG(0:3,0:3)
INTEGER(KIND=JPIM) :: JLAT,JLON,JL,ILONI,ILATI,JX,JY,IX,IY,IFLAG, &
   &               IISEA,IDLAND,IILAND

IF(KILON <= 1.OR. KILAT <= 1)THEN
  WRITE(0,*)'INTP: FORCING DATA NOT 2D'
  CALL ABORT
ENDIF
AWESI=PLONF(1)
DLONI=(PLONF(KILON)-AWESI)/REAL(KILON-1)
ASTHI=PLATF(1)
DLATI=(PLATF(KILAT)-ASTHI)/REAL(KILAT-1)

! LOOP OVER OUTPUT COORDINATES

DO JLAT=1,NLAT
  DO JLON=1,NLON
    JL=JLON+(JLAT-1)*NLON
    IF(LMASK(JL))THEN
      ZLAT=DZLAT(JLAT)
      ZLON=DZLON(JLON)
      ILONI=INT((ZLON-AWESI)/DLONI) + 1
      ILATI=INT((ZLAT-ASTHI)/DLATI) + 1
      WLON = (ZLON-PLONF(ILONI))/DLONI
      WLAT = (ZLAT-PLATF(ILATI))/DLATI

      WX(0) = 1.+WLON
      WX(1) =    WLON
      	  WX(2) = 1.-WLON
      	  WX(3) = 2.-WLON

      WY(0) = 1.+WLAT
      WY(1) =    WLAT
      	  WY(2) = 1.-WLAT
      	  WY(3) = 2.-WLAT

      DO JY=0,3
        	  DO JX=0,3
        IX=MAX(1,MIN(ILONI-1+JX,KILON))	! truncate at input boundaries
        IY=MAX(1,MIN(ILATI-1+JY,KILAT))
        IG(JX,JY) = IX + (IY-1)*KILON
        	    FI(JX,JY) = PFLDI(IG(JX,JY))
        	    SL(JX,JY) = PSLMI(IG(JX,JY))
        	    SS(JX,JY) = 1.-SL(JX,JY)
        	    SN(JX,JY) = 1.
        	  ENDDO
          	  ENDDO

!       CREATE NORMALIZATION FACTORS

            	  FLNORM = 0.
            	  FSNORM = 0.
            DO JY=0,3
              	  DO JX=0,3
              FLNORM = FLNORM + SL(JX,JY)
              FSNORM = FSNORM + SS(JX,JY)
            ENDDO
            	  ENDDO

!       for truly pure land- or sea points the procedure collapses
!       and some rescuing must be taken
!       so, fur a pure land-point load zsst with land-temperature
!       so, fur a pure sea -point load zlnd with sea -temperature

            IFLAG = 0
            IF (FLNORM < ZEPS) THEN
!           THIS IS A PURE SEA POINT
              IFLAG = -1
              	    IISEA = IISEA + 1
!	  IF (ZSLMD(IHOR).GT.0.5) THEN
              	    IDLAND = IDLAND + 1
!          ENDIF
            ELSEIF (FSNORM < ZEPS) THEN
!           THIS IS A PURE LAND POINT
              IFLAG =  1
              	    IILAND = IILAND + 1
!	  IF (ZSLMD(IHOR).LE.0.5) THEN
!	    IDSEA  = IDSEA  + 1
!          ENDIF
            ENDIF
            IF (FLNORM < ZEPS.AND. FSNORM < ZEPS) THEN
!         SOMETHING IS WRONG THIS MUST BE IN OUTER SPACE
              STOP ' FLNORM & FSNORM BOTH SMALLER THAN ZEPS '
            ENDIF

!       determine land & sea parameter value at (zlon,zlat)

            	  IF (IFLAG >= 0) THEN
!	    IF(LOCUB)THEN
            CALL BILINEAR(FI,SL,WX,WY,ZLND)
!            ELSE
!              CALL CLOSEST(FI,SL,WX,WY,ZLND(IHOR))
!            ENDIF
          ENDIF
          	  IF (IFLAG <= 0) THEN
!            IF(LOCUB)THEN
!  	      CALL BICUBIC(FI,SS,WX,WY,ZSEA)
!            ELSE
!              CALL CLOSEST(FI,SS,WX,WY,ZSEA(IHOR))
!            ENDIF
        ENDIF
        	  IF (IFLAG == -1) THEN
        	    ZLND = ZSEA
      ELSEIF (IFLAG == 1) THEN
        	    ZSEA = ZLND
      ENDIF

! ASSIGN FINAL VALUE

!	  IF (ZSLMD(IHOR).GE.0.5) THEN
!	    ZOUT(IHOR) = ZLND
!	  ELSE
!	    ZOUT(IHOR) = ZSEA
!	  ENDIF
      PFLDO(JL)=ZLND
    ENDIF
  ENDDO
ENDDO
      
END SUBROUTINE INTPF
