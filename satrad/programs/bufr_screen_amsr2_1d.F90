      PROGRAM BUFR_SCREEN_AMSR2_1d
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE RTTOV_CONST,ONLY: PI,DEG2RAD
!     USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input GCOM-W1/AMSR2 data 
!
!     METHOD
!     ------
!     Decode input bufr file - screen/thin data and output bufr file
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL BUPRS0
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     MODS
!     ----     
! 
!     10-May-2013   Masahiro Kazumori     Initial version
!

      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS)
      
      REAL    (KIND=JPRB) :: ZLAT, ZLON, ZDUM, ZT6H
      INTEGER (KIND=JPIM) :: I_LINE_THIN, I_FOV_THIN
      INTEGER (KIND=JPIM) :: IUNIT, IOUNIT, I_MESSAGE
      INTEGER (KIND=JPIM) :: I_SUBSET, J_SUBSET, IEL, IK, IC
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLEN
      INTEGER (KIND=JPIM) :: IFOV, ISCAN, ISFC, ISAT, ICHAN, II, JJ
      INTEGER (KIND=JPIM) :: NCHAN, ISENS, IOFF, IHOUR, IORB
      INTEGER (KIND=JPIM) :: I_IN, I_OUT
      LOGICAL             :: LREJECT    

! ---- sun glint ----
      INTEGER (KIND=JPIM) :: doy,mlen(12),mday(12),mon,m
      INTEGER (KIND=JPIM) :: iyear,imonth,iday,iminite
      REAL    (KIND=JPRB) :: sat_zenith,sat_azimuth
      REAL    (KIND=JPRB) :: sun_zenith,sun_azimuth
      REAL    (KIND=JPRB) :: sun_gangle
      REAL    (KIND=JPRB) :: olat,olon,time
      REAL    (KIND=JPRB),parameter :: rad2deg = 1.d0/deg2rad
      INTEGER (KIND=JPIM) :: IAD_ORBIT ! 1:Ascending, -1:Descending, 0:unknown
      INTEGER (KIND=JPIM) :: IOFF_PRE,ICOUNT
      REAL    (KIND=JPRB) :: PRE_ZLAT

!----
      DATA  mlen/31,28,31,30,31,30,31,31,30,31,30,31/
!----

!*   Allocate Bufr arrays
      CALL BUFR_ALLOC

!*  set parameters for pre-screening
      IUNIT  = 1
      IOUNIT = 2

      I_LINE_THIN = 5
      I_FOV_THIN  = 5
      
      NCHAN = 14
      KDLEN = 3
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN

!* open file containing original bufr data.
      IRET = 0 
      CALL PBOPEN (IOUNIT,'amsr2_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'amsr2_bufr.full','R',IRET)

      IF(IRET == -1) STOP 'OPEN FAILED'
      IF(IRET == -2) STOP 'Invalid file name'
      IF(IRET == -3) STOP 'Invalid open mode specified'
      
      I_MESSAGE = 0
      J_SUBSET  = 0
      IRET      = 0
      IAD_ORBIT = 0
      ICOUNT    = 0

! Initialize variables
      m = 0
      do mon=1,12
        mday(mon) = m
        m = m + mlen(mon)
      end do

      DO WHILE (IRET /= -1) 
        KBUFL = 0
        CALL PBBUFR (IUNIT, KBUFF, JBYTE, KBUFL, IRET) 
 
        IF (IRET == 0) THEN
!* expand bufr message
          JERR = 0
          CALL BUS012 (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, JERR)

          I_MESSAGE = I_MESSAGE + 1
              
          IF (JERR == 0) THEN
            IF (KSUP(6) > 1) THEN
              IEL = JWORK / KSUP (6)
            ELSE 
              IEL = KELEM
            ENDIF
                    
            CALL BUFREX (KBUFL, &
     &        KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4, &
     &        IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IERR)
            IF(IERR.NE.0) CALL EXIT(2)

            CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
            IF (JERR /= 0) CALL EXIT (2)

            I_SUBSET = 0

            DO IK = 1, KSUP (6)
              IOFF = (IK-1)*IEL

              ISAT  = VALUES (IOFF+ 1)
              ISENS = VALUES (IOFF+ 2)
              IORB  = VALUES (IOFF+ 3)
              IHOUR = VALUES (IOFF+ 7)
              IFOV  = VALUES (IOFF+37)
              ISCAN = VALUES (IOFF+13)
              ZT6H  = VALUES (IOFF+47)
      
              ZLAT  = VALUES (IOFF+11)
              ZLON  = VALUES (IOFF+12)

              ICOUNT = ICOUNT + 1

! First line
              IF (IFOV == 1 .and. ICOUNT < 234 ) THEN
                IAD_ORBIT =  0
                PRE_ZLAT = ZLAT
              END IF
! Second and after
              IF (IFOV == 1 .and. ICOUNT > 234 ) THEN
! COMPARE ZLAT with previous ZLAT
                IF ( ZLAT - PRE_ZLAT > 0.d0 ) IAD_ORBIT =  1
                IF ( ZLAT - PRE_ZLAT < 0.d0 ) IAD_ORBIT = -1
! SET VALUE for next cycle
                  PRE_ZLAT = ZLAT          
              END IF

              IYEAR  = VALUES (IOFF+4)
              IMONTH = VALUES (IOFF+5)
              IDAY   = VALUES (IOFF+6)

! Initialize variables
              sun_gangle=0.d0

              if ((mod( int(iyear),4) == 0).and.( int(imonth) > 2))  then
                doy = mday( int(imonth) ) + int(iday) + 1
              else
                doy = mday( int(imonth) ) + int(iday)
              end if

              sat_zenith=VALUES (IOFF+35)
              sat_azimuth= VALUES (IOFF+36) - 180.d0

              olat = ZLAT
              olon = ZLON
              if(olon>180.d0) olon=olon - 360.d0
              time = real(ihour,8)

              call zensun(doy,time,olat,olon,sun_zenith,sun_azimuth)

              sun_gangle =  &
                acos(       &
                cos( (90.d0 - sat_zenith )*deg2rad ) * &
                cos( (90.d0 - sat_azimuth)*deg2rad ) * &
                cos( sun_zenith           *deg2rad ) * &
                cos( (90.d0 - sun_azimuth)*deg2rad ) + &
                cos( (90.d0 - sat_zenith )*deg2rad ) * &
                sin( (90.d0 - sat_azimuth)*deg2rad ) * &
                cos( sun_zenith           *deg2rad ) * &
                sin( (90.d0 - sun_azimuth)*deg2rad ) + &
                sin( (90.d0 - sat_zenith )*deg2rad ) * &
                sin( sun_zenith           *deg2rad ) &
                   ) * rad2deg

!! Just for check
!              IF(VALUES (IOFF+5)< 8.) THEN
!                WRITE (*,'(a,10(f8.2,1x),15(f8.1,1x),4(f10.2,1x))') &
!                  'CHECK angle: ',&
!                   VALUES (IOFF+4),VALUES (IOFF+5),VALUES (IOFF+6),&
!                   VALUES (IOFF+7),VALUES (IOFF+8),VALUES (IOFF+9),&
!                   ZLAT, ZLON, VALUES (IOFF+13), VALUES (IOFF+37), &
!                   VALUES (IOFF+15),VALUES (IOFF+16), &
!                   VALUES (IOFF+35),VALUES (IOFF+36), &
!                   VALUES (IOFF+41),VALUES (IOFF+45), &
!                   VALUES (IOFF+49),VALUES (IOFF+53), &
!                   VALUES (IOFF+57),VALUES (IOFF+61), &
!                   VALUES (IOFF+65),VALUES (IOFF+69), &
!                   VALUES (IOFF+73),VALUES (IOFF+77), &
!                   VALUES (IOFF+81),VALUES (IOFF+85), &
!                   VALUES (IOFF+89),VALUES (IOFF+93), &
!                   sun_zenith,sun_azimuth,sun_gangle,real(IAD_ORBIT) !,VALUES (IOFF+81),VALUES (IOFF+85)
!              END IF

              IF(IAD_ORBIT==-1 .OR. IAD_ORBIT==1)THEN
                VALUES (IOFF+15) = real(IAD_ORBIT,8) ! set ascending or descending orbit flag in Solar zenith angle
                VALUES (IOFF+16) = sun_gangle        ! set sunglint angle in Solar azimuth angle
              ELSE
                VALUES (IOFF+15) = 0.d0 ! set ascending or descending orbit flag in Solar zenith angle
                VALUES (IOFF+16) = 0.d0 ! set sunglint angle in Solar azimuth angle
              END IF
                    
!* Check for sensible brightness temperatures
              IF( ANY( VALUES(IOFF+42:IOFF+107:5) > 350. .OR.  &
              &        VALUES(IOFF+42:IOFF+107:5) <  50. ) ) THEN
                LREJECT=.TRUE.
                PRINT*, 'Bad AMSR2 radiance(s):',&
                  VALUES(IOFF+42:IOFF+107:5)
              ELSE
                LREJECT=.FALSE.
              END IF

!* Check data validity                    
              IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
              &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
              &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
              &   MOD (IFOV ,I_FOV_THIN ) == 0          .AND. &
              &   ZT6H < 130.0                          .AND. &  ! Simple Check for Ocean
              &   .NOT. LREJECT  ) THEN   

                ! Copy this observation into the output message. Testing showed 
                ! that the copying of the mostly empty and very large VALUES 
                ! array was by far the slowest part of this code. For speed we 
                ! copy only the part actually containing data elements. 
                I_IN      = (IK-1)*IEL + 1
                I_OUT     = I_SUBSET*KTDEXL + 1  
                ZVALUES (I_OUT : I_OUT+KTDEXL-1) = &
                  VALUES (I_IN : I_IN+KTDEXL-1)                

                I_SUBSET = I_SUBSET + 1   
               
              ENDIF
            ENDDO   !DO IK = 1, KSUP (6)

            IF (I_SUBSET > 0) THEN
              KSEC3 (3) = I_SUBSET
              CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                &  KTDLEN, KTDLST, KDLEN, KDATA, KTDEXL, &
                &  KVALS, ZVALUES, CVALS, KBUFL, KBUFR, JERR) 
              IF(JERR.GT.0) CALL EXIT(2)
              CALL PBWRITE (IOUNIT, KBUFR, KBUFL*4, IRET)
            ELSE
              J_SUBSET = J_SUBSET + 1
            ENDIF

          ELSE
            WRITE (*,*) 'Error in BUS012: ', JERR
            WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
          ENDIF
        ENDIF
      ENDDO ! DO WHILE (IRET /= -1) 
      WRITE (*,*) 'End of AMSR2 pre-screening:', I_MESSAGE, &
        '. Omitted sets: ', J_SUBSET

      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP

      END PROGRAM BUFR_SCREEN_AMSR2_1d

      SUBROUTINE ZENSUN(day,time,lat,lon,sun_zenith,sun_azimuth)

      use rttov_const,only: pi,deg2rad
      IMPLICIT NONE

      integer(4) ::  di,day
      real(8)    ::  time,lat,lon
      real(8)    ::  ut,noon
      real(8)    ::  y(5),y2(5),x(2,5),Tx(5,2),xTx(2,2),aTx(5,2),det
      real(8)    ::  tt,eqtime,decang,latsun,lonsun
      real(8),save ::  nday(74),eqt(74),dec(74)
      real(8)    ::  beta(2), beta2(2), a(2,2)
      real(8)    ::  t0,t1,p0,p1,zz,xx,yy
      real(8)    ::  sun_zenith,sun_azimuth
      real(8),parameter :: rad2deg = 1.d0/deg2rad

      data   nday/1.0d0,   6.0d0,  11.0d0,  16.0d0,  21.0d0,&
                 26.0d0,  31.0d0,  36.0d0,  41.0d0,  46.0d0,&
                 51.0d0,  56.0d0,  61.0d0,  66.0d0,  71.0d0,&
                 76.0d0,  81.0d0,  86.0d0,  91.0d0,  96.0d0,&
                101.0d0, 106.0d0, 111.0d0, 116.0d0, 121.0d0,&
                126.0d0, 131.0d0, 136.0d0, 141.0d0, 146.0d0,&
                151.0d0, 156.0d0, 161.0d0, 166.0d0, 171.0d0,&
                176.0d0, 181.0d0, 186.0d0, 191.0d0, 196.0d0,&
                201.0d0, 206.0d0, 211.0d0, 216.0d0, 221.0d0,&
                226.0d0, 231.0d0, 236.0d0, 241.0d0, 246.0d0,&
                251.0d0, 256.0d0, 261.0d0, 266.0d0, 271.0d0,&
                276.0d0, 281.0d0, 286.0d0, 291.0d0, 296.0d0,&
                301.0d0, 306.0d0, 311.0d0, 316.0d0, 321.0d0,&
                326.0d0, 331.0d0, 336.0d0, 341.0d0, 346.0d0,&
                351.0d0, 356.0d0, 361.0d0, 366.0d0/

      data  eqt/ -3.23d0, -5.49d0, -7.60d0, -9.48d0,-11.09d0,&
                -12.39d0,-13.34d0,-13.95d0,-14.23d0,-14.19d0,&
                -13.85d0,-13.22d0,-12.35d0,-11.26d0,-10.01d0,&
                 -8.64d0, -7.18d0, -5.67d0, -4.16d0, -2.69d0,&
                 -1.29d0, -0.02d0,  1.10d0,  2.05d0,  2.80d0,&
                  3.33d0,  3.63d0,  3.68d0,  3.49d0,  3.09d0,&
                  2.48d0,  1.71d0,  0.79d0, -0.24d0, -1.33d0,&
                 -2.41d0, -3.45d0, -4.39d0, -5.20d0, -5.84d0,&
                 -6.28d0, -6.49d0, -6.44d0, -6.15d0, -5.60d0,&
                 -4.82d0, -3.81d0, -2.60d0, -1.19d0,  0.36d0,&
                  2.03d0,  3.76d0,  5.54d0,  7.31d0,  9.04d0,&
                 10.69d0, 12.20d0, 13.53d0, 14.65d0, 15.52d0,&
                 16.12d0, 16.41d0, 16.36d0, 15.95d0, 15.19d0,&
                 14.09d0, 12.67d0, 10.93d0,  8.93d0,  6.70d0,&
                  4.32d0,  1.86d0, -0.62d0, -3.23d0/

      data dec/ -23.06d0,-22.57d0,-21.91d0,-21.06d0,-20.05d0,&
                -18.88d0,-17.57d0,-16.13d0,-14.57d0,-12.91d0,&
                -11.16d0, -9.34d0, -7.46d0, -5.54d0, -3.59d0,&
                 -1.62d0,  0.36d0,  2.33d0,  4.28d0,  6.19d0,&
                  8.06d0,  9.88d0, 11.62d0, 13.29d0, 14.87d0,&
                 16.34d0, 17.70d0, 18.94d0, 20.04d0, 21.00d0,&
                 21.81d0, 22.47d0, 22.95d0, 23.28d0, 23.43d0,&
                 23.40d0, 23.21d0, 22.85d0, 22.32d0, 21.63d0,&
                 20.79d0, 19.80d0, 18.67d0, 17.42d0, 16.05d0,&
                 14.57d0, 13.00d0, 11.33d0,  9.60d0,  7.80d0,&
                  5.95d0,  4.06d0,  2.13d0,  0.19d0, -1.75d0,&
                 -3.69d0, -5.62d0, -7.51d0, -9.36d0,-11.16d0,&
                -12.88d0,-14.53d0,-16.07d0,-17.50d0,-18.81d0,&
                -19.98d0,-20.99d0,-21.85d0,-22.52d0,-23.02d0,&
                -23.33d0,-23.44d0,-23.35d0,-23.06d0/

!
! compute the subsolar coordinates
!

      tt= mod(real(day,8)+time/24.d0-1.d0,365.25d0) +1.d0  ! fractional day number
                                                     ! with 12am 1jan = 1.
      do di = 1, 73
        if ((tt >= nday(di)) .and. (tt <= nday(di+1))) exit
      end do

!============== Perform a least squares regression on doy**3 ==============

      x(1,:) = 1.d0

      if ((di >= 3) .and. (di <= 72)) then
        y(:) = eqt(di-2:di+2)
        y2(:) = dec(di-2:di+2)

        x(2,:) = nday(di-2:di+2)**3
      end if
      if (di == 2) then
        y(1) = eqt(73)
        y(2:5) = eqt(di-1:di+2)
        y2(1) = dec(73)
        y2(2:5) = dec(di-1:di+2)

        x(2,1) = nday(73)**3
        x(2,2:5) = (365.d0+nday(di-1:di+2))**3
      end if
      if (di == 1) then
        y(1:2) = eqt(72:73)
        y(3:5) = eqt(di:di+2)
        y2(1:2) = dec(72:73)
        y2(3:5) = dec(di:di+2)

        x(2,1:2) = nday(72:73)**3
        x(2,3:5) = (365.d0+nday(di:di+2))**3
      end if
      if (di == 73) then
        y(1:4) = eqt(di-2:di+1)
        y(5) = eqt(2)
        y2(1:4) = dec(di-2:di+1)
        y2(5) = dec(2)

        x(2,1:4) = nday(di-2:di+1)**3
        x(2,5) = (365.d0+nday(2))**3
      end if
      if (di == 74) then
        y(1:3) = eqt(di-2:di)
        y(4:5) = eqt(2:3)
        y2(1:3) = dec(di-2:di)
        y2(4:5) = dec(2:3)

        x(2,1:3) = nday(di-2:di)**3
        x(2,4:5) = (365.d0+nday(2:3))**3
      end if

!  Tx = transpose(x)
      Tx(1:5,1)=x(1,1:5)
      Tx(1:5,2)=x(2,1:5)
!  xTx = MATMUL(x,Tx)
      xTx(1,1)= &
        x(1,1)*Tx(1,1)+x(1,2)*Tx(2,1)+x(1,3)*Tx(3,1)+x(1,4)*Tx(4,1)+ &
        x(1,5)*Tx(5,1)
      xTx(1,2)= &
        x(1,1)*Tx(1,2)+x(1,2)*Tx(2,2)+x(1,3)*Tx(3,2)+x(1,4)*Tx(4,2)+ &
        x(1,5)*Tx(5,2)
      xTx(2,1)= &
        x(2,1)*Tx(1,1)+x(2,2)*Tx(2,1)+x(2,3)*Tx(3,1)+x(2,4)*Tx(4,1)+ &
        x(2,5)*Tx(5,1)
      xTx(2,2)= &
        x(2,1)*Tx(1,2)+x(2,2)*Tx(2,2)+x(2,3)*Tx(3,2)+x(2,4)*Tx(4,2)+ &
        x(2,5)*Tx(5,2)

      det = xTx(1,1)*xTx(2,2) - xTx(1,2)*xTx(2,1)
      a(1,1) = xTx(2,2)/det
      a(1,2) = -xTx(1,2)/det
      a(2,1) = -xTx(2,1)/det
      a(2,2) = xTx(1,1)/det

!  aTx = MATMUL(Tx,a)
      aTx(1,1)=Tx(1,1)*a(1,1)+Tx(1,2)*a(2,1)
      aTx(2,1)=Tx(2,1)*a(1,1)+Tx(2,2)*a(2,1)
      aTx(3,1)=Tx(3,1)*a(1,1)+Tx(3,2)*a(2,1)
      aTx(4,1)=Tx(4,1)*a(1,1)+Tx(4,2)*a(2,1)
      aTx(5,1)=Tx(5,1)*a(1,1)+Tx(5,2)*a(2,1)
      aTx(1,2)=Tx(1,1)*a(1,2)+Tx(1,2)*a(2,2)
      aTx(2,2)=Tx(2,1)*a(1,2)+Tx(2,2)*a(2,2)
      aTx(3,2)=Tx(3,1)*a(1,2)+Tx(3,2)*a(2,2)
      aTx(4,2)=Tx(4,1)*a(1,2)+Tx(4,2)*a(2,2)
      aTx(5,2)=Tx(5,1)*a(1,2)+Tx(5,2)*a(2,2)

!  beta = MATMUL(y,aTx)
      beta(1) = y(1)*aTx(1,1)+y(2)*aTx(2,1)+y(3)*aTx(3,1)+ &
                y(4)*aTx(4,1)+y(5)*aTx(5,1)
      beta(2) = y(1)*aTx(1,2)+y(2)*aTx(2,2)+y(3)*aTx(3,2)+ &
                y(4)*aTx(4,2)+y(5)*aTx(5,2)

!  beta2 = MATMUL(y2,aTx)
      beta2(1) = y2(1)*aTx(1,1)+y2(2)*aTx(2,1)+y2(3)*aTx(3,1)+ &
                 y2(4)*aTx(4,1)+y2(5)*aTx(5,1)
      beta2(2) = y2(1)*aTx(1,2)+y2(2)*aTx(2,2)+y2(3)*aTx(3,2)+ &
                 y2(4)*aTx(4,2)+y2(5)*aTx(5,2)

!============== finished least squares regression on doy**3 ==============

      if ((di < 3) .or. (di > 72)) tt = tt + 365.d0

      eqtime=(beta(1) + beta(2)*tt**3)/60.d0
      decang=beta2(1) + beta2(2)*tt**3
      latsun=decang

      ut=time
      noon=12.d0-lon/15.d0                             ! universal time of noon

      lonsun=-15.d0*(ut-12.d0+eqtime)

      t0=(90.d0-lat)*deg2rad
      t1=(90.d0-latsun)*deg2rad

      p0=lon*deg2rad
      p1=lonsun*deg2rad

      zz=cos(t0)*cos(t1)+sin(t0)*sin(t1)*cos(p1-p0)
!  zz2=sin(t0)*sin(t1)+cos(t0)*cos(t1)*cos(p1-p0)
      xx=sin(t1)*sin(p1-p0)
      yy=sin(t0)*cos(t1)-cos(t0)*sin(t1)*cos(p1-p0)

      sun_zenith=90.d0-acos(zz)*rad2deg
      sun_azimuth=atan2(xx,yy)*rad2deg

      RETURN

      END SUBROUTINE ZENSUN
