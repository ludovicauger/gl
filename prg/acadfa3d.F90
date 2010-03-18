      PROGRAM ACADFA3D
#ifdef ALADIN
!     ------------------------------------------------------------------
!
!     ------------------------------------------------------------------
!
!     PURPOSE.
!     --------
!        Prepare academic file for 3D arpege/aladin/alaro/arome/hirlam.
!
!     INTERFACE.
!     ----------
!        PROGRAM ACADFA3D
!
!     METHOD.
!     -------
!        The output is an aladin file containing data as unpacked fields.
!
!     EXTERNALS.
!     ----------
!        FA package
!        SUEFRAME
!
!     REFERENCE.
!     ----------
!        Meteo-France CNRM/GMAP
!
!     AUTHOR.
!     -------
!        Sylvie Malardel from a 2D and 3D version by Pierre Benard and Co
!        + speree and respee by F.Bouttier for cy33t0
!
!     MODIFICATIONS.
!     --------------
!        original: 10-08-1998
!        modified: 07-09-2001 by J. Masek - some cleaning
!        3D version : 05/2008
!
!     ------------------------------------------------------------------
!
!     Parameters for 3D:
!     --------------------------------------------
!
!     NDLUX     = number of longitudes (C+I)
!     NDLON      = number of longitudes (C+I+E)
!     NDGUX     = number of latitudes (C+I)
!     NDGL      = number of latitudes (C+I+E)
!     NBZONL,NBZONG: number of longitudes, latitudes for relaxation zone
!     NFLEV     = number of levels
!     NMSMAX    = meridional truncation
!     NSMAX    = meridional truncation
!     ZDELX     = meridional grid spacing
!     ZDELY     = meridional grid spacing
!     LSPRT     = .F./.T.: T or Tv in spectral / grid point

!     Characteristics of the aladin geometry: 
!     ---------------------------------------
!
!     IROTEQ       : rotation parameter
!     ZLONR, ZLATR : longitude, latitude of reference point of rotation
!     ZBETA        : angle of rotation
!     ISOTRP       : isotropy parameter
!     ZLON1, ZLAT1 : longitude, latitude of South-West corner
!     ZLON2, ZLAT2 : longitude, latitude of North-East corner
!     ZRPK         : projection parameter
!     IGIV0        : reference point for projection parameter
!     ZLON0, ZLAT0 : longitude, latitude of reference point of projection

!     ZDELX, ZDELY : grid spacing
!
!     ZVALH, ZVBH  : vertical functions A, B
!     LMAP         : should be .FALSE. for academic experiments
!     ZWXN, ZWYN   : wave numbers in x, y
!
!     INART        : number of articles for FA file
!
!     Additional variables for the file auto-documentation:
!     -----------------------------------------------------
!
!     IDOM         : written domain parameter
!     ISUBTR       : unpacked subtruncation
!     CLMCA        : frame name
!
!     Miscellaneous tunable variables: 
!     --------------------------------
!
!     CLFILEOUT    : output file name
!
!     Logical unit numbers:       
!     ---------------------
!
!     IULNAM       : namelist unit number
!     IULOUT       : output file unit number
!
!     ------------------------------------------------------------------

USE glkind, ONLY: jpim,jprb
USE YOMOP , ONLY : NCADFORM

      IMPLICIT NONE

      ! constants

      REAL(KIND=jprb), PARAMETER :: ZPI  = 3.14159265358979_jprb
      REAL(KIND=jprb), PARAMETER :: ZRTD = 180._jprb/ZPI  ! rad to deg conversion
      REAL(KIND=jprb), PARAMETER :: ZG = 9.81_jprb

      ! variables

      INTEGER(KIND=jpim) NBZONL,NBZONG, NFLEV, NMSMAX,NSMAX
      INTEGER(KIND=jpim) NDLUX,NDGUX, NDLON,NDGL
      INTEGER(KIND=jpim) NSEFRE
      INTEGER(KIND=jpim) IULNAM, IULOUT
      INTEGER(KIND=jpim) IROTEQ, ISOTRP, IGIV0
      INTEGER(KIND=jpim) IREP, IUFD, IBARI, INIMES, IBARP
      INTEGER(KIND=jpim) IFACTM
      INTEGER(KIND=jpim) INGRIB, INBPDG, INBCSP, ISTRON
      INTEGER(KIND=jpim) IPUILA, IDMOPL, INGRIG, IDOM, ISUBTR, INART
      INTEGER(KIND=jpim) IDATE(11)
      INTEGER(KIND=jpim) I,J, JLEV
      INTEGER(KIND=jpim) IYEAR,IMONTH,IDAY,IHH,IMIN

      REAL(KIND=jprb) ZDELX, ZDELY, ZLX, ZLY
      REAL(KIND=jprb) ZP00, ZT, ZU, ZV, ZQ, ZZ,ZZ1,ZZ2
      REAL(KIND=jprb) ZRPK, ZWXN, ZWYN
      REAL(KIND=jprb) ZBETA, ZLON0, ZLAT0, ZLON1, ZLAT1, ZLON2, ZLAT2, ZLONC, ZLATC
      REAL(KIND=jprb) ZOROG, ZSPT0, ZTS0, ZQS0, ZZ0G, ZALB0, ZEMIS0

      LOGICAL LMAP, LNHDYN, LSPRT
      LOGICAL LALAPHYS
      LOGICAL LQVGRP, LQC, LQI, LQR, LQS, LQG
      LOGICAL LTKE

      LOGICAL LLNOMM, LLERFA, LLIMST
      LOGICAL LLCOSP, LLOUT, LLGARD

      CHARACTER CLMCA*16, CLFILEOUT*40
      CHARACTER CBLOCK*10, YRECFM*6, YRECFM2*8
      CHARACTER YSUM*3

      REAL(KIND=jprb), ALLOCATABLE :: ZVALH(:),  ZVBH(:)
      REAL(KIND=jprb), ALLOCATABLE :: ZOUT (:,:), ZFFT(:,:),ZSPEC(:)
      REAL(KIND=jprb), ALLOCATABLE :: ispecini(:),ispecfin(:)

      NAMELIST/NAM3D/NFLEV,ZDELX,ZDELY, &
     &                NDLON,NDGL,NDLUX,NDGUX,&
     &                NBZONL,NBZONG,&
     &                NMSMAX,NSMAX,&
     &                LNHDYN, &
     &                LQVGRP, LQC, LQI, LQR, LQS, LQG, &
     &                LTKE, &
     &                IYEAR,IMONTH,IDAY,IHH,IMIN

      ! ----------------------------
      ! 1. Set up internal constants
      ! ----------------------------

      ! logical unit numbers:
      IULNAM = 10
      IULOUT = 11
      LLGARD = .FALSE.
      
      ! setup of YOMOP : NCADFORM necessary for sueframe
        NCADFORM=1
      ! not tunable aladin variables => compulsary values:
      CLMCA  = 'CADRE.STANDARD0'
      IROTEQ = 0
      ISOTRP = 1
      IGIV0  = 0
      ZRPK   = 9._jprb

      ! --------------------
      ! 2. Read the namelist
      ! --------------------

      ! 2.1 Set default values for 1D
      NDLUX     = 4
      NDGUX     = 4
      NDLON     = 4
      NDGL        = 4
      NBZONL    = 0
      NBZONG    = 0
      NMSMAX    = 1
      NSMAX    = 1
      NFLEV     = 41
      ZDELX     = 250000._jprb
      ZDELY     = 250000._jprb
      CLFILEOUT = '3D.file'
      LMAP      = .FALSE.
      LNHDYN    = .TRUE.
      ZP00      = 101325._jprb
      LQVGRP    = .TRUE.
      LQC    = .FALSE.
      LQI    = .FALSE.
      LQR    = .FALSE.
      LQS    = .FALSE.
      LQG    = .FALSE.
      LTKE   = .FALSE.
      IYEAR = 2007
      IMONTH=1
      IDAY=31
      IHH= 0
      IMIN=0
      LALAPHYS=.TRUE.

      ! 2.2 Read namelist

      OPEN(IULNAM,FILE='nam3D',STATUS='OLD')
      READ(IULNAM,NAM3D)

      ! 2.3 Compute additional parameters

      ! domain size
      ZLX = ZDELX*NDLON
      ZLY = ZDELY*NDGL
      ZWXN=2._jprb* ZPI/ZLX
      ZWYN=2._jprb * ZPI/ZLY

      ! Set up namelist-deductible variables

      IDOM   = 1
      ISUBTR = 0
      INART  = 6*NFLEV+1
      
      ! ---------------------------------------
      ! Prepare the frame of output FA file
      ! ---------------------------------------

      READ(10,*) CBLOCK

      IF (CBLOCK.NE.'ETA') THEN
         print*,'problem : the block ETA (A and B functions) is not present'
         STOP
      ENDIF

      !  Read vertical coefficients A,B

      ALLOCATE(ZVALH(0:NFLEV))
      ALLOCATE(ZVBH (0:NFLEV))
      READ(10,*)CBLOCK
      DO JLEV = 0,NFLEV
       READ(10,*)ZVALH(JLEV)
       ZVALH(JLEV) = ZVALH(JLEV) / ZP00
!        WRITE(6,*)'JLEV ZVALH=',JLEV,ZVALH(JLEV)
      ENDDO
      READ(10,*)CBLOCK
      DO JLEV = 0,NFLEV
       READ(10,*)ZVBH (JLEV)
!        WRITE(6,*)'JLEV ZVBH=',JLEV,ZVBH(JLEV)
      ENDDO

      ! Default géometrie for LMAP=F

      ZLON0 = 0._jprb /ZRTD
      ZLAT0 = 44._jprb/ZRTD
      ZLONC = 0._jprb /ZRTD
      ZLATC = 45._jprb/ZRTD
      ZLON1 = 0._jprb /ZRTD
      ZLAT1 = 43._jprb/ZRTD
      ZLON2 = 0._jprb /ZRTD
      ZLAT2 = 45._jprb/ZRTD


      ! ----------------------
      ! 4. Prepare output file
      ! ----------------------
      print*,'ZP00=',ZP00
      ! 4.1 Define the frame for fa file

      CALL SUEFRAME(CLMCA,LMAP,NMSMAX,NSMAX,NDGL,NDLON,&
     &               LLGARD,IROTEQ,ZLON0,ZLAT0,ZLONC,ZLATC,&
     &               ZDELX,ZDELY,&
     &               ZLON1,ZLAT1,ZLON2,ZLAT2,ZRPK,&
     &               ZLX,ZLY,ZWXN,ZWYN,&
     &               1,NDLUX,1,NDGUX,NBZONL,NBZONG,NFLEV,&
     &               ZP00,ZVALH,ZVBH,IDOM,ISUBTR)

      ! 4.2 Open the fa file

      IUFD   = IULOUT
      LLNOMM = .TRUE.
      LLERFA = .TRUE.
      LLIMST = .FALSE.
      INIMES = 2
      IBARP  = INART
      
!      IFACTM = 1
!      CALL LFIFMD(IFACTM)

      IBARI = 0

      CALL FAITOU(IREP,IUFD,LLNOMM,CLFILEOUT,'NEW', &
     &            LLERFA,LLIMST,INIMES,IBARP,IBARI,CLMCA)

      IF (IREP .NE. 0) STOP


      ! 4.4 Impose no GRIB encoding (no packing)
                                                                                
      INGRIG = 0
      CALL FAVEUR(IREP,IUFD,INGRIB,INBPDG,INBCSP, &
     &  ISTRON,IPUILA,IDMOPL)
      IF (IREP .NE. 0) STOP
        print*,'IREP=',IREP
        print*,'IUFD=',IUFD
        print*,'INGRIB=',INGRIB
        print*,'INBPDG=',INBPDG
        print*,'INBCSP=',INBCSP
        print*,'ISTRON=',ISTRON
        print*,'IPUILA=',IPUILA
        print*,'IDMOPL=',IDMOPL
      CALL FAGOTE(IREP,IUFD,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
      IF (IREP .NE. 0) STOP

      ! 4.3 Initialize the date
      IDATE(1)  = IYEAR
      IDATE(2)  = IMONTH
      IDATE(3)  = IDAY
      IDATE(4)  = IHH
      IDATE(5)  = IMIN
      IDATE(6)  = 1
      IDATE(7)  = 0
      IDATE(8)  = 0
      IDATE(9)  = 0
      IDATE(10) = 0
      IDATE(11) = 0

      CALL FANDAR(IREP,IUFD,IDATE)
      IF (IREP .NE. 0) STOP

      ! ----------------------------
      ! 5. Write data for ATMOSPHERE
      ! ----------------------------

      READ(10,*) CBLOCK

      IF (CBLOCK.NE.'ATMOSPHERE') THEN
         print*,'problem : the block ATMOSPHERE is not present'
         STOP
      ENDIF

      !  Preparation for GP fields
      !
      LLCOSP = .FALSE.      
      ALLOCATE(ZOUT (NDLON,NDGL))
      ZOUT(:,:) = 0._jprb


      ! 5.1 Grid point surface geopotential
      !
      ! orography / surface geopotential
      !
      READ(10,*)
      READ(10,*)ZOROG
      DO I = 1,NDLON
      DO J = 1,NDGL
      ZOUT (I,J) = ZOROG*ZG
      ENDDO
      ENDDO

      ! write orography
      WRITE(6,'(A)') '--------------------'
      WRITE(6,'(A)') 'GRIDPOINT OROGRAPHY:'
      WRITE(6,'(A)') '--------------------'
      WRITE(6,'(3F10.2)') ZOUT(1,1)


      CALL FAIENC(IREP,IUFD,'SURF',1,'GEOPOTENTIEL',ZOUT,LLCOSP)
      IF (IREP .NE. 0) STOP    
      !  
      DEALLOCATE (ZOUT)  


      ! Preparation for spectral fields

      allocate(ispecini(0:NSMAX))
      allocate(ispecfin(0:NSMAX))
      ispecini=0
      ispecfin=0

      call sutrans3D(ndlon,ndgl,ndgux,NMSMAX,NSMAX,ispecini,ispecfin,NSEFRE)

      ALLOCATE(ZSPEC (NSEFRE))
      ALLOCATE(ZFFT (NDLON,NDGL)  )
      
      LLCOSP =.TRUE.  

      !
      ! 5.2 Spectral Surface Geopotential
      ! 
      DO I = 1,NDLON
      DO J = 1,NDGL
        ZFFT(I,J) = ZOROG*ZG
      ENDDO
      ENDDO

      ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
      call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)

      CALL FAIENC (IREP,IUFD,'SPECSURF',1,'GEOPOTEN',ZSPEC,LLCOSP)

      ! 5.3 Spectral Surface Pressure

      READ(10,*)
      READ(10,*)ZSPT0
      DO I = 1,NDLON
      DO J = 1,NDGL
        ZFFT(I,J) = ZSPT0
      ENDDO
      ENDDO

      ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
      call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
   
      CALL FAIENC(IREP,IUFD,'SURF',1,'PRESSION',ZSPEC,LLCOSP)

      ! 5.4 Spectral U-Wind
             
      READ(10,*)

      DO JLEV =1, NFLEV

         READ(10,*) ZU 
         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = ZU
         ENDDO
         ENDDO

!         WRITE (6,*)'JLEV UWIND',JLEV,ZFFT(1,1)

         ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
     
         CALL FAIENC (IREP,IUFD,'S',JLEV,'WIND.U.PHYS',ZSPEC,LLCOSP)

      END DO

      ! 5.5 Spectral V-Wind
             
      READ(10,*)

      DO JLEV =1, NFLEV

         READ(10,*) ZV 
         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = ZV
         ENDDO
         ENDDO

!         WRITE (6,*)'JLEV VWIND',JLEV,ZFFT(1,1)

         ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
     
         CALL FAIENC (IREP,IUFD,'S',JLEV,'WIND.V.PHYS',ZSPEC,LLCOSP)

      END DO

      ! 5.6 Spectral Temperature
             
      READ(10,*)

      DO JLEV =1, NFLEV

         READ(10,*) ZT 
         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = ZT
         ENDDO
         ENDDO

!!!! bulle en temperature

!! phys2

!KLEMP3D- phys2
!if ((JLEV>=48)) then
!         ZFFT(15,15) = ZT+2.
!endif
!KLEMP3D- phys2- grand domaine-skewed
!if ((JLEV>=48)) then
!         ZFFT(15,15) = ZT+2.
!endif
!KLEMP3D- phys2- grand domaine
!if ((JLEV>=48)) then
!         ZFFT(49,49) = ZT+2.
!endif
!KLEMP3D- phys2-dx=500m
!if ((JLEV>=48)) then
!do I=81,85
!do J=81,85
!         ZFFT(I,J) = ZT+2.
!end do
!end do
!endif
!KLEMP3D- phys2-dx=250m
!if ((JLEV>=48)) then
!do I=161,170
!do J=161,170
!         ZFFT(I,J) = ZT+2.
!end do
!end do
!endif

!KLEMP3D- phys3-dx=500m
!if ((JLEV>=48)) then
!do I=81,90
!do J=81,90
!         ZFFT(I,J) = ZT+2.
!end do
!end do
!endif

!KLEMP3D- phys3-dx=2500m
if ((JLEV>=48)) then
do I=15,16
do J=15,16
         ZFFT(I,J) = ZT+2._jprb
end do
end do
endif

!KLEMP3D- phys3-dx=250m
!if ((JLEV>=48)) then
!do I=161,180
!do J=161,180
!         ZFFT(I,J) = ZT+2.
!end do
!end do
!endif

!KLEMP3D- phys4-dx=500m
!if ((JLEV>=48)) then
!do I=81,90
!do J=81,90
!        ZFFT(80,80) = ZT+2.
!end do
!end do
!endif

!KLEMP3D- phys5-dx=2500m (3pts)
!if ((JLEV>=48)) then
!do I=14,16
!do J=14,16
!         ZFFT(I,J) = ZT+2.
!end do
!end do
!endif

!KLEMP3D- phys2_big
!if ((JLEV>=48)) then
!do I=1,NDLON
!do J=1,NDGL
!         ZFFT(I,J) = ZT+2.*exp( -(REAL(KIND=jprb)(I)-15.)**2/(5.)**2 )* exp( -(REAL(J)-15.)**2/(5.)**2 )
!end do
!end do
!endif
!KLEMP3D- phys2_big2
!if ((JLEV>=48)) then
!do I=13,18
!do J=13,18
!         ZFFT(I,J) = ZT+2.
!end do
!end do
!endif

!         WRITE(6,*)'JLEV TEMPE',JLEV,ZFFT(1,1)

         ZFFT(:,:)=ZFFT(:,NDGL:1:-1)    
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
     
         CALL FAIENC (IREP,IUFD,'S',JLEV,'TEMPERATURE',ZSPEC,LLCOSP)

      END DO

      ! 5.6 Specific Humidity (spectral or grid point)
        
      READ(10,*)

      DO JLEV =1, NFLEV

         READ(10,*) ZQ
         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = ZQ
         ENDDO
         ENDDO

!!!! dirac d'humidité
!! phys4
!if ((JLEV>=58)) then
!         ZFFT(15,15) = ZQ+ZQ/4.
!endif
!KLEMP3D- phys2- test qv NFLEV
!if ((JLEV==NFLEV)) then
!         DO I = 1,NDLON
!         DO J = 1,NDGL
!!if ((I /= 15).AND.(J /= 15)) then
!if ((I == 15).AND.(J == 15)) then
!            ZFFT(I,J) = 0.
!endif
!         ENDDO
!         ENDDO
!endif
!
!         WRITE(6,*)'JLEV HUMI',JLEV,ZFFT(1,1)

  IF(.NOT. LQVGRP) THEN    

             CALL FAIENC (IREP,IUFD,'S',JLEV,'QV.GP',ZFFT ,.FALSE.)

         ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
     
         CALL FAIENC (IREP,IUFD,'S',JLEV,'HUMI.SPECIFI',ZSPEC,LLCOSP)

  ELSE
print*,'maxval(ZFFT)=',maxval(ZFFT)
print*,'minval(ZFFT)=',minval(ZFFT)
         CALL FAIENC (IREP,IUFD,'S',JLEV,'HUMI.SPECIFI',ZFFT ,.FALSE.)
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
         call spec2real(kind=jprb)3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
         CALL FAIENC (IREP,IUFD,'S',JLEV,'HUMI.SPEC.AR',ZFFT ,.FALSE.)
print*,'maxval(ZFFT)_AR=',maxval(ZFFT)
print*,'minval(ZFFT)_AR=',minval(ZFFT)
  ENDIF

      END DO

        ! 5.8 NH fields if LNHDYN

      IF (LNHDYN) THEN
      !  Pressure Departure

      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
     
         CALL FAIENC (IREP,IUFD,'S',JLEV,'PRESS.DEPARTURE',ZSPEC,LLCOSP)

      END DO

          ! Vertical divergence
      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         ZFFT(:,:)=ZFFT(:,NDGL:1:-1)
         call real(kind=jprb)2spec3D(ndlon,ndgl,nsefre,nmsmax,nsmax,ispecini,ispecfin,ZFFT, ZSPEC)
     
         CALL FAIENC (IREP,IUFD,'S',JLEV,'VERTIC.DIVERGENC',ZSPEC,LLCOSP)

      END DO
      ENDIF
      !
      ! 5.9 hydrometeors (grid point)
      !pluie  

       IF (LQC) THEN
      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         CALL FAIENC (IREP,IUFD,'S',JLEV,'CLOUD_WATER',ZFFT ,.FALSE.)

       END DO
       ENDIF 

       IF (LQR) THEN
      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         CALL FAIENC (IREP,IUFD,'S',JLEV,'RAIN',ZFFT ,.FALSE.)

       END DO
       ENDIF 

       IF (LQI) THEN
      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         CALL FAIENC (IREP,IUFD,'S',JLEV,'ICE_CRYSTAL',ZFFT ,.FALSE.)

       END DO
       ENDIF 

       IF (LQS) THEN
      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         CALL FAIENC (IREP,IUFD,'S',JLEV,'SNOW',ZFFT ,.FALSE.)

       END DO
       ENDIF 

       IF (LQG) THEN
      DO JLEV =1, NFLEV

         DO I = 1,NDLON
         DO J = 1,NDGL
            ZFFT(I,J) = 0._jprb
         ENDDO
         ENDDO

         CALL FAIENC (IREP,IUFD,'S',JLEV,'GRAUPEL',ZFFT ,.FALSE.)

       END DO
       ENDIF 

      ! Finish 3D-spectral data
      !  
      DEALLOCATE (ZFFT)  
      DEALLOCATE (ZSPEC)  

      ! ----------------------------
      ! 7. Write data for SURFACE
      ! ----------------------------
      !
      ! Surface fields if Arpege/Aladin physics

      READ(10,*) CBLOCK

      IF (CBLOCK.NE.'SURFACE') THEN
         print*,'the block SURFACE is not present'
      ELSE
      !  Preparation for GP fields
      !
      LLCOSP = .FALSE.      
      ALLOCATE(ZOUT (NDLON,NDGL))
      ZOUT(:,:) = 0._jprb

      
        ! Surf Temperature
      READ(10,*)
      READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'TEMPERATURE',ZOUT,LLCOSP)

        ! Snow reservoir
      READ(10,*)
      READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'RESERV.NEIGE',ZOUT,LLCOSP)

        ! Water reservoir
      READ(10,*)
      READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'RESERV.EAU',ZOUT,LLCOSP)
     
        ! 5.2.4 Roughness length * g
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'Z0.FOIS.G',ZOUT,LLCOSP)

        ! 5.2.5 Albedo
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'ALBEDO',ZOUT,LLCOSP)

        ! 5.2.6 Emissivity
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'EMISSIVITE',ZOUT,LLCOSP)

        ! 5.2.7 Std Dev of Orography
        ! 5.2.6 Emissivity
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'ET.GEOPOTENTIEL',ZOUT,LLCOSP)

        ! 5.2.8 Anisotropy of orography variance
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'VAR.GEOP.ANI',ZOUT,LLCOSP)
     
        ! 5.2.9 Direction of orography variance
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'VAR.GEOP.DIR',ZOUT,LLCOSP)

        ! 5.2.10 Land/sea mask
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'IND.TERREMER',ZOUT,LLCOSP)
      
      ! 5.3 Soil fields if physics and ISBA

      IF ( LALAPHYS) THEN
      
        ! 5.3.1 Deep temperature
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'PROF',JLEV,'TEMPERATURE',ZOUT,LLCOSP)

        ! 5.3.2 Deep water reservoir
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'PROF',JLEV,'RESERV.EAU',ZOUT,LLCOSP)

        ! 5.3.3 JV addition of deep ice reservoir
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'PROF',JLEV,'RESERV.GLACE',ZOUT,LLCOSP)

        ! 5.3.4 JV addition of surface resorvoir
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'RESERV.INTER',ZOUT,LLCOSP)

        ! 5.3.4 JV addition of surface resorvoir
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'RESERV.GLACE',ZOUT,LLCOSP)

        ! 5.3.5 JV addition of ISBA field (indicative of surface cover)
        ! 5.3.6 JV addition of ISBA field (can not be 0 !!!)
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'IND.VEG.DOMI',ZOUT,LLCOSP)

        ! 5.3.6 JV addition of ISBA field (can not be 0 !!!)
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'RESI.STO.MIN',ZOUT,LLCOSP)

        ! 5.3.7 JV addition of isba field
        ! 5.3.6 JV addition of ISBA field (can not be 0 !!!)
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'PROP.ARGILE',ZOUT,LLCOSP)

        ! 5.3.8 JV addition of ISBA field
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'PROP.SABLE',ZOUT,LLCOSP)

        ! 5.3.9 JV addition of ISBA field
        ! 5.3.8 JV addition of ISBA field
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'EPAIS.SOL',ZOUT,LLCOSP)

        ! 5.3.10 JV addition of ISBA field
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'IND.FOLIAIRE',ZOUT,LLCOSP)

        ! 5.3.11 JV addition of ISBA field
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'RES.EVAPOTRA',ZOUT,LLCOSP)

        ! 5.3.12 JV addition of roughness length for sensible heat
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'GZ0.THERM',ZOUT,LLCOSP)
     
        ! 5.3.13 Vegetation index
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'PROP.VEGETAT',ZOUT,LLCOSP)

        ! 5.3.14 Snow albedo
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'ALBEDO NEIGE',ZOUT,LLCOSP)

        ! 5.3.15 Snow density
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'DENSIT.NEIGE',ZOUT,LLCOSP)

        ! 5.3.16 raw soil albedo
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'ALBEDO.SOLNU',ZOUT,LLCOSP)

        ! 5.3.17 veg albedo
        READ(10,*)
        READ(10,*)ZZ
        DO I = 1,NDLON
        DO J = 1,NDGL
          ZOUT(I,J) = ZZ
        ENDDO
        ENDDO

        CALL FAIENC(IREP,IUFD,'SURF',JLEV,'ALBEDO.VEG',ZOUT,LLCOSP)

        ENDIF 
        DEALLOCATE (ZOUT)

     ENDIF

      !
      ! ---------
      ! 8. Finish
      ! ---------

      ! 8.1 Close the FA file
      WRITE(6,*)'FERMETURE DU FICHIER FA'
      LLOUT = .FALSE.
      CALL LFILAF(IREP,IUFD,LLOUT)
      CALL FAIRME(IREP,IUFD,'UNKNOWN')

      ! 8.2 The end

      IUFD   = IULOUT
      LLNOMM = .TRUE.
      LLERFA = .TRUE.
      LLIMST = .FALSE.
      INIMES = 2
      IBARP  = INART

      CALL FAITOU(IREP,IUFD,LLNOMM,CLFILEOUT,'UNKNOWN', &
     &            LLERFA,LLIMST,INIMES,IBARP,IBARI,CLMCA)


      DEALLOCATE(ZVALH)
      DEALLOCATE(ZVBH)


      WRITE(6,*)
      WRITE(6,'(A)') 'END OF ACADFA'
      CLOSE (6)
      CLOSE(10)
   STOP
#endif
   END PROGRAM ACADFA3D
