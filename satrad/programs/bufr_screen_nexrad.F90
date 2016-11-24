      PROGRAM BUFR_SCREEN_NEXRAD        
      
      USE PARKIND1  ,ONLY : JPIM     ,JPRD
!      USE YOMLUN    ,ONLY : NULOUT, NULERR
      USE BUFR_MODULE
      USE GRIB_API

      IMPLICIT NONE

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input NEXRAD rain data for direct 4D-Var assimilation.
!
!     METHOD
!     ------
!     Decode input NEXRAD BUFR file, average onto model Gaussian grid, screen, 
!     and write out to new bufr file.
!
!
!     AUTHOR:   P. Lopez, ECMWF, December 2008
!
!     EXTERNALS.
!     ----------
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL NXLONLAT  (Lat, Lon on NEXRAD original 4-km polar-stereog. grid)
!
!     MODS
!     ----     
! 
!     P. Lopez, ECMWF, July 2010  : New version with GRIB_API and tighter checks on times.
!     P. Lopez, ECMWF, March 2011 : Use Julian time for time slot identification.
!     A. Geer,  ECMWF, Oct 2013   : Missing data checks.
!     P. Lopez, ECMWF, July 2016  : Rewritten grid matching algorithm to account for the fact that
!                                   input BUFR data may no longer be properly ordered on the grid.
!
! ----------------------------------------------------------------------------------------
!
! Number of hourly precip fields in input BUFR file
      INTEGER (KIND=JPIM) :: NDATES
! Precipitation accumulation length (should be a multiple of 3600 seconds, up to 43200)
      INTEGER (KIND=JPIM) :: NPRACCL
      
      INTEGER(KIND=JPIM), PARAMETER :: NXMIN=-13500, NXMAX=-5900, NYMIN=1900, NYMAX=5800

      INTEGER (KIND=JPIM) :: IUNIT, IUNIT2, I_MESSAGE, I_SUBSET, IEL, IK, IC, NFILES
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLENG
      INTEGER (KIND=JPIM) :: ICHAN, II, JJ, JFOUND, JX, JY, IE, II0, ISPAN, J 

      INTEGER (KIND=JPIM)              :: IDGL, ILENP, IFILE
      INTEGER (KIND=JPIM) ,ALLOCATABLE :: ILOEN(:), ILAT_PTR(:)
      INTEGER (KIND=JPIM)              :: I_GRID_PTR, JLON, JLAT, &
      	                                & KLEN_ONE_FIELD, NPTGG, KP, KLONGG

      REAL (KIND=JPRD) ,ALLOCATABLE :: ZALAT(:), ZARESOL(:), Z1DX(:)
      REAL (KIND=JPRD) ,ALLOCATABLE :: ZLATLON(:,:), ZDLAT(:) 
      REAL (KIND=JPRD)              :: ZPI, ZPI180, ZRDTODG, ZZLON, ZMISSING

      INTEGER(KIND=JPIM)            :: NX0, NY0, NX, NY, ITRBYT, JGR, NRADOBS
      INTEGER(KIND=JPIM)            :: I, INEW, NPT0, NPT1, ILON, ILAT, NRADTOT
      INTEGER(KIND=JPIM), PARAMETER :: KSPAN1=1, KSPAN2=7
      INTEGER(KIND=JPIM)            :: IGRIB, IGRBCODE

      INTEGER(KIND=JPIM), ALLOCATABLE :: NPTOK(:), NPTBOX(:), IGLOB(:,:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: IYEAR(:), IMONTH(:), IDAY(:), IHOUR(:), NPT2(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: NOBSACC(:), ILONRAD(:), ILATRAD(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZRAIN(:), ZRAIN_SIG(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZRAINOBSA(:), ZRAINOBSA_SIG(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZRAINOBS(:), ZRAINOBS_SIG(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONX(:), ZLATX(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONRADG(:), ZLATRADG(:), ZLSM_NXRD(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONRADG2(:,:), ZLATRADG2(:,:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONRAD(:,:), ZLATRAD(:,:) ,ZRAININ(:,:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZOROG(:), ZOROG_STDV(:), ZRAIN_NEW(:), ZRAIN_ING(:)
      REAL(KIND=JPRD)                 :: ZRAINTMP, ZRAIN_SIG_TMP, ZZRAIN
      REAL(KIND=JPRD)                 :: ALAT1,ALON1,ALONV
      REAL(KIND=JPRD)                 :: ZLAT1, ZLAT2, ZLAT3, ZCONV, ZLON
      REAL(KIND=JPRD)                 :: ZTOT2(KSPAN2), ZTOTR(KSPAN2)
      REAL(KIND=JPRD)                 :: ZRAIN2(KSPAN2), ZRAINX(KSPAN2)
      REAL(KIND=JPRD)                 :: ZTIMEO, ZTIME1, ZTIME2, ZSOURCE, ZSTAT
      INTEGER(KIND=JPIM)              :: IIYEAR,IIMONTH,IIDAY,IIHOUR,IPT
      INTEGER(KIND=JPIM)              :: JCOUNT,KDATES,IDATE
      INTEGER(KIND=JPIM)              :: KDATE1,KDATE2,KSEC,KYYYYMMDD
      INTEGER(KIND=JPIM)              :: NSUBS,NPACK,KERR,ILEN,IMESSAGE
      INTEGER(KIND=JPIM)              :: ILON0, ILAT0
      INTEGER(KIND=JPIM)              :: IORIG,IPTYP
      LOGICAL, ALLOCATABLE            :: LDOMUS(:), LLTEST(:)
      LOGICAL  LREMOV0, LREMOV2, LNOMISS, LBULL
      CHARACTER :: CFILENAME*10, CFILEOUT*120
      
! Time functions (Julian day and time)
      INTEGER(KIND=JPIM) :: NDD,NMM,NCCAA,NAA,NAMD,NZZAA,NZZMM
      REAL(KIND=JPRD)    :: RJUDAT,RTIME,RINCDAY
      INTEGER(KIND=JPIM) :: KGRDAT,KAAAA,KMM,KDD,KSS
      INTEGER(KIND=JPIM) :: KCENT,KYEARC,KMONTH,KDAY
      
      NDD(KGRDAT)  =MOD(KGRDAT,100)
      NMM(KGRDAT)  =MOD((KGRDAT-NDD(KGRDAT))/100,100)
      NCCAA(KGRDAT)=KGRDAT/10000
      NAA(KGRDAT)=MOD(NCCAA(KGRDAT),100)
      NAMD(KGRDAT)=MOD(KGRDAT,1000000)
      NZZAA(KAAAA,KMM)=KAAAA-( (1-SIGN(1,KMM-3))/2 )
      NZZMM(KMM)=KMM+6*(1-SIGN(1,KMM-3))
      RJUDAT(KAAAA,KMM,KDD)=1720994.5_JPRD + REAL(&
        &2-NZZAA(KAAAA,KMM)/100 + (NZZAA(KAAAA,KMM)/100)/4 &
      &+ INT(365.25_JPRD*REAL(NZZAA(KAAAA,KMM),JPRD))&
      &+ INT(30.601_JPRD*REAL(NZZMM(KMM)+1,JPRD))&
      &+ KDD,JPRD)
      RTIME(KAAAA,KMM,KDD,KSS,RINCDAY)=(RJUDAT(KAAAA,KMM,KDD)-2451545._JPRD)&
          &*RINCDAY+REAL(KSS,JPRD)

!=============================================================================
! Constants
      CALL BUFR_ALLOC
      ZPI = 4.0_JPRD*ATAN(1.0_JPRD)
      ZPI180 = ZPI / 180._JPRD
      ZRDTODG = 180._JPRD/ ZPI
      ZMISSING = -999._JPRD

! Precipitation conversion factor from m/s to mm/h
      ZCONV=3600._JPRD*1000._JPRD

      READ(5,*) NFILES, NPRACCL, KDATE1, KDATE2
      PRINT*,'Number of BUFR files to be read =',NFILES
      PRINT*,'Precipitation accumulation length =',NPRACCL,' seconds'

! Convert input range of dates to Julian times
      KYYYYMMDD = KDATE1/100
      KSEC=MOD(KDATE1,100)*3600
      ZTIME1 = RTIME(NCCAA(KYYYYMMDD),NMM(KYYYYMMDD),NDD(KYYYYMMDD),KSEC,86400._JPRD)
      KYYYYMMDD = KDATE2/100
      KSEC=MOD(KDATE2,100)*3600
      ZTIME2 = RTIME(NCCAA(KYYYYMMDD),NMM(KYYYYMMDD),NDD(KYYYYMMDD),KSEC,86400._JPRD)

! Total number of hourly NEXRAD time slots to be treated
      NDATES=NFILES*6
      PRINT*,'Number of times=',NDATES

! Open output BUFR file
      IRET=0
      CALL PBOPEN(IUNIT2,'nexrad_rr.psc','W',IRET)
      IF( IRET /= 0 ) THEN
        IF(IRET == -1) PRINT*,'OPEN FAILED'
        IF(IRET == -2) PRINT*,'INVALID FILE NAME'
        IF(IRET == -3) PRINT*,'INVALID OPEN MODE SPECIFIED'
        CALL EXIT(1)
      ENDIF

! -----------------------------------------------------------------------------
!* read NEXRAD GRIB Land/Sea mask (4-km polar-stereographic grid)

      ALLOCATE(IGLOB(NXMIN:NXMAX,NYMIN:NYMAX))
      ALLOCATE(ZLATRADG2(NXMIN:NXMAX,NYMIN:NYMAX))
      ALLOCATE(ZLONRADG2(NXMIN:NXMAX,NYMIN:NYMAX))
      IGLOB(:,:)=-1
      ZLATRADG2(:,:)=-999.
      ZLONRADG2(:,:)=-999.

      IFILE=8
      JCOUNT=0
    
      CALL GRIB_OPEN_FILE(IFILE,'nexrad_lsm.grb','R')
    
! Loop on all the messages in a file.
    
      CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      DO WHILE (IRET /= GRIB_END_OF_FILE)
        JCOUNT=JCOUNT+1
        PRINT *, "===== Message #",JCOUNT
        CALL GRIB_GET(IGRIB,'paramId',IGRBCODE)
        PRINT*,'Reading GRIB field ',IGRBCODE

        IF (IGRBCODE == 172) THEN
          CALL GRIB_GET(IGRIB,'numberOfPoints',NPT0)
          CALL GRIB_GET(IGRIB,'latitudeOfFirstGridPointInDegrees',ALAT1)
          CALL GRIB_GET(IGRIB,'longitudeOfFirstGridPointInDegrees',ALON1)
          CALL GRIB_GET(IGRIB,'orientationOfTheGridInDegrees',ALONV)
          CALL GRIB_GET(IGRIB,'Nx',NX0)
          CALL GRIB_GET(IGRIB,'Ny',NY0)
          CALL GRIB_SET(IGRIB,'missingValue',ZMISSING)

          PRINT*,'Number of points in NEXRAD LSM field =',NPT0

          IF (ALONV < 0.0_JPRD) ALONV = 360._JPRD + ALONV
          PRINT*,ALAT1,ALON1,ALONV

          ALLOCATE(ZLSM_NXRD(NPT0))        
          ALLOCATE(ZLONRADG(NPT0))        
          ALLOCATE(ZLATRADG(NPT0))        
      
          CALL GRIB_GET(IGRIB,'values',ZLSM_NXRD)
            
! Compute longitude and latitude on original 4-km polar-stereographic grid
          CALL NXLONLAT(NPT0,ALAT1,ALON1,ALONV,NX0,NY0,&
                      & ZLONRADG,ZLATRADG)

          ! Global index on full original grid as a function of Lon, Lat indices (hundredths of degree).
          DO J=1,NPT0
            ILON = NINT(ZLONRADG(J)*100)
            ILAT = NINT(ZLATRADG(J)*100)
            IGLOB(ILON,ILAT) = J
            ZLONRADG2(ILON,ILAT) = ZLONRADG(J)
            ZLATRADG2(ILON,ILAT) = ZLATRADG(J)
          ENDDO
          PRINT*,'IGLOB index Min/Max=',MINVAL(IGLOB),MAXVAL(IGLOB)

          DEALLOCATE(ZLONRADG, ZLATRADG)  

        ENDIF

        CALL GRIB_RELEASE(IGRIB)
        CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      END DO 
    
      CALL GRIB_CLOSE_FILE(IFILE)
      
70    CONTINUE

! ===========================================================================
!* read NEXRAD GRIB orography

      IFILE=8
      JCOUNT=0
    
      CALL GRIB_OPEN_FILE(IFILE,'nexrad_orog.grb','R')
    
! Loop on all the messages in a file.
    
      CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      DO WHILE (IRET /= GRIB_END_OF_FILE)
        JCOUNT=JCOUNT+1
        print *, "===== Message #",JCOUNT
        CALL GRIB_GET(IGRIB,'numberOfPoints',NPT1)
        IF (NPT1 /= NPT0) THEN
          PRINT*,'Mismatching number of points between LSM and OROG:',NPT0,NPT1
          CALL EXIT(1)
        ENDIF
        CALL GRIB_GET(IGRIB,'paramId',IGRBCODE)
        CALL GRIB_SET(IGRIB,'missingValue',ZMISSING)
    
! Orography (meters)
        IF (IGRBCODE == 129) THEN
          PRINT*,'Number of NEXRAD orography points=',NPT0
          ALLOCATE(ZOROG(NPT0))
          CALL GRIB_GET(IGRIB,'values',ZOROG)
          PRINT*,'Min/Max ZOROG     :',MINVAL(ZOROG),MAXVAL(ZOROG)

! Orography standard deviation (meters)
        ELSEIF (IGRBCODE == 160) THEN
          ALLOCATE(ZOROG_STDV(NPT0))
          CALL GRIB_GET(IGRIB,'values',ZOROG_STDV)
          PRINT*,'Min/Max ZOROG_STDV :',MINVAL(ZOROG_STDV),MAXVAL(ZOROG_STDV)
        ENDIF
                  
        CALL GRIB_RELEASE(IGRIB)
        CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      END DO 
    
      CALL GRIB_CLOSE_FILE(IFILE)
      
90    CONTINUE

      ALLOCATE(ZRAIN_NEW(NPT0))
      ALLOCATE(ZRAIN_ING(NPT0))
      ALLOCATE(LDOMUS(NPT0))

!--------------------------------------------------------------------------
! Read template GRIB file to get Gaussian Grid information
! --------------------------------------------------------

      IFILE=8
      JCOUNT=0
    
      CALL GRIB_OPEN_FILE(IFILE,'template_gg.grb','R')
    
! Loop on all the messages in a file.
    
      CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      DO WHILE (IRET /= GRIB_END_OF_FILE)
        JCOUNT=JCOUNT+1
        print *, "===== Message #",JCOUNT
        CALL GRIB_GET(IGRIB,'paramId',IGRBCODE)

        IF (IGRBCODE == 172) THEN
          CALL GRIB_GET(IGRIB,'numberOfPoints',NPTGG)
          CALL GRIB_GET(IGRIB,'PLPresent',KP)
          PRINT*,'KP = ',KP

          IF (KP == 1) THEN
! Reduced Gaussian grid
            CALL GRIB_GET_SIZE(IGRIB,'pl',IDGL)
            PRINT*,'There are ', IDGL, ' Gaussian latitudes'
            ALLOCATE(ILOEN(0:IDGL+1))
! Get number of points on each Gaussian latitude circle
            CALL GRIB_GET(IGRIB,'pl',ILOEN(1:IDGL))
          ELSE
! Full Gaussian grid
            CALL GRIB_GET(IGRIB,'Nj',IDGL)
            PRINT*,'There are ', IDGL, ' Gaussian latitudes'
            ALLOCATE(ILOEN(0:IDGL+1))
! Get number of points on each Gaussian latitude circle
            CALL GRIB_GET(IGRIB,'Ni',KLONGG)
            ILOEN(:) = KLONGG
          ENDIF 

          ILOEN(0)      = ILOEN(2)
          ILOEN(IDGL+1) = ILOEN(IDGL-1)
!          PRINT*,'ILOEN = ',ILOEN

          ALLOCATE(ILAT_PTR(IDGL))
          ALLOCATE(ZARESOL(0:IDGL+1))
          ALLOCATE(Z1DX(IDGL))
          ALLOCATE(ZDLAT(IDGL-1))
          
          I_GRID_PTR = 1
          DO JJ = 1,IDGL
            ILAT_PTR(JJ) = I_GRID_PTR
            ZARESOL(JJ)   = 360.0D0/ILOEN(JJ)
!--   Note the longitudal wrap around
            I_GRID_PTR   = I_GRID_PTR + ILOEN(JJ)  
          ENDDO
                
          KLEN_ONE_FIELD = 0
          DO JJ= 1,IDGL
            KLEN_ONE_FIELD = KLEN_ONE_FIELD + ILOEN(JJ)
          ENDDO 
                            
          WRITE(*,*)'FIELD LENGTH : ',&
            KLEN_ONE_FIELD,' (AS IN GRIB-FILE)'  
              
          ALLOCATE(ZALAT(0:IDGL+1))
          ALLOCATE(ZLATLON(2,KLEN_ONE_FIELD))
              
!*    -- COMPUTE GAUSSIAN LATITUDES --
        
          CALL GAULAT(ZALAT(1:IDGL),IDGL)   
          ZALAT(1:IDGL) = ASIN(ZALAT(1:IDGL)) * ZRDTODG
             
          ZALAT(0)      =   180._JPRD - ZALAT(1)
          ZALAT(IDGL+1) = -(180._JPRD + ZALAT(IDGL))
        
          DO JLAT = 1,IDGL
            I_GRID_PTR = ILAT_PTR(JLAT)
            DO JLON = 1,ILOEN(JLAT)
              J = I_GRID_PTR + JLON - 1
              ZLATLON(1, J) = ZALAT(JLAT)
              ZLON = (JLON-1)*ZARESOL(JLAT)
              IF (ZLON > 180.0_JPRD) ZLON = ZLON - 360._JPRD
              ZLATLON(2, J) = ZLON
            ENDDO
            Z1DX(JLAT) = FLOAT(ILOEN(JLAT))/360._JPRD
          ENDDO

          DO JLAT=1,IDGL-1
            ZDLAT(JLAT)=(ZALAT(JLAT)-ZALAT(JLAT+1))
          ENDDO

          PRINT*,MINVAL(ZLATLON(1,:)),MAXVAL(ZLATLON(1,:))
          PRINT*,MINVAL(ZLATLON(2,:)),MAXVAL(ZLATLON(2,:))

        ELSE
           PRINT*,'There are no PL values in your GRIB message'
        ENDIF

        CALL GRIB_RELEASE(IGRIB)
        CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      END DO 
    
      CALL GRIB_CLOSE_FILE(IFILE)

110   CONTINUE

      ILENP=NPTGG
      ALLOCATE(ZRAIN(ILENP))
!      ALLOCATE(ZRAIN_SIG(ILENP))
      ALLOCATE(NPTOK(ILENP))
      ALLOCATE(NPTBOX(ILENP))
      ALLOCATE(LLTEST(ILENP))

!--------------------------------------------------------------------------
! Read input NEXRAD BUFR file
! ---------------------------

      ALLOCATE(ZLONRAD(NPT0,NDATES))
      ALLOCATE(ZLATRAD(NPT0,NDATES))
      ALLOCATE(ZRAININ(NPT0,NDATES))
      ALLOCATE(IYEAR (NDATES))
      ALLOCATE(IMONTH(NDATES))
      ALLOCATE(IDAY  (NDATES))
      ALLOCATE(IHOUR (NDATES))
      ALLOCATE(NPT2  (NDATES))

! Initializations
      ZRAININ(:,:)=-99._JPRD
      NPT2(:)=0
      IDATE=0
      KDATES=0

! Loop over input BUFR files
      DO 300 IFILE = 1, NFILES

        CFILENAME = 'nexrad_rr ' 
        WRITE(CFILENAME(10:10),'(I1)') IFILE
        PRINT*,'Reading ',CFILENAME

!* open file containing original bufr data.
        CALL PBOPEN (IUNIT,CFILENAME,'R',IRET)

        IF( IRET /= 0 ) THEN
          IF(IRET == -1) PRINT*,'OPEN FAILED'
          IF(IRET == -2) PRINT*,'Invalid file name'
          IF(IRET == -3) PRINT*,'Invalid open mode specified'
          CALL EXIT(1)
        ENDIF
        I_MESSAGE = 0
        IRET      = 0
              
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
                IEL = KVALS / KSUP(6)
              ELSE
                IEL = KELEM
              ENDIF

              CALL BUFREX (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
                         & IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IERR)
              IF (IERR /= 0) CALL EXIT(2)
         

              CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, JERR)
              IF (JERR /= 0) CALL EXIT (2)

              DO IK = 1, KSUP (6)
                IF (BUFR_VALID_DATA(VALUES ((IK-1)*IEL + 13))) THEN
                  IORIG   = VALUES ((IK-1)*IEL + 1)
                  IPTYP   = VALUES ((IK-1)*IEL + 2)
                  ZSOURCE = VALUES ((IK-1)*IEL + 3)
                  ZSTAT   = VALUES ((IK-1)*IEL + 4)
                  IIYEAR  = VALUES ((IK-1)*IEL + 5)
                  IIMONTH = VALUES ((IK-1)*IEL + 6)
                  IIDAY   = VALUES ((IK-1)*IEL + 7)
                  IIHOUR  = VALUES ((IK-1)*IEL + 8)
                  KSEC=IIHOUR*3600
                  ZTIMEO = RTIME(IIYEAR,IIMONTH,IIDAY,KSEC,86400._JPRD)
                  IF ( ZTIMEO >= ZTIME1 .AND. ZTIMEO <= ZTIME2 ) THEN
                    IDATE = NINT((ZTIMEO-ZTIME1)/3600) + 1
                    KDATES = MAX(KDATES,IDATE)
                    IYEAR  (IDATE) = IIYEAR
                    IMONTH (IDATE) = IIMONTH
                    IDAY   (IDATE) = IIDAY
                    IHOUR  (IDATE) = IIHOUR
                    NPT2 (IDATE) = NPT2 (IDATE) + 1
                    ZLATRAD (NPT2(IDATE),IDATE) = VALUES ((IK-1)*IEL + 10)
                    ZLONRAD (NPT2(IDATE),IDATE) = VALUES ((IK-1)*IEL + 11) 
                    ZRAININ (NPT2(IDATE),IDATE) = VALUES ((IK-1)*IEL + 13) * ZCONV
                  ENDIF
                ENDIF
              ENDDO
            ELSE
              WRITE (*,*) 'Error in BUS012: ', JERR
              WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
            ENDIF
          ENDIF
        ENDDO

        CALL PBCLOSE(IUNIT,IRET)

 300  CONTINUE

! Number of hourly accumulations read from input file(s)
      WRITE (*,*) 'Number of hourly accumulations in BUFR file(s)=',KDATES
      WRITE (*,*) 'Finished reading NEXRAD input BUFR file(s)'
      IF (KDATES > 0) THEN
        DO IDATE=1,KDATES
          WRITE (*,*) 'Min/Max rain rates (mm/h) and number of points =',&
                     & MINVAL(ZRAININ(1:NPT0,IDATE)),MAXVAL(ZRAININ(1:NPT0,IDATE)),NPT2(IDATE)
        ENDDO
      ENDIF

! ======================================================================
! MAIN LOOP OVER DATES
! ======================================================================

      NRADTOT=0
      IMESSAGE=0

      ALLOCATE(ZRAINOBSA(ILENP))
      ZRAINOBSA(:)=0.0_JPRD
!      ALLOCATE(ZRAINOBSA_SIG(ILENP))
!      ZRAINOBSA_SIG(:)=0.0_JPRD
      ALLOCATE(NOBSACC(ILENP))
      NOBSACC(:)=0

      DO 500 IDATE = 1, KDATES

      WRITE(*,*) IYEAR(IDATE),IMONTH(IDATE),IDAY(IDATE),IHOUR(IDATE)

      ALLOCATE(ILONRAD(NPT2(IDATE)))        
      ALLOCATE(ILATRAD(NPT2(IDATE))) 
       
      ! Lon, lat indices of each observation point.
      DO I=1,NPT2(IDATE)
        ILON0 = NINT(ZLONRAD(I,IDATE)*100)
        ILAT0 = NINT(ZLATRAD(I,IDATE)*100)
        ! Account for occasional mismatch between BUFR data and original coordinates (due to difference in precision).
        IF (IGLOB(ILON0,ILAT0) == -1) THEN
          DO ILAT=MAX(ILAT0-1,NYMIN),MIN(ILAT0+1,NYMAX)
            DO ILON=MAX(ILON0-1,NXMIN),MIN(ILON0+1,NXMAX)
              IF (ABS(ZLONRAD(I,IDATE) - ZLONRADG2(ILON,ILAT)) < 0.005 .AND. &
                & ABS(ZLATRAD(I,IDATE) - ZLATRADG2(ILON,ILAT)) < 0.005) THEN
                ILON0 = ILON
                ILAT0 = ILAT
                EXIT
              ENDIF
            ENDDO
          ENDDO
        ENDIF
        ILONRAD(I) = ILON0
        ILATRAD(I) = ILAT0
      ENDDO
      PRINT*,'ILONRAD index Min/Max=',MINVAL(ILONRAD),MAXVAL(ILONRAD)
      PRINT*,'ILATRAD index Min/Max=',MINVAL(ILATRAD),MAXVAL(ILATRAD)

! Geographical mask over mainland U.S.A.
      LDOMUS(:)=.FALSE.

      DO I=1,NPT2(IDATE)
        ZLAT1=23._JPRD-9._JPRD*(ZLONRAD(I,IDATE)+93._JPRD)/34._JPRD
        ZLAT2=43._JPRD-6._JPRD*(ZLONRAD(I,IDATE)+80._JPRD)/13._JPRD
        ZLAT3=49._JPRD+6._JPRD*(ZLONRAD(I,IDATE)+65._JPRD)/15._JPRD
        ILON = ILONRAD(I)
        ILAT = ILATRAD(I)
        LDOMUS(IGLOB(ILON,ILAT))=&
              &    ( ((ZLONRAD(I,IDATE) >= -127.0_JPRD .AND. ZLONRAD(I,IDATE) <= -93.0_JPRD .AND. &
              &        ZLATRAD(I,IDATE) <=   49.0_JPRD .AND. ZLATRAD(I,IDATE) >=  ZLAT1)    .OR.  &
              &       (ZLONRAD(I,IDATE) >   -93.0_JPRD .AND. ZLONRAD(I,IDATE) <= -80.0_JPRD .AND. &
              &        ZLATRAD(I,IDATE) >=   23.0_JPRD .AND. ZLATRAD(I,IDATE) <=  ZLAT2)    .OR.  &
              &       (ZLONRAD(I,IDATE) >   -80.0_JPRD .AND. ZLONRAD(I,IDATE) <= -65.0_JPRD .AND. &
              &        ZLATRAD(I,IDATE) >=   23.0_JPRD .AND. ZLATRAD(I,IDATE) <=  ZLAT3))   .AND. &
! East of Rocky Mountains only
              &       ZLONRAD(I,IDATE) >= -105.0_JPRD .AND. &
              &       ZLSM_NXRD(IGLOB(ILON,ILAT)) > 0.5_JPRD )
      ENDDO

! ======================================================================
! SCREENING OF 4-KM RAIN DATA
! ===========================

! Fill full arrays with BUFR observations
      ZRAIN_NEW(1:NPT0)=-99._JPRD 
      DO I=1,NPT2(IDATE)
        ILON = ILONRAD(I)
        ILAT = ILATRAD(I)
        ZRAIN_NEW(IGLOB(ILON,ILAT))=ZRAININ(I,IDATE)
        ZRAIN_ING(IGLOB(ILON,ILAT))=ZRAININ(I,IDATE)
      ENDDO

      DO IPT=1,NPT2(IDATE)
        ILON = ILONRAD(IPT)
        ILAT = ILATRAD(IPT)
        II0 = IGLOB(ILON,ILAT)
        J = (II0-1)/NX0 + 1
        I = II0 - (J-1)*NX0
! Treat points inside domain only
        IF (LDOMUS(II0)) THEN
! Remove points over high or rugged orography
          IF (ZOROG(II0) > 1500._JPRD .OR. ZOROG_STDV(II0) > 100._JPRD) THEN
            LREMOV0=.TRUE.
            ZRAIN_NEW(II0)=-99._JPRD
          ELSE
            LREMOV0=.FALSE.
          ENDIF
          IF (ZRAIN_ING(II0) > 0.0_JPRD .AND. ZRAIN_NEW(II0) /= -99._JPRD &
            & .AND. .NOT.LREMOV0) THEN
! Remove bullseyes (isolated rain gauges)
            ZRAIN2(:)=0._JPRD
            ZRAINX(:)=0._JPRD
            ZTOT2(:)=0._JPRD
            ZTOTR(:)=0._JPRD
            LNOMISS=.TRUE.
            LREMOV2=.FALSE.
            DO ISPAN=1,KSPAN2
              DO JX=MAX(I-ISPAN,1),MIN(I+ISPAN,NX0) 
                JY=J-ISPAN
                II=JX+(JY-1)*NX0
                IF (JY >= 1 .AND. ZRAIN_ING(II) >= 0.0_JPRD) THEN
                  ZRAIN2(ISPAN) = ZRAIN2(ISPAN) + ZRAIN_ING(II)
                  ZTOT2 (ISPAN) = ZTOT2 (ISPAN) + 1.
                  IF (ZRAIN_ING(II) > 0.0_JPRD) ZTOTR(ISPAN) = ZTOTR(ISPAN) + 1.0_JPRD
                ENDIF
              ENDDO
              DO JX=MAX(I-ISPAN,1),MIN(I+ISPAN,NX0) 
                JY=J+ISPAN
                II=JX+(JY-1)*NX0
                IF (JY <= NY0 .AND. ZRAIN_ING(II) >= 0.0_JPRD) THEN
                  ZRAIN2(ISPAN) = ZRAIN2(ISPAN) + ZRAIN_ING(II)
                  ZTOT2 (ISPAN) = ZTOT2 (ISPAN) + 1.
                  IF (ZRAIN_ING(II) > 0.0_JPRD) ZTOTR(ISPAN) = ZTOTR(ISPAN) + 1.0_JPRD
                ENDIF
              ENDDO
              DO JY=MAX(J-ISPAN+1,1),MIN(J+ISPAN-1,NY0) 
                JX=I-ISPAN
                II=JX+(JY-1)*NX0
                IF (JX >= 1 .AND. ZRAIN_ING(II) >= 0.0_JPRD) THEN
                  ZRAIN2(ISPAN) = ZRAIN2(ISPAN) + ZRAIN_ING(II)
                  ZTOT2 (ISPAN) = ZTOT2 (ISPAN) + 1.
                  IF (ZRAIN_ING(II) > 0.0_JPRD) ZTOTR(ISPAN) = ZTOTR(ISPAN) + 1.0_JPRD
                ENDIF
              ENDDO
              DO JY=MAX(J-ISPAN+1,1),MIN(J+ISPAN-1,NY0) 
                JX=I+ISPAN
                II=JX+(JY-1)*NX0
                IF (JX <= NX0 .AND. ZRAIN_ING(II) >= 0.0_JPRD) THEN
                  ZRAIN2(ISPAN) = ZRAIN2(ISPAN) + ZRAIN_ING(II)
                  ZRAINX(ISPAN) = MAX(ZRAINX(ISPAN),ZRAIN_ING(II))
                  ZTOT2 (ISPAN) = ZTOT2 (ISPAN) + 1.
                  IF (ZRAIN_ING(II) > 0.0_JPRD) ZTOTR(ISPAN) = ZTOTR(ISPAN) + 1.0_JPRD
                ENDIF
              ENDDO
! Fraction of rainy points in current ring
              ZTOTR(ISPAN) = ZTOTR(ISPAN) / (8.0_JPRD*ISPAN)
! Check whether there are missing data points inside the ring
              IF (ZTOT2(ISPAN) == 8.0_JPRD*ISPAN) THEN
                ZRAIN2(ISPAN) = ZRAIN2(ISPAN) / ZTOT2(ISPAN)
              ELSE
                LNOMISS=.FALSE.
              ENDIF
            ENDDO
            LBULL=.TRUE.
            DO ISPAN=2,KSPAN2-1
              IF (ZTOTR(ISPAN-1) < ZTOTR(ISPAN)) LBULL=.FALSE.
            ENDDO
            IF (LBULL) THEN
! Apply criterion based on rain decrease away from central point
! and on quasi-circular shape of bullseye.
              IF (ZRAIN_ING(II0) > ZRAINX(1) .AND. ZRAINX(1) >= ZRAINX(2) .AND. &
                & ZRAINX(2) >= ZRAINX(3) .AND. &
                & MINVAL(ZTOTR(1:2)) == 1. .AND. ZTOTR(3) >= 0.8_JPRD .AND. &
                & (ZTOTR(6) <= 0.1_JPRD .OR. ZTOTR(7) <= 0.1_JPRD) .AND. LNOMISS) THEN
                LREMOV2=.TRUE.
              ENDIF
            ENDIF
! Set rain to missing value over bullseye area
            IF (LREMOV2) THEN
             DO JX=MAX(I-KSPAN2,1),MIN(I+KSPAN2,NX0) 
                DO JY=MAX(J-KSPAN2,1),MIN(J+KSPAN2,NY0)
                  II=JX+(JY-1)*NX0
                  ZRAIN_NEW(II)=-99._JPRD 
               ENDDO
              ENDDO
            ENDIF
          ELSEIF (ZRAIN_ING(II0) < 0.0_JPRD) THEN
            ZRAIN_NEW(II0)=-99._JPRD
          ENDIF
        ELSE
          ZRAIN_NEW(II0)=-99._JPRD
        ENDIF
      ENDDO
      
      PRINT*,'Min/Max ZRAIN_NEW :',MINVAL(ZRAIN_NEW),MAXVAL(ZRAIN_NEW)

! Computation of Gaussian gridbox averaged NEXRAD precipitation.
! Loop over NEXRAD pixels. 

      ZRAIN(:)=0.0_JPRD
!      ZRAIN_SIG(:)=0.0_JPRD
      NPTOK(:)=0
      NPTBOX(:)=0

      DO I=1,NPT2(IDATE)
! Determine closest Gaussian latitude (ILAT) that matches latitude of obs point
        ILAT=-1
        IF (ZLATRAD(I,IDATE) > ZALAT(1)) THEN
          ILAT = 1
          GOTO 400
        ENDIF
        DO J=2,IDGL-1
          IF (((ZLATRAD(I,IDATE)-ZALAT(J)) >= 0.0_JPRD .AND. &
          &    (ZLATRAD(I,IDATE)-ZALAT(J)) <= 0.5_JPRD*ZDLAT(J-1)) .OR. &
          &   ((ZLATRAD(I,IDATE)-ZALAT(J)) <  0.0_JPRD .AND. &
          &    (ZALAT(J)-ZLATRAD(I,IDATE)) <  0.5_JPRD*ZDLAT(J  )) &
          &  ) THEN
            ILAT = J
            GOTO 400
          ENDIF
        ENDDO
        IF (ZLATRAD(I,IDATE) < ZALAT(IDGL)) ILAT = IDGL
400       CONTINUE
        IF (ILAT >= 1 .AND. ILAT <= IDGL) THEN
          ZZLON = ZLONRAD(I,IDATE)
          IF (ZZLON < 0.0_JPRD) ZZLON = 360._JPRD + ZZLON    
          ILON = NINT(ZZLON*Z1DX(ILAT)) + 1
          INEW = ILAT_PTR(ILAT) + ILON - 1
          ZZRAIN = ZRAIN_NEW(IGLOB(ILONRAD(I),ILATRAD(I)))
          IF (ZZRAIN >= 0.0_JPRD) THEN
            ZRAIN(INEW) = ZRAIN(INEW) + ZZRAIN
!            ZRAIN_SIG(INEW) = ZRAIN_SIG(INEW) + ZZRAIN**2
            NPTOK(INEW) = NPTOK(INEW) + 1
          ENDIF
          NPTBOX(INEW) = NPTBOX(INEW) + 1
        ENDIF
      ENDDO 

      DEALLOCATE(ILONRAD, ILATRAD)

      DO I=1,ILENP
        IF (NPTBOX(I) > 0 .AND. NPTOK(I) > NINT(0.90_JPRD*NPTBOX(I))) THEN
          ZRAINTMP=ZRAIN(I)/FLOAT(NPTOK(I))
!          ZRAIN_SIG_TMP=SQRT(MAX(0.0_JPRD,ZRAIN_SIG(I)/FLOAT(NPTOK(I))-ZRAINTMP**2))
          ZRAINOBSA(I) = ZRAINOBSA(I) + ZRAINTMP
!          ZRAINOBSA_SIG(I) = ZRAINOBSA_SIG(I) + ZRAIN_SIG_TMP
          NOBSACC(I) = NOBSACC(I) + 1
        ENDIF
      ENDDO

      PRINT*,'Min/Max ZRAINOBSA :',MINVAL(ZRAINOBSA),MAXVAL(ZRAINOBSA)
      PRINT*,'Min/Max NOBSACC   :',MINVAL(NOBSACC) ,MAXVAL(NOBSACC)

! If end of precipitation accumulation period, convert accumulations to mm/h 
! and write them to output BUFR file.

      IF (MOD(IDATE,NPRACCL/3600) == 0) THEN

! Count number of valid accumulated NEXRAD observations on Gaussian grid
! (at least 80% of accumulation period has proper obs).
        LLTEST(:)=.FALSE.
        II=0
        DO I=1,ILENP
          LLTEST(I)=(NOBSACC(I)*3600._JPRD > 0.80_JPRD*NPRACCL)
          IF (LLTEST(I)) II=II+1
        ENDDO
        NRADOBS=II
        PRINT*,'Number of NEXRAD observations on Gaussian grid=',NRADOBS

        ALLOCATE(ZRAINOBS(NRADOBS))
!        ALLOCATE(ZRAINOBS_SIG(NRADOBS))
        ALLOCATE(ZLONX(NRADOBS))
        ALLOCATE(ZLATX(NRADOBS))

        II=0
        DO I=1,ILENP
          IF (LLTEST(I)) THEN
            II=II+1
            ZLATX(II)=ZLATLON(1,I)
            ZLONX(II)=ZLATLON(2,I)
            ZRAINOBS(II)=ZRAINOBSA(I)/FLOAT(NOBSACC(I))
!            ZRAINOBS_SIG(II)=ZRAINOBSA_SIG(I)/FLOAT(NOBSACC(I))
          ENDIF
        ENDDO

        PRINT*,'Min/Max ZRAINOBS :',MINVAL(ZRAINOBS),MAXVAL(ZRAINOBS)

! Reset accumulations to zero for next accumulation period
        ZRAINOBSA(:)=0.0_JPRD
!        ZRAINOBSA_SIG(:)=0.0_JPRD
        NOBSACC(:)=0

! Write NEXRAD averaged precipitation to output BUFR file.
! --------------------------------------------------------
        NPACK=250
        NSUBS=0
        IEL=KVALS/NPACK

! BUFR section 1 updates.
! -----------------------
! Set proper date and time.
        KSEC1( 9) = MOD(IYEAR(IDATE),100)
        KSEC1(10) = IMONTH(IDATE)
        KSEC1(11) = IDAY  (IDATE)
        KSEC1(12) = IHOUR (IDATE)
        KSEC1(13) = 0

        ! Bufr header check (issue warning)
        IF (IORIG < 0) THEN
          PRINT*,'Warning: Erroneous IORIG in BUFR header:', IORIG
        ENDIF
        IF (IPTYP < 0) THEN
          PRINT*,'Warning: Erroneous IPTYP in BUFR header:', IPTYP
        ENDIF
        IF (ZSTAT > 1.E+10_JPRD) THEN
          PRINT*,'Warning: Erroneous ZSTAT in BUFR header:', ZSTAT
        ENDIF

        DO I=1,NRADOBS

          NSUBS=NSUBS+1
          II=(NSUBS-1)*IEL
          VALUES( 1+II)=IORIG
          VALUES( 2+II)=IPTYP
          VALUES( 3+II)=ZSOURCE
          VALUES( 4+II)=ZSTAT
          VALUES( 5+II)=IYEAR (IDATE)
          VALUES( 6+II)=IMONTH(IDATE)
          VALUES( 7+II)=IDAY  (IDATE)
          VALUES( 8+II)=IHOUR (IDATE)
          VALUES( 9+II)=0
          VALUES(10+II)=ZLATX(I)
          VALUES(11+II)=ZLONX(I)
          VALUES(12+II)=0
          IF(ZRAINOBS(I) < 0.0_JPRD) THEN
            VALUES(13+II)=RVIND
          ELSE
            NRADTOT=NRADTOT+1
! Output rain rate from mm/h back to m/s
            VALUES(13+II)=ZRAINOBS(I)/ZCONV
          ENDIF

          IF(NSUBS == NPACK) THEN
            IMESSAGE = IMESSAGE + 1
            PRINT*,'bufr_screen_nexrad: Writing BUFR message nr ',IMESSAGE,&
                  &' containing ',NSUBS,' subsets'
            KSEC3(3)=NSUBS
            KERR=0
            CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
                       & KTDLEN,KTDLST,KDLENG,KDATA,IEL, &
                       & KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
    
            IF(KERR > 0) THEN
               CALL EXIT(2)
            ELSEIF(KERR < 0) then
               PRINT*,'Encoding return_code=',KERR
            ENDIF  
    
            ILEN=KBUFL*JBPW/8
    
            PRINT*,'bufr_screen_nexrad: KBUFL, JBPW, ILEN, KVALS, NPACK, IEL = ',&
                    KBUFL,JBPW,ILEN,KVALS,NPACK,IEL

            IERR=0
            CALL PBWRITE(IUNIT2,KBUFR,ILEN,IERR) 
            IF(IERR < 0) THEN
               PRINT*,'ERROR WRITING INTO TARGET FILE.'
               CALL EXIT(2)
            ENDIF
   
            NSUBS=0
          ENDIF
        ENDDO

! Last remaining subsets
        IF(NSUBS /= 0) THEN
           IMESSAGE = IMESSAGE + 1
           PRINT*,'bufr_screen_nexrad: Writing BUFR message nr ',IMESSAGE,&
                 &' containing ',NSUBS,' subsets'
           KSEC3(3)=NSUBS
           KERR=0
           CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
                      & KTDLEN,KTDLST,KDLENG,KDATA,IEL, &
                      & KVALS,VALUES,CVALS,KBUFL,KBUFR,KERR)
   
           IF(KERR > 0) THEN
              CALL EXIT(2)
           ELSEIF(KERR < 0) then
              PRINT*,'Encoding return_code=',KERR
           END IF
   
           ILEN=KBUFL*JBPW/8
   
           PRINT*,'bufr_screen_nexrad: KBUFL, JBPW, ILEN, KVALS, NPACK, IEL = ',&
                   KBUFL,JBPW,ILEN,KVALS,NPACK,IEL

           IERR=0
           CALL PBWRITE(IUNIT2,KBUFR,ILEN,IERR)
           IF(IERR < 0) THEN
              PRINT*,'ERROR WRITING INTO TARGET FILE.'
              CALL EXIT(2)
           ENDIF

           NSUBS=0
        ENDIF

        DEALLOCATE(ZRAINOBS)
!        DEALLOCATE(ZRAINOBS_SIG)
        DEALLOCATE(ZLONX)
        DEALLOCATE(ZLATX)

      ENDIF

! Main loop over dates
500   CONTINUE

      CALL PBCLOSE(IUNIT2,IRET)
     
      WRITE(*,*) 'Number of non-missing NEXRAD rain obs on Gaussian grid (all dates): ',NRADTOT

      DEALLOCATE(ZLONRAD)
      DEALLOCATE(ZLATRAD)
      DEALLOCATE(ZLONRADG2)
      DEALLOCATE(ZLATRADG2)
      DEALLOCATE(ZRAIN_NEW)
      DEALLOCATE(ZRAIN_ING)
      DEALLOCATE(IGLOB)
      DEALLOCATE(LDOMUS)
      DEALLOCATE(ZLSM_NXRD)
      DEALLOCATE(ZOROG)
      DEALLOCATE(ZOROG_STDV)
      DEALLOCATE(ILOEN)
      DEALLOCATE(ILAT_PTR)
      DEALLOCATE(ZARESOL)
      DEALLOCATE(ZALAT)
      DEALLOCATE(ZLATLON)
      DEALLOCATE(Z1DX)
      DEALLOCATE(ZDLAT)
      DEALLOCATE(ZRAIN)
!      DEALLOCATE(ZRAIN_SIG)
      DEALLOCATE(ZRAINOBSA)
!      DEALLOCATE(ZRAINOBSA_SIG)
      DEALLOCATE(NOBSACC)
      DEALLOCATE(NPTOK)
      DEALLOCATE(NPTBOX)
      DEALLOCATE(LLTEST)
      DEALLOCATE(NPT2)
     
      END PROGRAM BUFR_SCREEN_NEXRAD
