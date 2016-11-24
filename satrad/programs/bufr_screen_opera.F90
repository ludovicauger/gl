      PROGRAM BUFR_SCREEN_OPERA        
      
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
!     Pre-screen input OPERA rain data for direct 4D-Var assimilation.
!
!     METHOD
!     ------
!     Decode input OPERA BUFR file, average onto model Gaussian grid, 
!     apply screening, and write out to new BUFR file.
!     Input BUFR file contains 6 hours of 15-minute OPERA data.
!
!
!     AUTHOR:   P. Lopez, ECMWF, January 2014.
!
!     EXTERNALS.
!     ----------
!         CALL BUS012
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!
!     MODS
!     ----     
! 
! Number of 15-minute precip fields in input BUFR file
      INTEGER (KIND=JPIM) :: NDATES
! Precipitation accumulation length (should be a multiple of 3600 seconds, up to 21600)
      INTEGER (KIND=JPIM) :: NPRACCL
      
      INTEGER (KIND=JPIM) :: IUNIT, IUNIT2, I_MESSAGE, I_SUBSET, IEL, IK, IC, NFILES
      INTEGER (KIND=JPIM) :: IRET, IERR, JERR, KDLENG
      INTEGER (KIND=JPIM) :: II, JJ, JFOUND, JX, JY, IE, II0, J 

      INTEGER (KIND=JPIM)              :: IDGL, ILENP, IFILE
      INTEGER (KIND=JPIM) ,ALLOCATABLE :: ILOEN(:), ILAT_PTR(:)
      INTEGER (KIND=JPIM)              :: I_GRID_PTR, JLON, JLAT, &
      	                                & KLEN_ONE_FIELD, NPTGG, KP, KLONGG

      REAL (KIND=JPRD) ,ALLOCATABLE   :: ZALAT(:), ZARESOL(:), Z1DX(:)
      REAL (KIND=JPRD) ,ALLOCATABLE   :: ZLATLON(:,:), ZDLAT(:) 
      REAL (KIND=JPRD)                :: ZPI, ZPI180, ZRDTODG, ZZLON, ZMISSING, ZRA, ZCONS
      REAL(KIND=JPRD)                 :: RDX, RDY, ZLAT0, ZLON0, XOFF, YOFF

      INTEGER(KIND=JPIM)              :: NX0, NY0, NPT0, NRADOBS
      INTEGER(KIND=JPIM)              :: I, INEW, ILON, ILAT, NRADTOT
      INTEGER(KIND=JPIM)              :: IGRIB, IGRBCODE

      INTEGER(KIND=JPIM), ALLOCATABLE :: NPTOK(:), NPTBOX(:), IGLOB(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: IYEAR(:), IMONTH(:), IDAY(:), IHOUR(:), IMINUT(:)
      INTEGER(KIND=JPIM), ALLOCATABLE :: NOBSACC(:), NPT2(:)

      REAL(KIND=JPRD), ALLOCATABLE    :: ZRAIN(:), ZRAINOBSA(:), ZRAINOBS(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONX(:), ZLATX(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONRADG(:), ZLATRADG(:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZLONRAD(:,:), ZLATRAD(:,:) ,ZRAININ(:,:)
      REAL(KIND=JPRD), ALLOCATABLE    :: ZOROG(:), ZOROG_STDV(:), ZRAIN_NEW(:)

      REAL(KIND=JPRD)                 :: ZRAINTMP, ZCONV, ZLON
      REAL(KIND=JPRD)                 :: ZTIMEO, ZTIME1, ZTIME2, ZSOURCE
      INTEGER(KIND=JPIM)              :: IIYEAR,IIMONTH,IIDAY,IIHOUR,IIMIN,IPT
      INTEGER(KIND=JPIM)              :: JCOUNT,KDATES,IDATE
      INTEGER(KIND=JPIM)              :: IDATE_END_ACCUM, NDATES_ACCUM_MAX
      INTEGER(KIND=JPIM)              :: KDATE1,KDATE2,KSEC,KYYYYMMDD,KHHMM1,KHHMM2
      INTEGER(KIND=JPIM)              :: NSUBS,NPACK,KERR,ILEN,IMESSAGE

      LOGICAL, ALLOCATABLE            :: LDOMUS(:), LLTEST(:)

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

! Allocate BUFR arrays.
      CALL BUFR_ALLOC

! Constants
      ZPI = 4.0_JPRD*ATAN(1.0_JPRD)
      ZPI180 = ZPI / 180._JPRD
      ZRDTODG = 180._JPRD/ ZPI
      ZMISSING = -999._JPRD
      ZRA = 6371229._JPRD

! Precipitation conversion factor from m/s to mm/h
      ZCONV = 3600000._JPRD

      READ(5,*) NFILES, NPRACCL, KDATE1, KHHMM1, KDATE2, KHHMM2
      PRINT*,'Number of BUFR files to be read =',NFILES
      PRINT*,'Precipitation accumulation length =',NPRACCL,' seconds'

! Convert input range of dates to Julian times
      KYYYYMMDD = KDATE1
      KSEC = (KHHMM1 / 100) * 3600 + MOD(KHHMM1,100) * 60
      ZTIME1 = RTIME(NCCAA(KYYYYMMDD),NMM(KYYYYMMDD),NDD(KYYYYMMDD),KSEC,86400._JPRD)
      KYYYYMMDD = KDATE2
      KSEC = (KHHMM2 / 100) * 3600 + MOD(KHHMM2,100) * 60
      ZTIME2 = RTIME(NCCAA(KYYYYMMDD),NMM(KYYYYMMDD),NDD(KYYYYMMDD),KSEC,86400._JPRD)

! Total number of 15-mn OPERA time slots to be treated
      NDATES = NFILES * 24
      PRINT*,'Number of 15-mn slots =',NDATES

! Maximum number of 15-min slots to be included in accumulation.
! Actual number (IDATE_END_ACCUM) may be smaller if data are missing at some times.
      NDATES_ACCUM_MAX = NPRACCL / 900
      PRINT*,'Maximum number of 15-mn slots in accumulation =',NDATES_ACCUM_MAX

! Open output BUFR file
      IRET=0
      CALL PBOPEN(IUNIT2,'opera_rr.psc','W',IRET)
      IF(IRET == -1) STOP 'OPEN FAILED'
      IF(IRET == -2) STOP 'INVALID FILE NAME'
      IF(IRET == -3) STOP 'INVALID OPEN MODE SPECIFIED'

! ===========================================================================
!* Read OPERA orography (2-km Lambert equal area projection, ASCII format)

      OPEN(UNIT=10, FILE='opera_orog.asc', FORM='FORMATTED')

      READ(10,*) IIYEAR,IIMONTH,IIDAY,IIHOUR,IIMIN,NX0,NY0,NPT0,RDX,RDY,XOFF,YOFF,ZLAT0,ZLON0

      PRINT*,'Total number of OPERA pixels (full grid) =',NPT0
      ZCONS=(ZRA*ZPI180)**2/(RDX*RDY)

      ALLOCATE(ZLONRADG(NPT0))
      ALLOCATE(ZLATRADG(NPT0))
      ALLOCATE(ZOROG(NPT0))
      ALLOCATE(ZOROG_STDV(NPT0))

      READ(10,*,END=99) (ZLONRADG(I),ZLATRADG(I),ZOROG(I),ZOROG_STDV(I),I=1,NPT0)
 99   CONTINUE
      CLOSE(10)

      WRITE(6,'(A,2(1X,F8.3))') 'Min/Max ZLONRADG   :',MINVAL(ZLONRADG),MAXVAL(ZLONRADG)
      WRITE(6,'(A,2(1X,F8.3))') 'Min/Max ZLATRADG   :',MINVAL(ZLATRADG),MAXVAL(ZLATRADG)
      WRITE(6,'(A,2(1X,F8.3))') 'Min/Max ZOROG      :',MINVAL(ZOROG),MAXVAL(ZOROG)
      WRITE(6,'(A,2(1X,F8.3))') 'Min/Max ZOROG_STDV :',MINVAL(ZOROG_STDV),MAXVAL(ZOROG_STDV)

      ALLOCATE(ZRAIN_NEW(NPT0))
      ALLOCATE(LDOMUS(NPT0))
      ALLOCATE(IGLOB(NPT0))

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

        ENDIF

        CALL GRIB_RELEASE(IGRIB)
        CALL GRIB_NEW_FROM_FILE(IFILE,IGRIB,IRET)
    
      END DO 
    
      CALL GRIB_CLOSE_FILE(IFILE)

110   CONTINUE

      ILENP=NPTGG
      ALLOCATE(ZRAIN(ILENP))
      ALLOCATE(NPTOK(ILENP))
      ALLOCATE(NPTBOX(ILENP))
      ALLOCATE(LLTEST(ILENP))

!--------------------------------------------------------------------------
! Read input OPERA BUFR file
! --------------------------

      ALLOCATE(ZLONRAD(NPT0,NDATES))
      ALLOCATE(ZLATRAD(NPT0,NDATES))
      ALLOCATE(ZRAININ(NPT0,NDATES))
      ALLOCATE(IYEAR (NDATES))
      ALLOCATE(IMONTH(NDATES))
      ALLOCATE(IDAY  (NDATES))
      ALLOCATE(IHOUR (NDATES))
      ALLOCATE(IMINUT(NDATES))
      ALLOCATE(NPT2  (NDATES))

! Initializations
      ZRAININ(:,:)=-99._JPRD
      NPT2(:)=0
      IDATE=0
      IDATE_END_ACCUM=-1

! Loop over input BUFR files
      DO 300 IFILE = 1, NFILES

        CFILENAME = 'opera_rr ' 
        WRITE(CFILENAME(9:9),'(I1)') IFILE
        PRINT*,'Reading ',CFILENAME

!* open file containing original bufr data.
        CALL PBOPEN (IUNIT,CFILENAME,'R',IRET)

        IF(IRET == -1) STOP 'OPEN FAILED'
        IF(IRET == -2) STOP 'Invalid file name'
        IF(IRET == -3) STOP 'Invalid open mode specified'
        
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
                IF (VALUES ((IK-1)*IEL + 13) /= RVIND) THEN
                  ZSOURCE = VALUES ((IK-1)*IEL + 3)
                  IIYEAR  = VALUES ((IK-1)*IEL + 5)
                  IIMONTH = VALUES ((IK-1)*IEL + 6)
                  IIDAY   = VALUES ((IK-1)*IEL + 7)
                  IIHOUR  = VALUES ((IK-1)*IEL + 8)
                  IIMIN   = VALUES ((IK-1)*IEL + 9)
                  KSEC=IIHOUR*3600+IIMIN*60
                  ZTIMEO = RTIME(IIYEAR,IIMONTH,IIDAY,KSEC,86400._JPRD)
                  IF ( ZTIMEO >= ZTIME1 .AND. ZTIMEO <= ZTIME2 ) THEN
                    IDATE = NINT((ZTIMEO-ZTIME1)/900) + 1
                    IF (IDATE <= NDATES_ACCUM_MAX) IDATE_END_ACCUM = MAX(IDATE_END_ACCUM, IDATE)
                    IYEAR  (IDATE) = IIYEAR
                    IMONTH (IDATE) = IIMONTH
                    IDAY   (IDATE) = IIDAY
                    IHOUR  (IDATE) = IIHOUR
                    IMINUT (IDATE) = IIMIN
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

! Number of 15-mn accumulations read from input file(s)
      KDATES=IDATE
      WRITE (*,*) 'Number of 15-mn accumulations in BUFR file(s)=',KDATES
      WRITE (*,*) 'Index of last time to be used in accumulation=',IDATE_END_ACCUM
      WRITE (*,*) 'Finished reading OPERA input BUFR file(s)'
      WRITE (*,*) 'Min/Max number of points over all accumulations=',&
                 & MINVAL(NPT2(1:KDATES)),MAXVAL(NPT2(1:KDATES))
      WRITE (*,*) 'Min/Max rain rates (mm/h)=',&
                 & MINVAL(ZRAININ(1:NPT0,1:KDATES)),MAXVAL(ZRAININ(1:NPT0,1:KDATES))

! ======================================================================
! MAIN LOOP OVER DATES
! ======================================================================

      NRADTOT=0
      IMESSAGE=0

      ALLOCATE(ZRAINOBSA(ILENP))
      ZRAINOBSA(:)=0.0_JPRD
      ALLOCATE(NOBSACC(ILENP))
      NOBSACC(:)=0

      DO 500 IDATE = 1, KDATES
 
! Skip this 15-mn time slot if no data available.
        IF (NPT2(IDATE) == 0) CYCLE

        WRITE(*,*) IYEAR(IDATE),IMONTH(IDATE),IDAY(IDATE),IHOUR(IDATE),IMINUT(IDATE)

! Mapping of input OPERA points onto original Lambert equal area grid
! (in case all points are not present in input OPERA BUFR file)
        IGLOB(:)=-1
        J=1
        DO I=1,NPT2(IDATE)
          DO WHILE (ABS(ZLONRAD(I,IDATE)-ZLONRADG(J)) >= 0.005_JPRD .OR. &
                  & ABS(ZLATRAD(I,IDATE)-ZLATRADG(J)) >= 0.005_JPRD) 
            J=J+1
            IF (J > NPT0) EXIT
          ENDDO
          IGLOB(I) = J
          J=J+1
        ENDDO
        PRINT*,'IGLOB index Min/Max=',MINVAL(IGLOB(1:NPT2(IDATE))),MAXVAL(IGLOB(1:NPT2(IDATE)))

! ======================================================================
! SCREENING OF 2-KM RAIN DATA
! ===========================

! Geographical mask (no masking for the moment).
        LDOMUS(:)=.TRUE.

! Create full arrays from BUFR points.
        ZRAIN_NEW(1:NPT0)=-99._JPRD 
        DO I=1,NPT2(IDATE)
          ZRAIN_NEW(IGLOB(I))=ZRAININ(I,IDATE)
        ENDDO

! Reject points outside selected subdomain,
! Remove points over high or rugged orography,
! Remove points with unrealistically high precipitation rate.
        DO IPT=1,NPT2(IDATE)
          II0 = IGLOB(IPT)
          J = (II0-1)/NX0 + 1
          I = II0 - (J-1)*NX0
          IF (.NOT.LDOMUS(II0) .OR. &
           &  ZOROG(II0) > 1000._JPRD .OR. ZOROG_STDV(II0) > 100._JPRD .OR. &
           &  ZRAIN_NEW(II0) > 300._JPRD ) THEN
            ZRAIN_NEW(II0) = -99._JPRD
          ENDIF
        ENDDO
        
        PRINT*,'Min/Max ZRAIN_NEW :',MINVAL(ZRAIN_NEW),MAXVAL(ZRAIN_NEW)

! Computation of Gaussian gridbox averaged OPERA precipitation.
! Loop over OPERA pixels. 

        ZRAIN(:)=0.0_JPRD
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
            II0 = IGLOB(I)
            IF (ZRAIN_NEW(II0) >= 0.0_JPRD) THEN
              ZRAIN(INEW) = ZRAIN(INEW) + ZRAIN_NEW(II0)
              NPTOK(INEW) = NPTOK(INEW) + 1
            ENDIF
            NPTBOX(INEW) = NPTBOX(INEW) + 1
          ENDIF
        ENDDO 

        DO I=1,ILENP
          IF (NPTBOX(I) > 0 .AND. NPTOK(I) > NINT(0.90_JPRD*NPTBOX(I))) THEN
            ZRAINTMP = ZRAIN(I) / FLOAT(NPTOK(I))
            ZRAINOBSA(I) = ZRAINOBSA(I) + ZRAINTMP
            NOBSACC(I) = NOBSACC(I) + 1
          ENDIF
        ENDDO

        PRINT*,'Min/Max ZRAINOBSA :',MINVAL(ZRAINOBSA),MAXVAL(ZRAINOBSA)
        PRINT*,'Min/Max NOBSACC   :',MINVAL(NOBSACC) ,MAXVAL(NOBSACC)

! If end of precipitation accumulation period, convert accumulations to mm/h 
! and write them to output BUFR file.

        IF (IDATE == IDATE_END_ACCUM) THEN

! Count number of valid accumulated OPERA observations on Gaussian grid
! (at least 80% of accumulation period has proper obs).
          LLTEST(:)=.FALSE.
          II=0
          DO I=1,ILENP
            LLTEST(I)=(NOBSACC(I)*900._JPRD > 0.80_JPRD*NPRACCL)
            IF (LLTEST(I)) II=II+1
          ENDDO
          NRADOBS=II
          PRINT*,'Number of OPERA observations on Gaussian grid=',NRADOBS

          ALLOCATE(ZRAINOBS(NRADOBS))
          ALLOCATE(ZLONX(NRADOBS))
          ALLOCATE(ZLATX(NRADOBS))

          II=0
          DO I=1,ILENP
            IF (LLTEST(I)) THEN
              II=II+1
              ZLATX(II)=ZLATLON(1,I)
              ZLONX(II)=ZLATLON(2,I)
              ZRAINOBS(II)=ZRAINOBSA(I)/FLOAT(NOBSACC(I))
            ENDIF
          ENDDO

          PRINT*,'Min/Max ZRAINOBS :',MINVAL(ZRAINOBS),MAXVAL(ZRAINOBS)

! Reset accumulations to zero for next accumulation period
          ZRAINOBSA(:)=0.0_JPRD
          NOBSACC(:)=0

! Write OPERA averaged precipitation to output BUFR file.
! --------------------------------------------------------
          NPACK=128
          NSUBS=0
          IEL=KVALS/NPACK

          DO I=1,NRADOBS

            NSUBS=NSUBS+1
            II=(NSUBS-1)*IEL
            VALUES( 3+II)=ZSOURCE
            VALUES( 5+II)=IYEAR (IDATE)
            VALUES( 6+II)=IMONTH(IDATE)
            VALUES( 7+II)=IDAY  (IDATE)
            VALUES( 8+II)=IHOUR (IDATE)
            VALUES( 9+II)=IMINUT(IDATE)
            VALUES(10+II)=ZLATX(I)
            VALUES(11+II)=ZLONX(I)
            IF(ZRAINOBS(I) < 0.0_JPRD) THEN
              VALUES(13+II)=RVIND
            ELSE
              NRADTOT=NRADTOT+1
! Output rain rate from mm/h back to m/s
              VALUES(13+II)=ZRAINOBS(I)/ZCONV
            ENDIF

            IF(NSUBS == NPACK) THEN
              IMESSAGE = IMESSAGE + 1
              PRINT*,'BUFR_SCREEN_OPERA: Writing BUFR message nr ',IMESSAGE,&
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
      
              PRINT*,'BUFR_SCREEN_OPERA: KBUFL, JBPW, ILEN, KVALS, NPACK, IEL = ',&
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
             PRINT*,'BUFR_SCREEN_OPERA: Writing BUFR message nr ',IMESSAGE,&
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
     
             PRINT*,'BUFR_SCREEN_OPERA: KBUFL, JBPW, ILEN, KVALS, NPACK, IEL = ',&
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
          DEALLOCATE(ZLONX)
          DEALLOCATE(ZLATX)

        ENDIF

! Main loop over dates
500   CONTINUE

      CALL PBCLOSE(IUNIT2,IRET)
     
      WRITE(*,*) 'Number of non-missing OPERA rain obs on Gaussian grid (all dates): ',NRADTOT

      DEALLOCATE(IYEAR, IMONTH, IDAY, IHOUR, IMINUT)
      DEALLOCATE(ZLONRAD, ZLATRAD)
      DEALLOCATE(ZLONRADG, ZLATRADG)
      DEALLOCATE(ZRAIN, ZRAIN_NEW, ZRAINOBSA)
      DEALLOCATE(IGLOB)
      DEALLOCATE(LDOMUS)
      DEALLOCATE(ZOROG, ZOROG_STDV)
      DEALLOCATE(ILOEN, ILAT_PTR, ZARESOL, ZALAT, ZLATLON, Z1DX, ZDLAT)
      DEALLOCATE(NOBSACC, NPTOK, NPTBOX, NPT2)
      DEALLOCATE(LLTEST)
     
      END PROGRAM BUFR_SCREEN_OPERA
