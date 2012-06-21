  PROGRAM PLTRAD
  
  USE RAD_BIAS_1C

  IMPLICIT NONE

  INTEGER, PARAMETER :: JPNLON = 320, JPNLAT = 160, JPNWRAP = 10
  INTEGER, PARAMETER :: NORETS = 900000, LRECL = 112
  INTEGER, PARAMETER :: JPOBS = 22000, JPBLK = 600, JPTIB = 50, JPLAY = 11, JPCH = 20
  INTEGER, PARAMETER :: MAXSAT = 10
  INTEGER, PARAMETER :: max_chan = 30

  REAL, PARAMETER :: ZMISS = -1.0E32

  REAL(KIND=8) :: gm(NORETS), gn(NORETS), z(NORETS)                    ! COMMON /DATAB/
  REAL(KIND=8) :: xnorth, gridy
  INTEGER      :: nobs, itp, ians, iaps
  INTEGER      :: ierr

  INTEGER :: noperd = 44                                               ! COMMON /COMPLT/
  LOGICAL :: nlqms = .TRUE., nlwtplt = .TRUE.
  LOGICAL :: nltmplt =.FALSE., nlhilo = .FALSE.
  LOGICAL :: biascor = .FALSE.
  INTEGER :: nchs, nche, nret, ndev
  REAL :: cint = 0.5
  REAL :: anwlat =90.0, aselat =-90.0, anwlon = 0.0, aselon = 360.0
  LOGICAL :: Std_Dev = .true. 
  LOGICAL :: plot_land = .true. 

  CHARACTER(LEN=80) :: ctext, dtext                                    ! COMMON /TEXT/

  NAMELIST /NAMIN/ cint, nlqms, nlwtplt, nlhilo, &
                   nltmplt, anwlat, aselat, anwlon, aselon, &
                   noperd, &
                   nchs, nche, nret, ndev, plot_land, biascor, Std_Dev

  NAMELIST /NAMTX/ ctext, dtext

  INTEGER :: isat(MAXSAT), nsat(MAXSAT), num_sat, date, edate, freq
  INTEGER :: iunit = 50
  INTEGER :: gunit, kret
  INTEGER :: chck=8
  REAL    :: chxck=0.        

  NAMELIST /INPUTS/ isat, nsat, num_sat, date, edate, freq, chxck,chck

  READ(*,INPUTS,END=9)
  9 CONTINUE
  WRITE(*,INPUTS)

  READ(*,NAMIN,END=11)
  11 CONTINUE
  WRITE(*,NAMIN)

  READ(*,NAMTX,END=10)
  10 CONTINUE
  WRITE(*,NAMTX)

  OPEN(40,FORM='UNFORMATTED')              ! Output the analysis of MEANS
  OPEN(42,FORM='UNFORMATTED')              ! Output analysis of SD

  CALL OPEN_BIAS(UNIT=iunit)
  CALL PBOPEN(GUNIT,'outafile','w', kret)

  CALL CRESSMAN(xnorth,gridy,nobs,itp,gm,gn,z,ians,iaps,ierr,chxck,chck)

  CALL PBCLOSE(gunit,kret)
  CALL CLOSE_BIAS(UNIT=iunit)

  REWIND(40)                                ! Rewind MEAN when code unified
  REWIND(42)                                ! Rewind SD   when code unified

  IF (ierr == 0) CALL MAGPLT(xnorth,gridy,nobs,itp,gm,gn,z,ians,iaps,plot_land)

  CONTAINS
  
    SUBROUTINE CRESSMAN(xnorth,gridy,nobs,itp,gm,gn,z,ians,iaps,ierr,chxck,chck)
  
    REAL(KIND=8), INTENT(OUT) :: gm(NORETS), gn(NORETS), z(NORETS)
    REAL(KIND=8), INTENT(OUT) :: xnorth, gridy
    INTEGER,      INTENT(OUT) :: nobs, itp, ians, iaps
    INTEGER,      INTENT(OUT) :: ierr
  
    TYPE(BIAS) :: tovs

    INTEGER :: nwrap = JPNWRAP, nlon = JPNLON, nlat = JPNLAT
    INTEGER :: nlonwp = JPNLON + 2*JPNWRAP
  
    REAL(KIND=8) :: guess
  
    REAL(KIND=8) :: gridx, zmean, xlat, xlon
  
    INTEGER :: ibuf(LRECL)
    INTEGER :: header(5)
    INTEGER :: ipaof(12,2) = RESHAPE((/1000,850,700,500,400,300,200,100,70,50,30,10,&
                               1000,700,500,300,0,0,0,0,0,0,0,0/),(/12,2/))
  
    REAL(KIND=8) :: zt(NORETS)
    REAL(KIND=8), DIMENSION(JPNLON+2*JPNWRAP,JPNLAT) :: scala, wts, cor
  
    CHARACTER(LEN=5) :: yfile
    CHARACTER(LEN=6) :: interim
    CHARACTER(LEN=8) :: ccc, ypfm
    CHARACTER(LEN=10) :: yppp
    CHARACTER(LEN=11) :: ytext
  
    INTEGER :: ddobs, mmobs, yyobs,chck
    INTEGER :: metha = 1, ifile = 23
  
    INTEGER :: jchs, jche, jchans, j, isatn, ic, icinput, i
    INTEGER :: iret, ipfm, ilndsea, iguess, iposs, ier
    REAL :: chxck
  
    LOGICAL :: lstab, lch, llayt, lincr, too_many
  
    iaps = 0
    ierr = 0
    too_many = .FALSE.
  
    WRITE(yfile,'(A,I2.2)') 'FT', ifile
  
!   Find least squares fit regular grid to required gaussian grid
  
    CALL GAULAT(xnorth,gridy,nobs,itp,gm,gn,z)
  
    gridx = 360.0/REAL(nlon)
  
    PRINT 90, xnorth, gridy, gridx
    90 FORMAT(1X,/' NORTHERN LAT: ',G13.5,', LATITUDE GRID: ',G13.5,', LONGITUDE GRID: ',G13.5)
  
    100 CONTINUE                                         ! Collect the data
  
    IF (nchs == 0) THEN
      jchs = 1
      jche = 25
    ELSE
      jchs = nchs
      jche = nche
    ENDIF
  
  chan_loop:&
    DO jchans = jchs, jche
  
      IF (jchans > max_chan) EXIT chan_loop
      ians = jchans*2
  
  sat_loop:&
      DO isatn=1, num_sat 
  
        ic = 1
  
        WRITE(interim,'(I6)') date
        READ(interim,'(3I2)') yyobs, mmobs, ddobs
  
        CALL REWIND_BIAS(UNIT=iunit)
  
        PRINT *, ' FILE, DATE: ', iunit, yyobs, mmobs, ddobs
  
        icinput = 0
  
  read_loop:&
        DO
          CALL READ_BIAS(UNIT=iunit,RADS=tovs,IERR=ier)
          IF (ier /= 0) EXIT read_loop
  
          icinput = icinput + 1
          IF (icinput < 3) CALL PRINT_BIAS(tovs)
  
          SELECT CASE(tovs%proc_flag)
          CASE(8)
            iret = 3
          CASE(16)
            iret = 2
          CASE(32)
            iret=1
          END SELECT
  
          ipfm = tovs%sat_no
  
          ilndsea = tovs%land
          IF (icinput < 3) PRINT '(i10)', ilndsea, ipfm, isatn, nret, iret
  
!           REJECT DATA
  
          IF ((.not.plot_land  ) .AND. (ilndsea /= 1)) THEN
            IF (icinput < 3) PRINT * ,'LAND/SEA REJECT'
            CYCLE read_loop
          ENDIF
  
          IF ((nret /= 0) .AND. (iret /= nret)) THEN
            IF (icinput < 3) PRINT * ,'RETRIEVAL TYPE REJECT'
            CYCLE read_loop
          ENDIF
  
          IF (ipfm /= isat(isatn)) THEN
            PRINT * ,'WRONG SATELLITE', ipfm
            CYCLE read_loop 
          ENDIF

!         IF ((tovs%hour < 21) .AND. (tovs%hour > 2)) THEN
!         IF ((tovs%hour < 3) .OR. (tovs%hour > 8)) THEN
!         IF ((tovs%hour < 9) .OR. (tovs%hour > 14)) THEN
!         IF ((tovs%hour < 15) .OR. (tovs%hour > 20)) THEN
!           PRINT *, 'OUT TIME RANGE', tovs%hour
!           CYCLE read_loop
!         ENDIF
  
          xlat = tovs%lat                         ! Check lat/long bounds.
          xlon = tovs%long
  
          IF (xlon < 0.0) xlon = xlon + 360.0
  
          gm(ic) = 1.0 + xlon/gridx + REAL(nwrap,8)
          gn(ic) = 1.0 + (xnorth - xlat)/gridy
  
          IF ((gn(ic) < 0.0) .OR. (gn(ic) > REAL(nlat+1))) THEN
            PRINT 110, xlat, gn(ic), ic
            110 FORMAT(1X,'POINT OUT OF DOMAIN: LAT=',G13.5,', GN=',G13.5,', IC=',I10)
            CYCLE read_loop
          ENDIF
          IF ((gm(ic) < REAL(nwrap)) .OR.  (gm(ic) > REAL(nlon+nwrap+1))) THEN
            PRINT 111, xlon, gm(ic), ic
            111 FORMAT(1X,'POINT OUT OF DOMAIN: LON=',G13.5,', GM=',G13.5,', IC=',I10)
            CYCLE read_loop
          ENDIF
  
          z(ic) = tovs%deviation(jchans)

          IF (biascor) z(ic) = z(ic) - tovs%bias_corr(jchans)

          zt(ic) = z(ic)
  
          IF (ABS(z(ic)) >  99.0) THEN
            IF (z(ic) /= zmiss) PRINT *,'OUT OF RANGE', z(ic),tovs%day,tovs%hour
            CYCLE read_loop
          ENDIF
!   chan 8 check if not zero 
          IF ( chxck .ne. 0. )THEN 
           IF ( abs( tovs%deviation(chck)) > chxck )then
                   if(ic < 100 ) &
                  PRINT *,'OUT OF RANGE ch ckeck ', chck,chxck,tovs%deviation(chck)
            CYCLE read_loop
           ENDIF
          ENDIF

!                  PRINT *,'xxxxxxxxxxxx ch ckeck ', chck,chxck,tovs%deviation(chck)
!                   if(ic == 500)stop
          ic = ic + 1
  
!  --------------------------------------------------------------------------------------------
  
!           DUPLICATE THE DATA ON THE ENDS OF THE ANALYSIS REGION
!           ( 0. AND 360-DELX DEG ) SO AS TOO ENSURE CONTINUITY OF THE
!           ANALYSIS ACROSS THE GREENWICH MERIDIAN.
  
          IF (gm(ic-1) <= REAL(2*nwrap)) THEN
            gm(ic) = gm(ic-1) + REAL(nlon)
            gn(ic) = gn(ic-1)
            z(ic) = z(ic-1)
            zt(ic) = zt(ic-1)
            ic = ic + 1
          ELSEIF (gm(ic-1) >= REAL(nlon+1)) THEN
            gm(ic) = gm(ic-1) - REAL(nlon)
            gn(ic) = gn(ic-1)
            z(ic) = z(ic-1)
            zt(ic) = zt(ic-1)
            ic = ic + 1
          ENDIF
  
          IF (ic >= NORETS-3) THEN
            too_many = .TRUE.
            EXIT read_loop
          ENDIF
  
!           zretyp(iobs) = iret                        ! Retrieval type
!           zpfm(iobs) = ipfm                          ! Satellite platform id.
!           IF (iret /= 1) iobs = iobs - 1             ! Del all non clear soundings
  
          IF (IC < 50) PRINT *, xlat, xlon, z(ic-1)
  
        ENDDO read_loop
  
        99 CONTINUE
  
        IF (.NOT. too_many) THEN
          PRINT * ,' NO OF INPUT RECS ', icinput
          CALL REWIND_BIAS(UNIT=iunit)
        ELSE
          PRINT *, ' **** TOO MUCH DATA TO ANALYSE, NO MORE WILL BE USED ****'
        ENDIF
  
        ic = ic - 1
        PRINT *, ' TOTAL NUMBER OF DATA POINTS = ', ic
  
        IF (ic < 10) THEN
          PRINT *,' TOO LITTLE DATA TO CARRY OUT ANALYSIS'
          ierr = 1
          EXIT sat_loop
        ENDIF
  
!  ----------------------------------------------------------------------------------------
  
      nobs = ic
  
!     xloninc = 2.5  ! Sort data and eliminate overlapping orbits, retaining latest orbit
!     xlatinc = 2.5
!     CALL SORTDA(zt,xloninc,xlatinc,xnorth,gridy,nobs,itp,gm,gn,z)
  
      iguess = 0
      guess  = 0.0
      iposs = 0

      header(1) = date
      header(2) = 0
      header(3) = ic
      header(4) = nsat(isatn)
      header(5) = jchans
  
      CALL SCANAL(scala,wts,cor,metha,1,nlonwp,1,nlat,iguess,guess,iposs,&
                  xnorth,gridy,nobs,itp,gm,gn,z)
  
      WRITE(40) header
      WRITE(40) scala(1+nwrap:nlon+nwrap,1:nlat)
  
      CALL WRITE_GRIB(header,scala(1+nwrap:nlon+nwrap,1:nlat),'MEAN')

      DO j=1, ic                                             ! Analyse the VARIANCE
        CALL SCINEX(gm(j),gn(j),zmean,scala,1,nlonwp,1,nlat)
        z(j) =(zt(j)-zmean) ** 2
      ENDDO
  
      iguess = 0
      guess  = 0.0
      iposs = 1
  
      CALL SCANAL(scala,wts,cor,metha,1,nlonwp,1,nlat,iguess,guess,iposs,&
                  xnorth,gridy,nobs,itp,gm,gn,z)
  
!     OUTPUT THE ANALYSIS   OF VARIANCE (SD)
  
      WHERE (scala(1:nlonwp,1:nlat) <= 0.0)
        scala(1:nlonwp,1:nlat) = 0.0001
      ENDWHERE
      scala(1:nlonwp,1:nlat) = SQRT(scala(1:nlonwp,1:nlat))
  
      iaps = iaps + 1
  
      WRITE(42) header
      WRITE(42) scala(1+nwrap:nlon+nwrap,1:nlat)
  
      CALL WRITE_GRIB(header,scala(1+nwrap:nlon+nwrap,1:nlat),'SD  ')

      ENDDO sat_loop
    ENDDO chan_loop
  
    END SUBROUTINE CRESSMAN
  
  
    SUBROUTINE MAGPLT(xnorthd,gridyd,nobs,itpd,gmd,gnd,zd,ians,iaps,plot_land)
  
    IMPLICIT NONE
  
    INTEGER, PARAMETER :: nplotx = 1        ! Number of plots in the x direction
    INTEGER, PARAMETER :: nploty = 1        ! Number of plots in the y direction

    REAL, PARAMETER :: px = 29.7
    REAL, PARAMETER :: py = 21.0
!   REAL, PARAMETER :: px = 21.0
!   REAL, PARAMETER :: py = 29.7

    REAL, PARAMETER :: xoffy = 0.0          ! Offset of each plot
    REAL, PARAMETER :: yoffx = 0.0

    REAL(KIND=8), INTENT(IN) :: gmd(NORETS), gnd(NORETS), zd(NORETS)
    REAL(KIND=8), INTENT(IN) :: xnorthd, gridyd
    INTEGER,      INTENT(IN) :: nobs, itpd, ians, iaps
  
    INTEGER :: header(5)

    REAL :: gm(NORETS), gn(NORETS), z(NORETS)
  
    REAL(KIND=8) :: array(JPNLON,JPNLAT)
    LOGICAL :: plot_land  
  
    REAL :: arrays(JPNLON,JPNLAT)
    REAL :: xlsm(JPNLON,JPNLAT), org(JPNLON,JPNLAT)
    REAL :: pc(8) = (/0.1, 0.2, 0.4, 0.8, 0.1, 1.5, 2.0, 5.0/)
  
    INTEGER :: nwrap = 0, nlon = JPNLON, nlat = JPNLAT
    INTEGER :: plt, idate, itime, noobs, isatn, ichan,i,j
  
    REAL :: xnorth, gridx, gridy
    REAL :: psubx, psuby, xpos, ypos
  
    xnorth = REAL(xnorthd)
    gridy = REAL(gridyd)
  
!   PRINT *, 'parameters:xnorth,gridy,nobs,itpd,ians,iaps'
    PRINT *, xnorth,gridy,nobs,itpd,ians,iaps
  
!   z = REAL(zd)
!   gm = REAL(gmd)
!   gn = REAL(gnd)
  
  plotloop:&
    DO plt=1, iaps
  
      PRINT * ,' PLOT NO', plt
  
      gridx = 360.0/REAL(nlon)
  
!     Initialise the MAGICS plot packagE

      CALL POPEN
      CALL PSETC('ps_device','ps_vax_c')                     !!! change to ps
!     CALL PSETR('ps_scale',0.8)                           !!! change to ps
!     CALL PSETC('LAYOUT','POSITIONAL')
    ! CALL PSETC('PLOT_DIRECTION','HORIZONTAL')
!     CALL PSETC('PLOT_DIRECTION','VERTICAL')
      CALL PSETR('SUPER_PAGE_X_LENGTH',px)
      CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('SUBPAGE_MAP_PROJECTION','CYLINDRICAL')
      CALL PSETC('SUBPAGE_FRAME','ON')

      CALL PSETR('LEGEND_BOX_X_LENGTH',4.5)
!     CALL PSETR('LEGEND_BOX_Y_LENGTH',8.0)
      CALL PSETC('LEGEND_TEXT_FORMAT','(F4.1)')
      CALL PSETI('LEGEND_COLUMN_COUNT',9)
      CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.1)

      CALL PSETR('PAGE_X_LENGTH',px/nplotx)
      CALL PSETR('PAGE_Y_LENGTH',py/nploty)

      CALL PSETR('PAGE_X_POSITION',0.0)
!     CALL PSETR('PAGE_Y_POSITION',py/nploty)

! Now set the subpage size

      psubx = px/nplotx - 2.0*xoffy
      psuby = py/nploty - 2.0*yoffx
      PRINT *, 'SUBPAGE SIZE : ', psubx, psuby

!     CALL PSETR('SUBPAGE_X_LENGTH',psubx)
!     CALL PSETR('SUBPAGE_Y_LENGTH',psuby)

!     Read and decode landsea mask
  
      CALL PSETC('GRIB_INPUT_TYPE','FILE')
      CALL PSETI('GRIB_INPUT_FILE_UNIT',11)
      CALL PSET1R('GRIB_OUTPUT_FIELD',xlsm,54000)
      CALL PSETI('GRIB_FIELD_POSITION',1)
  
      CALL PSETC('PAGE_ID_LINE','OFF')
  
!     PRINT* ,'PARAMETERS   :', aselat,anwlon,anwlat,aselon
  
      CALL PSETC('INPUT_FIELD_ORGANIZATION','GAUSSIAN')                !  PS
      CALL PSETR('SUBPAGE_LOWER_LEFT_LATITUDE',aselat)                 !  PS1
      CALL PSETR('SUBPAGE_LOWER_LEFT_LONGITUDE',anwlon)                !  PS2
      CALL PSETR('SUBPAGE_UPPER_RIGHT_LATITUDE',anwlat)
      CALL PSETR('SUBPAGE_UPPER_RIGHT_LONGITUDE',aselon)
  
!     Define the projection, grid and coastline
  
      CALL PSETC('MAP_GRID','ON')

      CALL PSETC('SUBPAGE_FRAME_COLOUR','TAN')
      CALL PSETC('MAP_COASTLINE_COLOUR','OCHRE')
      CALL PSETC('MAP_GRID_COLOUR','TAN')
      CALL PSETR('MAP_GRID_LATITUDE_INCREMENT',(anwlat-aselat)/6.0)
      CALL PSETR('MAP_GRID_LONGITUDE_INCREMENT',(aselon-anwlon)/6.0)
      CALL PSETC('MAP_COASTLINE','ON')
      CALL PSETC('MAP_COASTLINE_RESOLUTION','MEDIUM')
      CALL PSETC('MAP_COASTLINE_STYLE','SOLID')
      CALL PSETC('MAP_COASTLINE_LAND_SHADE','ON')
      CALL PSETC('MAP_COASTLINE_LAND_SHADE_COLOUR','BEIGE') 

      CALL PSETC('MAP_GRID_LINE_STYLE','SOLID')
      CALL PSETI('MAP_GRID_THICKNESS',1)
      CALL PSETR('MAP_GRID_LONGITUDE_REFERENCE',-180.0)

      CALL PSETC('MAP_LABEL_QUALITY','HIGH')
      CALL PSETR('MAP_LABEL_HEIGHT',0.2)
  
      CALL PGRIB

      CALL PSETC('PAGE_FRAME','ON')
      CALL PSETR('TEXT_REFERENCE_CHARACTER_HEIGHT',0.5)

      CALL PSETC('LEGEND','ON')
      CALL PSETC('CONTOUR','OFF')
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','INTERVAL')
      CALL PSETC('CONTOUR_HILO','OFF')
      CALL PSETC('CONTOUR_SHADE','ON')
      CALL PSETC('CONTOUR_SHADE_METHOD','AREA_FILL')
      CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')
      CALL PSETC('CONTOUR_LABEL_QUALITY','HIGH')
      CALL PSETC('CONTOUR_LABEL_QUALITY','HIGH')
      CALL PSETR('CONTOUR_LABEL_HEIGHT',0.15)
  
      CALL PSETI('TEXT_LINE_COUNT',4)
      CALL PSETC('INPUT_FIELD_ORGANIZATION','GAUSSIAN')
      CALL PSETR('INPUT_FIELD_INITIAL_LONGITUDE',0.0)
      CALL PSETR('INPUT_FIELD_INITIAL_LATITUDE',xnorth)
      CALL PSETR('INPUT_FIELD_LONGITUDE_STEP',gridx)
      CALL PSETR('INPUT_FIELD_LATITUDE_STEP',-gridy)
  
      READ(40) header

      idate = header(1)
      itime = header(2)
      noobs = header(3)
      isatn = header(4)
      ichan = header(5)
  
      PRINT *, 'idate', idate
      PRINT *, 'itime', itime
      PRINT *, 'noobs', noobs
      PRINT *, 'isatn', isatn
      PRINT *, 'ichan', ichan
      PRINT *, 'edate', edate
      PRINT *, 'freq',  freq
  
      CALL PSETI('TEXT_INTEGER_1',idate)
      CALL PSETI('TEXT_INTEGER_2',itime)
      CALL PSETI('TEXT_INTEGER_3',noobs)
      CALL PSETI('TEXT_INTEGER_4',isatn)
      CALL PSETI('TEXT_INTEGER_5',ichan)
      CALL PSETI('TEXT_INTEGER_6',edate)
      CALL PSETI('TEXT_INTEGER_7',freq)
      CALL PSETC('TEXT_CHARACTER_1',ctext)
      CALL PSETC('TEXT_CHARACTER_2',dtext)
  
      CALL PSETC('TEXT_LINE_1','@TEXT_CHARACTER_2@')
  
      CALL PSETC('TEXT_LINE_2', ' <C>H @TEXT_INTEGER_5@  '//&
                                ' @TEXT_CHARACTER_1@')
  
      CALL PSETC('TEXT_LINE_3', '<S>tart <D>ATE: @TEXT_INTEGER_1@  '//&
                                '<E>nd <D>ate: @TEXT_INTEGER_6@,  '//&
                                '<F>req=@TEXT_INTEGER_7@,  <N>O <O>BS:@TEXT_INTEGER_3@')

      CALL PSETC('TEXT_LINE_4','A>NALYSIS OF <M>EAN')
  
!     Plotting of data.
  
      xpos = xoffy
      ypos = yoffx

      PRINT *, 'SUBPAGE POSITION (MEAN) : ', xpos, ypos

!     Read the analysed field MEAN
      
      READ(40) array(1+nwrap:nlon+nwrap,1:nlat)
  
      arrays = REAL(array)
  
!     PRINT *, 'ARRAYS MEAN'
!     PRINT 344, arrays
      344 FORMAT(1X,20F6.2)
  
      IF (.not.plot_land ) THEN
        WHERE ( xlsm > 0 )
          arrays = 21.0
        ENDWHERE
      ENDIF
!     print * ,' input',nlon,nlat
!     do i=1,nlon
!     do j=1,nlat
!     if(ARRAYS(i,j) > 10.)print * ,' ARRAYS(i,j) ',ARRAYS(i,j),i,j
!     if(ARRAYS(i,j) > 10.)ARRAYS(i,j)=10.
!     if(ARRAYS(i,j) < -10.)print * ,' ARRAYS(i,j) ',ARRAYS(i,j),i,j
!     if(ARRAYS(i,j) < -10.)ARRAYS(i,j)=-10.
!     enddo
!     enddo
!          PRINT 344, arrays 
      CALL PSET2R('INPUT_FIELD',ARRAYS,nlon,nlat)
      CALL PSETR('INPUT_FIELD_SUPPRESS_ABOVE',20.0)
      CALL PTEXT

  
      CALL PSETR('CONTOUR_INTERVAL',cint)
      CALL PSETR('CONTOUR_REFERENCE_LEVEL',cint)
      CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',cint)
      CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cint*11.0)
      CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','YELLOW')
      CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
      CALL PCONT

      CALL PSETR('CONTOUR_REFERENCE_LEVEL',-cint)
      CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',-cint*10.0)
      CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',-cint)
      CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','PURPLE')
      CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','YELLOW_GREEN')
      CALL PCONT

      if(.not. plot_land)CALL PCOAST
      CALL PSETC('MAP_COASTLINE_LAND_SHADE','OFF')
      CALL PCOAST

        CALL PNEW('PAGE')
!     Contour the radiance dev

      IF (Std_Dev) THEN
        CALL PSETR('PAGE_X_POSITION',0.0)
        CALL PSETR('PAGE_Y_POSITION',0.0)


        CALL PSETR('LEGEND_BOX_X_LENGTH',4.5)
!       CALL PSETR('LEGEND_BOX_Y_LENGTH',8.0)
        CALL PSETC('LEGEND_TEXT_FORMAT','(F4.1)')
        CALL PSETI('LEGEND_COLUMN_COUNT',9)
        CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.1)
  
        READ(42) header
        READ(42) array(1+nwrap:nlon+nwrap,1:nlat)                               ! Read the SD
  
        arrays = REAL(array)
  
        PRINT *, 'ARRAYS SD'
  
        IF (.not.plot_land ) THEN
          WHERE (xlsm > 0)
            arrays = 21.0
          ENDWHERE
        ENDIF
      do i=1,nlon
      do j=1,nlat
      if(ARRAYS(i,j) > 1000.)ARRAYS(i,j)=1000.
      if(ARRAYS(i,j) < -1000.)ARRAYS(i,j)=-1000.
      enddo
      enddo

        CALL PSET2R('INPUT_FIELD',ARRAYS,nlon,nlat)
        CALL PSETR('INPUT_FIELD_SUPPRESS_ABOVE',20.0)
        CALL PSETC('TEXT_LINE_4','A>NALYSIS OF <S>TD <D>EV')
        CALL PSETC('MAP_COASTLINE_LAND_SHADE','ON')
        CALL PTEXT

        CALL PSETR('CONTOUR_INTERVAL',cint)
        CALL PSETR('CONTOUR_REFERENCE_LEVEL',cint)
        CALL PSETR('CONTOUR_SHADE_MIN_LEVEL',cint)
        CALL PSETR('CONTOUR_SHADE_MAX_LEVEL',cint*10.0)
        CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','SKY')
        CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
        CALL PCONT
          if(.not. plot_land)CALL PCOAST

        CALL PSETC('MAP_COASTLINE_LAND_SHADE','OFF')
          CALL PCOAST
        CALL PNEW('PAGE')


      ENDIF
  
    ENDDO plotloop
  
    CALL PCLOSE
  
    END SUBROUTINE MAGPLT
  
    SUBROUTINE WRITE_GRIB(header,data,label)
  
    IMPLICIT NONE
  
!   WRITE_GRIB - Subroutine to write analyses radiance field to GRIB.

!   Reference.
!   ----------

!   WMO Manual on Codes for GRIB definition.
!   WMO Publication No. 9, Volume B, for grid catalogue numbers.

!   ECMWF Meteorological Bulletin M1.9/4 - Accessing GRIB and BUFR data
!   (for a description of the subroutines PBOPEN, PBGRIB and PBCLOSE.)

!   Arrays are dimensioned to accommodate T213/N160 data volumes.
    INTEGER, PARAMETER :: JPACK=280000

    INTEGER,          INTENT(IN) :: header(5)
    REAL(KIND=8),     INTENT(IN) :: data(:,:)
    CHARACTER(LEN=4), INTENT(IN) :: label
 
    INTEGER, SAVE :: LENOUT
    INTEGER, SAVE :: ISEC0(2)                       ! Array for section 0 of GRIB message.
    INTEGER, SAVE :: ISEC1(512)                     ! Array for section 1 of GRIB message.
    INTEGER, SAVE :: ISEC2(512)                     ! Array for section 2 of GRIB message.
    INTEGER, SAVE :: ISEC3(2)                       ! Array for section 3 of GRIB message.
    INTEGER, SAVE :: ISEC4(512)                     ! Array for section 4 of GRIB message.
 
    REAL, SAVE :: ZSEC2(512)                        ! Array for section 2 of GRIB message.
    REAL, SAVE :: ZSEC3(2)                          ! Array for section 3 of GRIB message.
  
!   Array for real parameters from section 4 of GRIB message.
!   This is the binary data section and the array to hold
!   the decoded data may need to be 4 times as long as that
!   for the encoded data.
  
    REAL :: ZSEC4(JPACK*4)
  
    INTEGER :: INBUFF(JPACK)                  ! Array to read in encoded data.
 
    CHARACTER(LEN=1) :: YOPER
    CHARACTER(LEN=6) :: ctmp
 
    INTEGER :: ddobs, mmobs, yyobs
    INTEGER :: file
    INTEGER :: IWORD, IERR

    INTEGER :: ILENB = JPACK*4, IPUNP = JPACK*4 
    INTEGER :: nwrap = JPNWRAP, nlon = JPNLON, nlat = JPNLAT

    LOGICAL, SAVE :: first = .TRUE.
 
    IF (first) THEN
      OPEN(45,FORM='UNFORMATTED')
      READ(45) LENOUT
      READ(45) ISEC0, ISEC1, ISEC2, ISEC3, ISEC4
      READ(45) ZSEC2, ZSEC3
      CLOSE(45)
      first = .FALSE.
    ENDIF
 
    WRITE(ctmp,'(I6)') header(1)
    READ(ctmp,'(3I2)') yyobs, mmobs, ddobs
 
    ISEC1(10) = yyobs
    ISEC1(11) = mmobs
    ISEC1(12) = ddobs
    ISEC1(13) = 0
    ISEC1(14) = 0
 
    ZSEC4 = RESHAPE(REAL(data),(/JPACK*4/),(/0.0/))
 
    YOPER = 'C'                                      ! 'C' function to code (pack) GRIB message.
    IERR = 1
    ILENB = LENOUT + 1000
 
    CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,ZSEC3,ISEC4,&
                 ZSEC4,IPUNP,INBUFF,ILENB,IWORD,YOPER,IERR)
 
    CALL PBWRITE(gunit,INBUFF,ILENB,IERR)
 
    RETURN
    END SUBROUTINE WRITE_GRIB

  END PROGRAM PLTRAD
