PROGRAM GEOS_SCREEN
!--------------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input satellite data from geostationary satellites
!     -> basic checks on TB, (time), thinning
!
!     INPUT :
!     -------
!       BUFR formatted observations (if format changes, adapt this program !!)
!       INPUT file :            example
!          file_in              BUFR input file
!          file_out             BUFR output file (screened observations)
!          nsat                 number of satellites in input file
!          isat(1:nsat)         satellites identifications in input file
!          thinbox(1:nsat)      > 0.  : thinning box size in degrees
!                               = -1. : no thinning, keep all valid data
!                               = -9. : delete all data from this satellite
!
!        Example:
!          /scratch/rd/stc/cimss/gicsbt.2002002.
!          /scratch/rd/stc/cimss/gicsbt.2002002.filt
!          4
!          252 254  52 54
!          1.5 1.5 -1. -1.
!
!     METHOD
!     ------
!     Decode input BUFR file - screen/thin data and recode output BUFR file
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
!     AUTHOR.
!     -------
!          C Koepken        *ECMWF*       Jan 2002       stc
!--------------------------------------------------------------------------------
! 0. Declarations
!--------------------------------------------------------------------------------
  IMPLICIT NONE
 
! 1. BUFR related variables
!---------------------------
      INTEGER(KIND=JPIM), PARAMETER :: JSUP =     9, &
                            JSEC0=     3, &
			    JSEC1=    40, &
			    JSEC2=    64, &
			    JSEC3=     4, &
                            JSEC4=     2, &
			    JELEM= 20000, &
			    JSUBS=   400, &
			    JCVAL=   150, &
			    JBUFL=  64000, &
                            JBPW =    32, &
			    JTAB =  1000, &
			    JCTAB=   120, &
			    JCTST=  1800, &
			    JCTEXT= 1200, &
                            JWORK= 360000, &
			    JKEY=     46, &
			    JBYTE= 80000
 
      INTEGER(KIND=JPIM), PARAMETER :: KELEM= 40000
      INTEGER(KIND=JPIM), PARAMETER :: KVALS= 360000
      INTEGER(KIND=JPIM), PARAMETER :: KDLEN=     2
  
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
      INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
      INTEGER(KIND=JPIM) :: KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
      INTEGER(KIND=JPIM) :: KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
      INTEGER(KIND=JPIM) :: KEY  (JKEY),KREQ(2)
 
      REAL(KIND=JPRB) :: VALUES(KVALS),XVALUES(KVALS),VALUE(KVALS),VALS(KVALS),RQV(KELEM)
      
      INTEGER(KIND=JPIM) :: KTDLST(JELEM),KTDEXP(JELEM),KRQ(KELEM)
      INTEGER(KIND=JPIM) :: KDATA(KDLEN),KBOXR(JELEM*4)

      INTEGER(KIND=JPIM) :: IE, IRET, IERR, KBUFL, KERR, KEL, KTDLEN, KTDEXL, IWLEN, &
                 KRET, I , IK

!     INTEGER_M :: NVIND=2147483647

      CHARACTER*64 CNAMES(KELEM),CBOXN(JELEM*4)
      CHARACTER*24 CUNITS(KELEM),CBOXU(JELEM*4)
      CHARACTER*80 CVALS(KVALS)
      CHARACTER*80 CVAL(KVALS)
      
! 2. Variables and arrays for thinning/QC
!----------------------------------------
  CHARACTER(LEN=80)  :: bufr_input,bufr_output    ! input/output files
  INTEGER(KIND=JPIM), PARAMETER :: mdatsat=75000,maxsat=10,mdat=mdatsat*maxsat*24,maxid=260

  INTEGER(KIND=JPIM) ::       &
    nsat=maxsat                ,&! default : 4 satellites to treat
    numsat(1:maxsat)=(/59,50,51,52,53,54,252,253,254,256/)  ,&
                                  ! index for satellites to treat
    indtbwv(maxsat)            ,& ! array for position of TBWV in input BUFR per sat
    indd_tbwv(maxid)              ! index for position of TBWV in input BUFR
                                  !       defined for satids of MET-1...7,GOES-6...12

  DATA indd_tbwv/49*-9,10*66,190*-9,10*74,1*-9/
  REAL(KIND=JPRB)     ::      &
    thinbox(maxsat)=(/0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8/)   ! size of thinning box

  INTEGER(KIND=JPIM) ::       &
    IUNIT=10        ,& ! input unit
    OUNIT=20        ,& ! output unit
    ISAT            ,& ! sat id
    IYEAR,IMON,IDAY ,& ! date of observation
    IHOUR,IMIN,ISEC ,& ! time of observation
    itime           ,& ! time of observation at closest hour (0...23)
    ICT,ndatok(0:23),& ! counter of all reports, reports kept for one satellite per hour
    ndata           ,& ! temporally used for nujmer of dataper sat and hour
    N,NGOOD         ,& ! total/accepted number of messages
    NPASS           ,& ! number of data that pass, ok-flag
    maxbox          ,& ! maximal number of boxes
    ind,ialloc,ibox

  REAL(KIND=JPRB)     ::      &
!   RVIND=1.7E+38   ,& !
!   EPS=10.E-10     ,& !
!   XMISS=1.0E+38   ,& !
    XLAT            ,& !
    XLON            ,& !
    time            ,& ! obs time as decimal (including min, secs)
    TBWV               ! water vapour clear-sky TB

  INTEGER(KIND=JPIM), ALLOCATABLE :: &
!   box(mdat)         ,& ! box number for output into McIDAS file
    indinp(:,:,:)     ,& ! index of input (per data,hour,satellite)
    indbox(:,:,:)     ,& ! index for sorting box (per data,hour,satellite)
    imark(:,:,:)      ,& ! dummy array with 1s to count observations
    ndatsat(:,:)         ! number of obs per satellite, hour

  REAL(KIND=JPRB), ALLOCATABLE    :: & ! arrays for keeping selected info of each data point
    olat(:,:,:)       ,& ! lat of all obs
    olon(:,:,:)          ! lon of all obs
!   qi(:,:,:)         ,& ! quality indicator for (TB-WV) observation
!   clear(:,:,:)         ! percentage of clear spots in clear-sky radiance mean

  LOGICAL,ALLOCATABLE ::   &
    lboxfull(:,:)     ,&! flag for each possible box and hour
    lkeep(:)          ,&! flag for selection of input bufrs
    lsel(:,:,:)         ! flag for selection of obs sorted by sat and hour

  LOGICAL :: lout_asc=.false. !switch for ascii McIDAS output of input/selected data
    
!--------------------------------------------------------------------------------
! 1. Read namelist parameters , initialize
!--------------------------------------------------------------------------------
   PRINT *,'Starting pre-screening of geostationary clear-sky radiances'
   PRINT *,' Data size limits maxsat/mdatsat/mdat: ',maxsat,mdatsat,mdat

   READ(5,'(a)') bufr_input
   READ(5,'(a)') bufr_output
   READ(5,*) nsat
   IF (nsat > maxsat) THEN
     WRITE(0,*)'Too many satellites, increase maxsat in geos_prescreen.F90'
     WRITE(0,*)'Recompilation will be necessary!'
     CALL ABOR1('GEOS_PRESCREEN: too many satellites')
   ENDIF
   READ(5,*) numsat(1:nsat)
   READ(5,*) thinbox(1:nsat)

   PRINT*, 'GEOS-screening input        : ',TRIM(bufr_input)
   PRINT*, 'GEOS-screening output       : ',TRIM(bufr_output)
   PRINT*, 'GEOS-screening satellites   : ',numsat(1:nsat)
   PRINT*, 'GEOS-screening boxsize (deg): ',thinbox(1:nsat)

   DO isat=1,nsat
      IF (numsat(isat) > maxid) THEN
         WRITE(0,*) 'Requested satellite id bigger than maxid : ',numsat(isat),maxid
         WRITE(0,*) 'Increase/update array indd_tbwv(1:maxid) and rerun' 
         WRITE(0,*)'Recompilation will be necessary!'
         CALL ABOR1('GEOS_PRESCREEN: Requested Sat ID beyond known range')
      ENDIF
      indtbwv(isat)=indd_tbwv(numsat(isat))
   ENDDO
  
   PRINT*, '     index for TBWV in BUFR : ',indtbwv(1:nsat)
   PRINT*

!--------------------------------------------------------------------------------
! 1a. Allocate data arrays
!--------------------------------------------------------------------------------

  ierr=0
  ALLOCATE ( ndatsat(0:23,nsat)        , STAT=ialloc )  ; ierr=ierr + ialloc
  ndatsat=0
  ALLOCATE ( indinp(mdatsat,0:23,nsat) , STAT=ialloc )  ; ierr=ierr + ialloc
  ALLOCATE ( indbox(mdatsat,0:23,nsat) , STAT=ialloc )  ; ierr=ierr + ialloc
  ALLOCATE ( imark(mdatsat,0:23,nsat)  , STAT=ialloc )  ; ierr=ierr + ialloc
  imark=1
  ALLOCATE ( olat(mdatsat,0:23,nsat)   , STAT=ialloc )  ; ierr=ierr + ialloc
  ALLOCATE ( olon(mdatsat,0:23,nsat)   , STAT=ialloc )  ; ierr=ierr + ialloc
  ALLOCATE ( lkeep(mdat)               , STAT=ialloc )  ; ierr=ierr + ialloc
  lkeep = .true.
  ALLOCATE ( lsel(mdatsat,0:23,nsat)   , STAT=ialloc )  ; ierr=ierr + ialloc
  lsel = .true.

  IF (ierr /= 0) THEN
     CALL ABOR1('GEOS_PRESCREEN: Error allocating fields ')
  ENDIF

!--------------------------------------------------------------------------------
! 2. Open input file
!--------------------------------------------------------------------------------
  IRET=0 
  CALL PBOPEN(IUNIT,bufr_input,'r',IRET)

  IF(IRET.EQ.-1) CALL ABOR1('open failed')
  IF(IRET.EQ.-2) CALL ABOR1('Invalid file name')
  IF(IRET.EQ.-3) CALL ABOR1('Invalid open mode specified')
  If(IRET /= 0) CALL ABOR1('GEOS_PRESCREEN: PBOPEN failure')

  IF (lout_asc) THEN
     OPEN (30,FILE='/scratch/rd/stc/cimss/bufrin.asc')
     OPEN (31,FILE='/scratch/rd/stc/cimss/bufrout.asc')
     WRITE(30,'(a)')'DAY TIME SEC IDN LAT LON IBOX'
     WRITE(31,'(a)')'DAY TIME SEC IDN LAT LON IBOX'
  ENDIF

!--------------------------------------------------------------------------------
! 3. Read loop
!--------------------------------------------------------------------------------
  IRET=0
  N=0        ! counter of messages
  ICT=0      ! counter of all report subsets (messages*subsets)
  read_loop : DO WHILE (IRET == 0)
    IERR=0
    KBUFL=0
    IRET=0
    CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

    IF(IRET.EQ.-1) CYCLE read_loop

    N=N+1                ! count number of messages read
!
! EXPAND BUFR MESSAGE.
!---------------------
    CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

    IF(KERR.NE.0) THEN
       PRINT*,'Error in BUS012: ',KERR
       PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
       KERR=0
       CYCLE read_loop
    END IF
!
    IF(KSUP(6).GT.1) THEN
       KEL=JWORK/KSUP(6)
       CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
               KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
    ELSE 
       KEL=KELEM
       CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
               KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
    END IF

    CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
    IF(KERR.NE.0) CALL ABOR1('GEOS_PRESCREEN: Error in BUSEL')

!   print*,'input pack contains:',KSUP(6),' subs: len=',KEL

!     
! LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
!------------------------------------------
    subsets : DO IK=1,KSUP(6)
      ict=ict+1

      ISAT=NINT( min(1000.0_JPRB,VALUES((IK-1)*KEL+1)) )
      ISAT= max(   0_JPIM,ISAT)
      IYEAR=NINT( min(2100.0_JPRB,VALUES((IK-1)*KEL+6)) )
      IYEAR= max(-1_JPIM,IYEAR) 
      IMON=NINT( min(1000.0_JPRB,VALUES((IK-1)*KEL+7)) )
      IMON= max(-1_JPIM,IMON)
      IDAY=NINT( min(1000.0_JPRB,VALUES((IK-1)*KEL+8)) )
      IDAY= max(-1_JPIM,IDAY)
      IHOUR=NINT( min(1000.0_JPRB,VALUES((IK-1)*KEL+9)) )
      IHOUR= max(-1_JPIM,IHOUR)
      IMIN=NINT( min(1000.0_JPRB,VALUES((IK-1)*KEL+10)) )
      IMIN= max(-1_JPIM,IMIN)
      ISEC=NINT( min(1000.0_JPRB,VALUES((IK-1)*KEL+11)) )
      ISEC= max(-1_JPIM,ISEC)
      XLAT=VALUES((IK-1)*KEL+12)
      XLON=VALUES((IK-1)*KEL+13)

      ind=0
      DO i=1,nsat
         IF (isat == numsat(i)) ind=i
      ENDDO
      IF (ind == 0) THEN
         PRINT *,'Unknown satellite number in data file - I don''t know what to do with it !',isat
         PRINT *,'Please specify it in input variable numsat '
         PRINT *,'    [increase maxsat in program if total number of satellites to treat > maxsat  '
         PRINT *,' - and specify it as default in geos_prescreen (numsat, thinbox)] ',&
                 ' - and rerun !'
         CALL ABOR1('GEOS_PRESCREEN: Unknown satellite ID')
      ENDIF

      TBWV=VALUES((IK-1)*KEL+indtbwv(ind))
      IF (lout_asc) WRITE(30,1000) 20020102,400,50,ISAT, &
                    XLAT,(-1.)*XLON,0,TBWV
  1000   FORMAT(i8,1x,i4,1x,i2,1x,i3,f8.2,f8.2,i8,1x,f6.1)

!--------------------------------------------------------------------------------
! 3.a Basic checks :  - valid time
!                     - valid lat lon
!                     - keep only data points where WV channel data present
!                       and reasonable
!--------------------------------------------------------------------------------
      lkeep(ict)=.true.

! Data are checked at data reception for reasonable date/time since ~mid Jan 2002
! (date check done here is sufficient to screen out any of the faulty 
!  GOES data that were received before this date)
! Warning: no accurate check for days per month and leap years..., introduce
!          if needed
      IF(IYEAR < 1960 .or. IMON > 12 .or. IDAY .GT. 31) THEN
         PRINT *,'Exclude for sat ',numsat(ind),' data at year/mon/day/hour/min/sec: ',&
                  IYEAR,IMON,IDAY,IHOUR,IMIN,ISEC
         lkeep(ict)=.false.
      ENDIF
      IF(IHOUR >= 24 .or. IMIN > 60 .or. ISEC .GT. 60) THEN
         PRINT *,'Exclude for sat ',numsat(ind),' data at year/mon/day/hour/min/sec: ',&
                  IYEAR,IMON,IDAY,IHOUR,IMIN,ISEC
         lkeep(ict)=.false.
      ENDIF
      IF(XLAT.GT. 90. .OR. XLAT.LT. -90. .OR.&
         XLON.GT.180. .OR. XLON.LT.-180.) THEN
           PRINT *,'Exclude for isat ',numsat(ind),' the point lat/lon: ',XLAT,XLON
           lkeep(ict)=.false.
      ENDIF

      IF (TBWV < 150. .or. TBWV > 350. ) THEN
         lkeep(ict)=.false.
      ENDIF

!     keep info needed for thinning in arrays per satellite, hour
      time = IHOUR + REAL(IMIN)/60. + REAL(ISEC)/3600.
      itime = NINT (time)
      IF (itime == 24) itime = 0
      IF (itime < 0 .or. itime > 23) THEN
!        assign a time also to data with silly times just
!        to allow passing through sorting, but datum will be
!        excluded during selection as it has been flagged already with lkeep(ict)=.false.
         itime=0
      ENDIF

      ndatsat(itime,ind)=ndatsat(itime,ind) + 1

      IF (ndatsat(itime,ind) > mdatsat) THEN
         WRITE(0,*) 'Too many data points for satellite ',numsat(ind)
         WRITE(0,*) ndatsat(itime,ind), ' data found at time ',itime
         WRITE(0,'(A40)') 'Check that data has not been duplicated!'
         WRITE(0,'(A46)') 'Increase mdatsat in geos_prescreen and rerun !'
         WRITE(0,*)'Recompilation will be necessary!'
         CALL ABOR1('GEOS_PRESCREEN: Too many data points')
      ENDIF
      indinp(ndatsat(itime,ind),itime,ind) = ict
      olat  (ndatsat(itime,ind),itime,ind)   = xlat
      olon  (ndatsat(itime,ind),itime,ind)   = xlon
      lsel  (ndatsat(itime,ind),itime,ind)   = lkeep(ict)

    ENDDO subsets
  ENDDO read_loop

  CALL PBCLOSE(IUNIT,IRET)

  PRINT *
  PRINT *,'Total number of input messages/data(=all subsets) :',N,ICT

!--------------------------------------------------------------------------------
! 4. Sorting into boxes (per satellite and hour)
!--------------------------------------------------------------------------------

  indbox = 0
  DO isat=1,nsat

    IF (thinbox(isat) > 0.) THEN
      DO itime=0,23
         ndata=ndatsat(itime,isat)
         IF (ndata > 0) THEN
            CALL GEOBOX(ndata,olat(1:ndata,itime,isat), &
                                   olon(1:ndata,itime,isat), &
                                   thinbox(isat)             , &
                                   indbox(1:ndata,itime,isat))
            PRINT *,'Sorting into boxes for sat/hour/ndata : ',numsat(isat),itime,ndata, &
                    '     min/max box index=', &
                    MINVAL(indbox(1:ndata,itime,isat)), &
                    MAXVAL(indbox(1:ndata,itime,isat))
         ELSE
!           PRINT *,'NO data            for sat/hour/ndata : ',numsat(isat),itime,ndata
         ENDIF
      ENDDO
    ELSE
       PRINT *,'NO sorting requested for for sat/ndata : ',numsat(isat),SUM(ndatsat(:,isat))
    ENDIF

    PRINT *

  ENDDO

!--------------------------------------------------------------------------------
! 5. Do the thinning/keep all/delete all  if thinbox > 0. / =-1. / else (=-9.)
!   
! implement in future :
!    - make data selection not random, but dependen on QI information,
!           e.g. percentage of clear data or quality indicators(if available)
!--------------------------------------------------------------------------------

  maxbox=MAX(1,MAXVAL(indbox(:,:,:)))
  ialloc = 0
  ALLOCATE ( lboxfull(maxbox,0:23) , STAT=ialloc ) 
  IF (ialloc /= 0) THEN
     CALL ABOR1('GEOS_PRESCREEN: Error allocating field')
  ENDIF

  DO isat=1,nsat
     lboxfull=.false.

!    GOES satellites
     IF (thinbox(isat) > 0.) THEN

        PRINT *,'Thinning result for sat  :',numsat(isat),'  thinning box size :',thinbox(isat)
        DO itime=0,23
           ndatok(itime)=0
           DO i=1,ndatsat(itime,isat)
              ibox=indbox(i,itime,isat)
!             select data point if valid data and box not full yet
              IF (lsel(i,itime,isat) .and. .not.lboxfull(ibox,itime)) THEN
                 ndatok(itime)=ndatok(itime)+1
                 lboxfull(ibox,itime) = .true.
                 lsel(i,itime,isat)= .true.
              ELSE
                 lsel(i,itime,isat)= .false.
              ENDIF
           ENDDO
           IF (ndatsat(itime,isat) > 0) &
               PRINT *,'  hour/data in/selected data :',&
                          itime,ndatsat(itime,isat),ndatok(itime)
        ENDDO

        PRINT *,'       total                 :   ',SUM(ndatsat(:,isat)),SUM(ndatok(:))
     ELSEIF (thinbox(isat) == -1.) THEN
        PRINT *,'No thinning for sat ',numsat(isat),': All reasonable data are kept ! : '
        DO itime=0,23
           ndata=SUM( imark(1:ndatsat(itime,isat),itime,isat) ,&
                     mask=lsel(1:ndatsat(itime,isat),itime,isat) )
           IF (ndata > 0) PRINT *,'  hour/data in/valid data    :',&
                                     itime,ndatsat(itime,isat),ndata
        ENDDO
     ELSE
        PRINT *,'WARNING: NO DATA of satellite ',numsat(isat),' are kept ! (thinning index=-9)'
        PRINT *,'         number of excluded data :',SUM(ndatsat(:,isat))
        lsel(:,:,isat) = .false.
     ENDIF
  ENDDO
  PRINT*

  DEALLOCATE(lboxfull)

! remap selection onto order of all input bufr observations
!----------------------------------------------------------
  DO isat=1,nsat
    DO itime=0,23
      DO i=1,ndatsat(itime,isat)
        lkeep(indinp(i,itime,isat)) = lkeep(indinp(i,itime,isat)) .and. lsel(i,itime,isat)
!       box(indinp(i,itime,isat)) = indbox(i,itime,isat)
!       PRINT *,'sel :',olat(i,itime,isat),olon(i,itime,isat), &
!                       indbox(i,itime,isat),lsel(i,itime,isat)
      ENDDO
    ENDDO
  ENDDO

!--------------------------------------------------------------------------------
! 6. Second read loop : 
!    - open files
!    - read messages
!    - write back the messages selected to be kept into output file
!--------------------------------------------------------------------------------
! Open file
!----------
  IRET=0 
  CALL PBOPEN(IUNIT,bufr_input,'r',IRET)
  CALL PBOPEN(OUNIT,bufr_output,'w',IRET)

  IF(IRET.EQ.-1) CALL ABOR1('open failed')
  IF(IRET.EQ.-2) CALL ABOR1('Invalid file name')
  IF(IRET.EQ.-3) CALL ABOR1('Invalid open mode specified')
  IF(IRET /= 0) CALL ABOR1('GEOS_PRESCREEN: Error in PBOPEN')

! Read message and split into subsets
!-------------------------------------
  IRET=0
  N=0        ! counter of messages
  ICT=0      ! counter of all report subsets (messages*subsets)
  NGOOD=0    ! counter of all good subsets
  read_loop2 : DO WHILE (IRET == 0)
    IERR=0
    KBUFL=0
    IRET=0
    CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
    IF(IRET.EQ.-1) CYCLE read_loop2

    N=N+1                ! count number of messages read
! expland message
!---------------------
    CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

    IF(KERR.NE.0) THEN
       PRINT*,'Error in BUS012: ',KERR
       PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
       KERR=0
       CYCLE read_loop2
    END IF
!
    IF(KSUP(6).GT.1) THEN
       KEL=JWORK/KSUP(6)
       CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
               KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
    ELSE 
       KEL=KELEM
       CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
               KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
    END IF

    CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
    IF(KERR.NE.0) CALL ABOR1('GEOS_PRESCREEN: Error in BUSEL')

!   print*,'INPUT pack contains:',KSUP(6),' subs: len=',KEL

!     
! LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
!------------------------------------------
    NPASS=0
    subsets2 : DO IK=1,KSUP(6)
      ict=ict+1
      IF(lkeep(ICT))THEN
         NPASS=NPASS+1       ! good messages per message block
         NGOOD=NGOOD+1       ! total number of good messages
         DO IE=1,KEL
            XVALUES((NPASS-1)*KEL+IE)=VALUES((IK-1)*KEL+IE)
         ENDDO
         IF (lout_asc) THEN
            isat=NINT(VALUES((IK-1)*KEL+1))
            ind=0
            DO i=1,nsat
               IF (isat == numsat(i)) ind=i
            ENDDO
            WRITE(31,1000) 20020102,400,50, &
                       isat                          , &
                       VALUES((IK-1)*KEL+12)         , &
                       VALUES((IK-1)*KEL+13)*(-1.)   , &
                       1,VALUES((IK-1)*KEL+indtbwv(ind))
         ENDIF
      ENDIF
    ENDDO subsets2

    KSEC3(3)=NPASS
    KBUFL=JBUFL
    KDATA(1)=0
    KDATA(2)=0
!   KDATA(3)=0
    IWLEN=4

!   print*,'OUTPUT pack contains:',NPASS,' subsets ; len=',KEL
!   print*,' total input count  ',ict
!   print*,' total output count ',ngood

    IF(NPASS.GT.0) THEN
      CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                KTDLEN,KTDLST,KDLEN,KDATA,KEL,&
                KVALS,XVALUES,CVALS,KBUFL,KBUFR,KERR) 
      CALL PBWRITE(OUNIT,KBUFR,KBUFL*IWLEN,KRET)
    ENDIF

  ENDDO read_loop2
!-----------------------------------------------------------------
  CALL PBCLOSE(IUNIT,IRET)
  CALL PBCLOSE(OUNIT,IRET)
 
  PRINT*
  PRINT*,' Total number of input data points  ',ict ,' IRET=',IRET
  PRINT*,' Total number of output data points ',ngood
  PRINT*,' End of pre screening GEOS data'

!-----------------------------------------------------------------
END PROGRAM GEOS_SCREEN

SUBROUTINE GEOBOX(KLEN,PLAT,PLON,PBSIZE,KBOX)

! SUBROUTINE GEOBOX - determines box index for satellite data thinning
!---------------------------------------------------------------------
!  -> small modifications from SUBROUTINE THIBOX (ifs/obs_preproc)
!          HEIKKI JARVINEN   ECMWF          15/AUG/1995
!          Christina Koepken ECMWF          02/Jan/2002
!
!*    PURPOSE
!     -------
!
!        THINNIG THE SATELLITE DATA REQUIRES A GEOGRAPHICALLY FIXED
!     NET OF BOXES. INDEX OF SUCH A BOX IS CALCULATED HERE.
!
!**   INTERFACE
!     ---------
!
!     ***CALL THIBOX(PLAT,PLON,PBSIZE,KBOX)
!   [ WHERE PLAT   = LATITUDE OF OBSERVATION IN RADIANS  ]
!   [       PLON   = LONGITUDE OF OBSERVATION IN RADIANS ]
!     WHERE PLAT   = LATITUDE OF OBSERVATION IN degrees
!           PLON   = LONGITUDE OF OBSERVATION IN degrees
!           PBSIZE = BOX SIZE IN DEGREES
!           KBOX   = BOX INDEX
!---------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

!     DUMMY INTEGER_M SCALARS
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN
INTEGER(KIND=JPIM), INTENT(OUT) :: KBOX(KLEN)

!     DUMMY REAL_B SCALARS
REAL(KIND=JPRB), INTENT(IN) :: PBSIZE
REAL(KIND=JPRB), INTENT(IN) :: PLAT(KLEN),PLON(KLEN)

!     LOCAL SCALARS
REAL(KIND=JPRB), SAVE :: RPI,RADIANS,RDEGREES
INTEGER(KIND=JPIM) :: ISCALE, IXC, IYC, J
REAL(KIND=JPRB) :: ZLAT, ZLON

!---------------------------------------------------------------------
!    0. Constants
!-----------------

  RPI=2.0_JPRB*ASIN(1.0_JPRB)
! RPI=2. *ASIN(1.)
  RADIANS=RPI/180.
  RDEGREES=180./RPI

!    1.       THINNING BOX INDEX
!----------------------------------

  ISCALE=1500
  !IF(PBSIZE < 360./ISCALE) CALL ABOR1('THIBOX: PBSIZE OR ISCALE TOO SMALL')
  IF(PBSIZE < 360./ISCALE) THEN
    CALL ABOR1('GEOBOX: PBSIZE or ISCALE too small')
  ENDIF

  DO J=1,KLEN
!    IF(.NOT.LDMASK(J)) CYCLE

!   ZLAT = PLAT(J)*RDEGREES
!   ZLON = PLON(J)*RDEGREES
    ZLAT = PLAT(J)
    ZLON = PLON(J)
    IF(ZLON > 180.) ZLON = ZLON - 360.

! formula below means approximatively :
! lat = [-90.,90.] , lon=[-180.,180.]
! IY  = INT(ZLAT/PBSIZE)
! IX  = INT(ZLON*COS(ZLAT*RADIANS)/PBSIZE)
! KBOX = (IY+ISCALE/2)*ISCALE + (IX+ISCALE/2)

    IYC  = NINT(ZLAT/PBSIZE)
    IXC  = MAX(NINT(360.*COS(IYC*PBSIZE*RADIANS)/PBSIZE),1)
    KBOX(J) = (IYC+ISCALE/2)*ISCALE + NINT(ZLON*IXC/360.) + ISCALE/2

!   PRINT *,'geobox:',ZLAT,ZLON,IYC,IXC,KBOX(J)

   ENDDO

  RETURN
!---------------------------------------------------------------------
END SUBROUTINE GEOBOX
