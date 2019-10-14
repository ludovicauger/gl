PROGRAM REO3_SCREEN
!--------------------------------------------------------------------------------
<<<<<<< HEAD
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE BUFR_MODULE, ONLY : BUFR_ROUND
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE BUFR_MOD, ONLY : BUFR_ROUND
>>>>>>> mf-CY46T1_bf.02
!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input ozone satellite data
!     -> basic checks on TB, (time), thinning
!
!     INPUT :
!     -------
!       BUFR formatted observations (if format changes, adapt this program !!)
!       INPUT file :            example
!          file_in              BUFR input file
!          file_out             BUFR output file (screened observations)
!          insat                 number of satellites in input file
!          nmusat(1:insat)       satellite identifications in input file
!          nmusens(1:insat)      sensor identifications in input file
!          zthinbox(1:insat)      > 0.  : thinning box size in degrees
!                               = -1. : no thinning, keep all valid data
!                               = -9. : delete all data from this satellite
!          err_o3(1:insat)       > 0.  : set observation error for ozone to MAX(obserror,err_o3*obsval)
!                               = -1. : keep original ozone observation error
!          zerr_t(1:insat)        > 0.  : set observation error for temperature to MAX(obserror,zerr_t*obsval)
!                               = -1. : keep original temp. observation error
!          zerr_pwc(1:insat)      > 0.  : set observation error for water vapour to MAX(obserror,err_wv*obsval)
!                               = -1. : keep original water vapour observation error

!        Example:
!          /scratch/rd/std/screen/reo3_2003091300
!          /scratch/rd/std/screen/out/reo3_2003091300.out
!          4
!          002  060  205  208
!          170  175  624  624
!          1.5  1.5  -1.  -1.
!          0.05 0.05 -1.  -1.
!          -1.  -1   -1.  -1.
!          -1.  -1   -1.  -1.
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
!         CALL BUPRS0errorerror
!         CALL BUPRS1
!         CALL BUPRS2
!         CALL BUPRS3
!         CALL BUPRT
!         CALL BUUKEY
!
!     AUTHOR.
!     -------
!          C Koepken        *ECMWF*       Jan 2002       stc (geos_precreen.F90)
!          A DETHOF         *ECMWF*       Jan 2003       std
!
!     Modifications
!     --------------
!          A DETHOF    7.10.2004    Include modification of observation error
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!--------------------------------------------------------------------------------
! 0. Declarations
!--------------------------------------------------------------------------------
IMPLICIT NONE
 
! 1. BUFR related variables
!---------------------------
INTEGER(KIND=JPIM), PARAMETER :: &
 & JSUP =     9, &
 & JSEC0=     3, &
 & JSEC1=    40, &
 & JSEC2=  4096, &
 & JSEC3=     4, &
 & JSEC4=     2, &
 & JELEM= 20000, &
 & JBUFL= 64000, &
 & JWORK= 360000,&
 & JKEY=     46, &
 & JBYTE= 80000

INTEGER(KIND=JPIM), PARAMETER :: IELEM= 40000
INTEGER(KIND=JPIM), PARAMETER :: IVALS= 360000
INTEGER(KIND=JPIM), PARAMETER :: IDLENMAX=200

INTEGER(KIND=JPIM) :: IBUFF(JBUFL)
INTEGER(KIND=JPIM) :: IBUFR(JBUFL)
INTEGER(KIND=JPIM) :: ISUP(JSUP)  ,ISEC0(JSEC0),ISEC1(JSEC1)
INTEGER(KIND=JPIM) :: ISEC2(JSEC2),ISEC3(JSEC3),ISEC4(JSEC4)
REAL(KIND=JPRD) :: ZVALUES(IVALS),ZXVALUES(IVALS)
  
INTEGER(KIND=JPIM) :: ITDLST(JELEM),ITDEXP(JELEM)
INTEGER(KIND=JPIM) :: IDATA(IDLENMAX)

INTEGER(KIND=JPIM) :: IE, IRET, IERR, IBUFL, IEL, ITDLEN, ITDEXL, IWLEN, &
 &   I , IK, II, IDLEN, j  

INTEGER(KIND=JPIM) ::je,kbox,klen

CHARACTER(LEN=64) :: CLNAMES(IELEM)
CHARACTER(LEN=24) :: CLUNITS(IELEM)
CHARACTER(LEN=80) :: CLVALS(IVALS)
! 2. Variables and arrays for thinning/QC
!----------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: idatsat=500000,imaxsat=31,idat=idatsat*imaxsat*24 
INTEGER(KIND=JPIM) :: &
 & insat=imaxsat     ,&                  ! default : 26 satellites to treat
 & inumsat(1:imaxsat)=&
 & (/2,55,56,60,60,60,120,200,201,202,203,204,205,206,207,208,209,321,767,781,782,783,784,785,785,004,004,223,003,224,57/),&
 ! index for satellites to treat
 & inumsens(1:imaxsat)=&
 & (/170,207,207,161,172,175,431,624,624,624,624,624,624,624,624,624,624,431,431,386,431,389,389,387,394,221,220,624,220,947,207/)
                                  ! index for satellites to treat

CHARACTER(LEN=80)  :: clbufr_input,clbufr_output    ! input/output files

REAL(KIND=JPRD)     ::  &
 & zthinbox(imaxsat)=&
 & (/0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8,0.8/)     
                                  ! size of thinning box
REAL(KIND=JPRD)     ::  &
 & ZERR_O3(imaxsat)=&
 & (/-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1./),&
 & zerr_t(imaxsat)=&
 & (/-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1./),&
 & zerr_pwc(imaxsat)=&
 & (/-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1.,-1./)     

INTEGER(KIND=JPIM) :: &
 & IUNIT=10        ,& ! input unit
 & IUNIT_OUT=20    ,& ! output unit
 & ISAT            ,& ! sat id
 & ISENSOR         ,& ! sensor id
 & IYEAR,IMON,IDAY ,& ! date of observation
 & IHOUR,IMIN,ISEC ,& ! time of observation
 & itime           ,& ! time of observation at closest hour (0...23)
 & ICT,idatok(0:23),& ! counter of all reports, reports kept for one satellite per hour
 & indata          ,& ! temporally used for nujmer of dataper sat and hour
 & IN,IGOOD        ,& ! total/accepted number of messages
 & IPASS           ,& ! number of data that pass, ok-flag
 & imaxbox         ,& ! maximal number of boxes
 & indboxmax       ,& ! maximal number of boxes 
 & ind,ialloc,ibox ,& !
 & IVARS,IDLRF  
    
REAL(KIND=JPRD)     :: &
 & XMISS=1.0E+38   ,& !
 & ZLAT            ,& !
 & ZLON            ,& !
 & ztime              ! obs time as decimal (including min, secs)

INTEGER(KIND=JPIM), ALLOCATABLE :: &
 & indinp(:,:,:)     ,& ! index of input (per data,hour,satellite)
 & indbox(:,:,:)     ,& ! index for sorting box (per data,hour,satellite)
 & imark(:,:,:)      ,& ! dummy array with 1s to count observations
 & indatsat(:,:)     ,& ! number of obs per satellite, hour
 & imark1(:,:)          ! dummy array with 1s to count observations  for OMI TCO

REAL(KIND=JPRD), ALLOCATABLE    :: & ! arrays for keeping selected info of each data point
 & zolat(:,:,:)       ,& ! lat of all obs
 & zolon(:,:,:)       ,& ! lon of all obs
 & ZO3(:),ZTEMP(:),ZPWC(:) !   

LOGICAL,ALLOCATABLE ::   &
 & llboxfull(:,:)     ,&! flag for each possible box and hour
 & llkeep(:)          ,&! flag for selection of input bufrs
 & llsel(:,:,:)         ! flag for selection of obs sorted by sat and hour

LOGICAL :: lout_asc=.false. , &!switch for ascii output of input/selected data
 & l_found_o3=.false.  

!--------------------------------------------------------------------------------
! 1. Read namelist parameters , initialize
!--------------------------------------------------------------------------------

PRINT *,'REO3_PRESCREEN: Starting pre-screening of REO3 data'
PRINT *,'Data size limits imaxsat/idatsat/idat: ',imaxsat,idatsat,idat

READ(5,'(a)') clbufr_input
READ(5,'(a)') clbufr_output
READ(5,*) insat
IF (insat > imaxsat) THEN
  WRITE(0,*)'Too many satellites, increase imaxsat in REO3__PRESCREEN.F90'
  WRITE(0,*)'Recompilation will be necessary!'
  CALL ABOR1('REO3__PRESCREEN: too many satellites')
ENDIF
READ(5,*) inumsat(1:insat)
READ(5,*) inumsens(1:insat)
READ(5,*) zthinbox(1:insat)
READ(5,*) ZERR_O3(1:insat)
READ(5,*) zerr_t(1:insat)
READ(5,*) zerr_pwc(1:insat)

PRINT*, 'REO3-screening input        : ',TRIM(clbufr_input)
PRINT*, 'REO3-screening output       : ',TRIM(clbufr_output)
PRINT*, 'REO3-screening satellites   : ',inumsat(1:insat)
PRINT*, 'REO3-screening sensors      : ',inumsens(1:insat)
PRINT*, 'REO3-screening boxsize (deg): ',zthinbox(1:insat)
PRINT*, 'REO3-screening modify ZO3 obs. error: ',ZERR_O3(1:insat)
PRINT*, 'REO3-screening modify T obs. error: ',zerr_t(1:insat)
PRINT*, 'REO3-screening modify ZPWC obs. error: ',zerr_pwc(1:insat)

!--------------------------------------------------------------------------------
! 1a. Allocate data arrays
!--------------------------------------------------------------------------------

ierr=0
ALLOCATE ( indatsat(0:23,insat)        , STAT=ialloc )  ; ierr=ierr + ialloc
indatsat=0
ALLOCATE ( indinp(idatsat,0:23,insat) , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( indbox(idatsat,0:23,insat) , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( imark(idatsat,0:23,insat)  , STAT=ialloc )  ; ierr=ierr + ialloc

imark=1
ALLOCATE ( zolat(idatsat,0:23,insat)   , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( zolon(idatsat,0:23,insat)   , STAT=ialloc )  ; ierr=ierr + ialloc

ALLOCATE ( llkeep(idat)               , STAT=ialloc )  ; ierr=ierr + ialloc
llkeep = .true.
ALLOCATE ( llsel(idatsat,0:23,insat)  , STAT=ialloc )  ; ierr=ierr + ialloc
llsel = .true.

IF (ierr /= 0) THEN
  CALL ABOR1('REO3__PRESCREEN: Error allocating fields ')
ENDIF

!--------------------------------------------------------------------------------
! 2. Open input file
!--------------------------------------------------------------------------------
IRET=0 
CALL PBOPEN(IUNIT,clbufr_input,'r',IRET)

IF(IRET == -1) CALL ABOR1('open failed')
IF(IRET == -2) CALL ABOR1('Invalid file name')
IF(IRET == -3) CALL ABOR1('Invalid open mode specified')
If(IRET /= 0) CALL ABOR1('REO3__PRESCREEN: PBOPEN failure')

IF (lout_asc) THEN
   OPEN (30,FILE='/scratch/rd/std/screen/out/bufrin.asc')
   OPEN (31,FILE='/scratch/rd/std/screen/out/bufrout.asc')
   WRITE(30,'(a)')'DAY      TIME SEC IDN  LAT    LON'
   WRITE(31,'(a)')'DAY      TIME SEC IDN  LAT    LON'
ENDIF

!--------------------------------------------------------------------------------
! 3. Read loop
!--------------------------------------------------------------------------------
IRET=0
IN=0        ! counter of messages
ICT=0      ! counter of all report subsets (messages*subsets)
read_loop : DO WHILE (IRET == 0)
  IERR=0
  IBUFL=0
  IRET=0
  CALL PBBUFR(IUNIT,IBUFF,JBYTE,IBUFL,IRET) 

  IF(IRET == -1) CYCLE read_loop

  IN=IN+1                ! count number of messages read
!
! EXPAND BUFR MESSAGE.
!---------------------
  CALL BUS012(IBUFL,IBUFF,ISUP,ISEC0,ISEC1,ISEC2,IERR)

  IF(IERR /= 0) THEN
     PRINT*,'Error in BUS012: ',IERR
     PRINT*,' BUFR MESSAGE NUMBER ',IN,' CORRUPTED.'
     IERR=0
     CYCLE read_loop
  ENDIF
!
  IF(ISUP(6) > 1) THEN
     IEL=JWORK/ISUP(6)
     CALL BUFREX(IBUFL,IBUFF,ISUP,ISEC0 ,ISEC1,ISEC2 ,ISEC3 ,ISEC4,&
       &     IEL,CLNAMES,CLUNITS,IVALS,ZVALUES,CLVALS,IERR)
     IF(IERR.NE.0) CALL EXIT(2)
  ELSE 
     IEL=IELEM
     CALL BUFREX(IBUFL,IBUFF,ISUP,ISEC0 ,ISEC1,ISEC2 ,ISEC3 ,ISEC4,&
       &     IEL,CLNAMES,CLUNITS,IVALS,ZVALUES,CLVALS,IERR)
     IF(IERR.NE.0) CALL EXIT(2)
  ENDIF

  CALL BUSEL(ITDLEN,ITDLST,ITDEXL,ITDEXP,IERR)
  IF(IERR /= 0) CALL ABOR1('REO3__PRESCREEN: Error in BUSEL')

!   print*,'input pack contains:',ISUP(6),' subs: len=',IEL

!
! LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
!------------------------------------------
  subsets : DO IK=1,ISUP(6)
    ict=ict+1

    IF(ISEC1(7) == 208 .OR. ISEC1(7) == 209 .OR. ISEC1(7) == 215 .OR. ISEC1(7) == 228 .OR. ISEC1(7) == 229) THEN
      ISAT=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+2)) )
      ISAT= max(   0_JPIM,ISAT)
      ISENSOR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+3)) )
      ISENSOR= max(   0_JPIM,ISENSOR)
      IYEAR=NINT( min(2100.0_JPRD,ZVALUES((IK-1)*IEL+6)) )
      IYEAR= max(-1_JPIM,IYEAR) 
      IMON=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+7)) )
      IMON= max(-1_JPIM,IMON)
      IDAY=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+8)) )
      IDAY= max(-1_JPIM,IDAY)
      IHOUR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+9)) )
      IHOUR= max(-1_JPIM,IHOUR)
      IMIN=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+10)) )
      IMIN= max(-1_JPIM,IMIN)
      ISEC=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+11)) )
      ISEC= max(-1_JPIM,ISEC)
      ZLAT=BUFR_ROUND(ZVALUES((IK-1)*IEL+12))
      ZLON=BUFR_ROUND(ZVALUES((IK-1)*IEL+13))
    ELSE
      ISAT=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+1)) )
      ISAT= max(   0_JPIM,ISAT)
      ISENSOR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+2)) )
      ISENSOR= max(   0_JPIM,ISENSOR)
      IYEAR=NINT( min(2100.0_JPRD,ZVALUES((IK-1)*IEL+5)) )
      IYEAR= max(-1_JPIM,IYEAR) 
      IMON=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+6)) )
      IMON= max(-1_JPIM,IMON)
      IDAY=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+7)) )
      IDAY= max(-1_JPIM,IDAY)
      IHOUR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+8)) )
      IHOUR= max(-1_JPIM,IHOUR)
      IMIN=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+9)) )
      IMIN= max(-1_JPIM,IMIN)
      ISEC=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+10)) )
      ISEC= max(-1_JPIM,ISEC)
      ZLAT=BUFR_ROUND(ZVALUES((IK-1)*IEL+11))
      ZLON=BUFR_ROUND(ZVALUES((IK-1)*IEL+12))
    ENDIF

    ind=0
    DO i=1,insat
       IF (isat == inumsat(i) .AND. isensor == inumsens(i)) ind=i
    ENDDO

    IF (ind == 0) THEN
       PRINT *,'Unknown satellite or sensor number in data file !',isat,isensor
       PRINT *,'Please specify it in input variables inumsat and inumsens and rerun'
       PRINT *,'    [increase imaxsat in program if total number of satellites to treat > imaxsat,  '
       PRINT *,'     specify it as default in REO3__PRESCREEN (inumsat, inumsens, zthinbox)] '
       PRINT *,'If sensor gives ZO3, T and water vapour also add it to the sensor list with IVARS=3 in read_loop2'
       CALL ABOR1('ERROR REO3__PRESCREEN: Unknown satellite/sensor ID')
    ENDIF

    IF (lout_asc) WRITE(30,1000) IYEAR,IMON,IDAY,IHOUR,ISEC,ISAT, &
     &           ZLAT,ZLON
    1000   FORMAT(i4.4,2i2.2,1x,i4,1x,i2,1x,i3,f8.2,f8.2)

!--------------------------------------------------------------------------------
! 3.a Basic checks :  - valid time
!                     - valid lat lon
!--------------------------------------------------------------------------------
    llkeep(ict)=.true.

! Warning: no accurate check for days per month and leap years..., introduce
!          if needed
    IF(IYEAR < 1960 .or. IMON > 12 .or. IDAY > 31) THEN
       PRINT *,'Exclude for sat/sensor ',inumsat(ind),inumsens(ind),' data at year/mon/day/hour/min/sec: ',&
         &      IYEAR,IMON,IDAY,IHOUR,IMIN,ISEC
       llkeep(ict)=.false.
    ENDIF
    IF(IHOUR >= 24 .or. IMIN >= 60 .or. ISEC >= 60) THEN
       PRINT *,'Exclude for sat/sensor ',inumsat(ind),inumsens(ind),' data at year/mon/day/hour/min/sec: ',&
         &      IYEAR,IMON,IDAY,IHOUR,IMIN,ISEC
       llkeep(ict)=.false.
    ENDIF
    IF(ZLAT > 90. .OR. ZLAT < -90. .OR.&
      &  ZLON > 180. .OR. ZLON <-180.) THEN
         PRINT *,'Exclude for isat ',inumsat(ind),inumsens(ind),' the point lat/lon: ',ZLAT,ZLON
         llkeep(ict)=.false.
    ENDIF

!     keep info needed for thinning in arrays per satellite, hour
    ztime = IHOUR + REAL(IMIN)/60. + REAL(ISEC)/3600.
    itime = NINT (ztime)
    IF (itime == 24) itime = 0
    IF (itime < 0 .or. itime > 23) THEN
!        assign a time also to data with silly times just
!        to allow passing through sorting, but datum will be
!        excluded during selection as it has been flagged already with llkeep(ict)=.false.
       itime=0
    ENDIF

    indatsat(itime,ind)=indatsat(itime,ind) + 1

    IF (indatsat(itime,ind) > idatsat) THEN
          WRITE(0,*) 'Too many data points for sat/sensor ',inumsat(ind),inumsens(ind)
          WRITE(0,*) indatsat(itime,ind), ' data found at time ',itime
          WRITE(0,'(A40)') 'Check that data has not been duplicated!'
          WRITE(0,'(A46)') 'Increase idatsat in REO3__PRESCREEN and rerun !'
          WRITE(0,*)'Recompilation will be necessary!'
          CALL ABOR1('REO3__PRESCREEN: Too many data points')
    ENDIF

    indinp(indatsat(itime,ind),itime,ind) = ict
    zolat  (indatsat(itime,ind),itime,ind)   = ZLAT
    zolon  (indatsat(itime,ind),itime,ind)   = ZLON
    llsel  (indatsat(itime,ind),itime,ind)   = llkeep(ict)

  ENDDO subsets
ENDDO read_loop

CALL PBCLOSE(IUNIT,IRET)

PRINT *
PRINT *,'Total number of input messages/data( = all subsets) :',IN,ICT

!--------------------------------------------------------------------------------
! 4. Sorting into boxes (per satellite and hour)
!--------------------------------------------------------------------------------

indbox = 0
DO isat=1,insat
    IF (zthinbox(isat) > 0.) THEN
      DO itime=0,23
       indata=indatsat(itime,isat)
       IF (indata > 0) THEN
          CALL GEOBOX(indata,zolat(1:indata,itime,isat), &
            &                    zolon(1:indata,itime,isat), &
            &                    zthinbox(isat)             , &
            &                    indbox(1:indata,itime,isat))
          PRINT *,'Sorting into boxes for sat/sensor/hour/indata : ',inumsat(isat),inumsens(isat),itime,indata
!                   ,& '     min/max box index=', &
!                    MINVAL(indbox(1:indata,itime,isat)), &
!                    MAXVAL(indbox(1:indata,itime,isat))
!         ELSE
!           PRINT *,'NO data            for sat/sensor/hour/indata : ',inumsat(isat),inumsens(isat),itime,indata
         ENDIF
      ENDDO
     ELSE
       PRINT *,'NO sorting requested for sat/sensor/indata : ',inumsat(isat),inumsens(isat),SUM(indatsat(:,isat))
     ENDIF

   PRINT *
ENDDO

!--------------------------------------------------------------------------------
! 5. Do the thinning/keep all/delete all  if zthinbox > 0. / =-1. / else (=-9.)
!
! Thinning is done 'randomely', i.e. first observation is kept
! implement in future :
!    - make data selection not random, but dependen on QI information,
!           e.g. percentage of clear data or quality indicators(if available)
!--------------------------------------------------------------------------------

imaxbox=MAX(1,MAXVAL(indbox(:,:,:)))

ialloc = 0
ALLOCATE ( llboxfull(imaxbox,0:23) , STAT=ialloc ) 
IF (ialloc /= 0) THEN
   CALL ABOR1('REO3__PRESCREEN: Error allocating field')
ENDIF

DO isat=1,insat
  llboxfull=.false.
   IF (zthinbox(isat) > 0.) THEN

      PRINT *,'Thinning result for sat/sensor  :',inumsat(isat),inumsens(isat),'  thinning box size :',zthinbox(isat)
      DO itime=0,23
         idatok(itime)=0
         DO i=1,indatsat(itime,isat)
             ibox=indbox(i,itime,isat)
!            select data point if valid data and box not full yet
             IF (llsel(i,itime,isat) .and. .not.llboxfull(ibox,itime)) THEN
                 idatok(itime)=idatok(itime)+1
                 llboxfull(ibox,itime) = .true.
                 llsel(i,itime,isat)= .true.
             ELSE
                 llsel(i,itime,isat)= .false.
             ENDIF
         ENDDO
         IF (indatsat(itime,isat) > 0) &
            & PRINT *,'  hour/data in/selected data :',&
            & itime,indatsat(itime,isat),idatok(itime)  
      ENDDO

      PRINT *,'       total                 :   ',SUM(indatsat(:,isat)),SUM(idatok(:))
   ELSEIF (zthinbox(isat) == -1.) THEN
      PRINT *,'No thinning for sat/sensor ',inumsat(isat),inumsens(isat),': All reasonable data are kept ! : '
     DO itime=0,23
        indata=SUM( imark(1:indatsat(itime,isat),itime,isat) ,&
          &        mask=LLSEL(1:indatsat(itime,isat),itime,isat) )  
        IF (indata > 0) PRINT *,'  hour/data in/valid data    :',&
          &                        itime,indatsat(itime,isat),indata  
     ENDDO
  ELSE
     PRINT *,'WARNING: NO DATA of satellite ',inumsat(isat),inumsens(isat),' are kept ! (thinning index=-9)'
     PRINT *,'         number of excluded data :',SUM(INDATSAT(:,isat))
     llsel(:,:,isat) = .false.
  ENDIF

ENDDO
PRINT*

DEALLOCATE(llboxfull)

! remap selection onto order of all input bufr observations
!----------------------------------------------------------
DO isat=1,insat
  DO itime=0,23
    DO i=1,indatsat(itime,isat)
      llkeep(indinp(i,itime,isat)) = llkeep(indinp(i,itime,isat)) .and. llsel(i,itime,isat)
    ENDDO
  ENDDO
ENDDO

!--------------------------------------------------------------------------------
! 6. Second read loop : 
!    - open files
!    - read messages
!    - modify obseration errors if required
!    - write back the messages selected to be kept into output file
!--------------------------------------------------------------------------------
! Open file
!----------
IRET=0 
CALL PBOPEN(IUNIT,clbufr_input,'r',IRET)
CALL PBOPEN(IUNIT_OUT,clbufr_output,'w',IRET)

IF(IRET == -1) CALL ABOR1('open failed')
IF(IRET == -2) CALL ABOR1('Invalid file name')
IF(IRET == -3) CALL ABOR1('Invalid open mode specified')
IF(IRET /= 0) CALL ABOR1('REO3__PRESCREEN: Error in PBOPEN')

DO i=1,insat
  IF(ZERR_O3(i) > 0.) &
   & PRINT*,'Modifying ZO3 observation errors for satellite, sensor ',inumsat(i), inumsens(i)  
  IF(zerr_t(i) > 0.) &
   & PRINT*,'Modifying T observation errors for satellite, sensor ',inumsat(i), inumsens(i)  
  IF(zerr_pwc(i) > 0.) &
   & PRINT*,'Modifying ZPWC observation errors for satellite, sensor ',inumsat(i), inumsens(i)  
ENDDO

! Read message and split into subsets
!-------------------------------------
IRET=0
IN=0        ! counter of messages
ICT=0      ! counter of all report subsets (messages*subsets)
IGOOD=0    ! counter of all good subsets
read_loop2 : DO WHILE (IRET == 0)
  IERR=0
  IBUFL=0
  IRET=0
  CALL PBBUFR(IUNIT,IBUFF,JBYTE,IBUFL,IRET) 
  IF(IRET == -1) CYCLE read_loop2

  IN=IN+1                ! count number of messages read
! expland message
!---------------------
  CALL BUS012(IBUFL,IBUFF,ISUP,ISEC0,ISEC1,ISEC2,IERR)

  IF(IERR /= 0) THEN
     PRINT*,'Error in BUS012: ',IERR
     PRINT*,' BUFR MESSAGE NUMBER ',IN,' CORRUPTED.'
     IERR=0
     CYCLE read_loop2
  ENDIF

  IF(ISUP(6) > 1) THEN
     IEL=JWORK/ISUP(6)
     CALL BUFREX(IBUFL,IBUFF,ISUP,ISEC0 ,ISEC1,ISEC2 ,ISEC3 ,ISEC4,&
      &       IEL,CLNAMES,CLUNITS,IVALS,ZVALUES,CLVALS,IERR)  
  ELSE 
     IEL=IELEM
     CALL BUFREX(IBUFL,IBUFF,ISUP,ISEC0 ,ISEC1,ISEC2 ,ISEC3 ,ISEC4,&
      &       IEL,CLNAMES,CLUNITS,IVALS,ZVALUES,CLVALS,IERR)  
  ENDIF

  CALL BUSEL(ITDLEN,ITDLST,ITDEXL,ITDEXP,IERR)
  IF(IERR /= 0) CALL ABOR1('REO3__PRESCREEN: Error in BUSEL')

!   print*,'INPUT pack contains:',ISUP(6),' subs: len=',KEL

!     GET REPLICATION FACTORS
!-----------------------------
  II=0
  DO IK=1,ISUP(5)
    IF(ITDEXP(IK) == 31001.OR.ITDEXP(IK) == 31002.OR. ITDEXP(IK) == 31000) THEN
       II=II+1
       IDATA(II)=NINT(ZVALUES(IK))
    ENDIF
  ENDDO

  IDLEN=2
  IF(II /= 0) IDLEN=II

! LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
!------------------------------------------
  IPASS=0
  subsets2 : DO IK=1,ISUP(6)

    IF(ISEC1(7) == 208 .OR. ISEC1(7) == 209 .OR. ISEC1(7) == 215 .OR. ISEC1(7) == 228 .OR. ISEC1(7) == 229) THEN
      ISAT=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+2)) )
      ISAT= max(   0_JPIM,ISAT)
      ISENSOR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+3)) )
      ISENSOR= max(   0_JPIM,ISENSOR)
    ELSE
      ISAT=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+1)) )
      ISAT= max(   0_JPIM,ISAT)
      ISENSOR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+2)) )
      ISENSOR= max(   0_JPIM,ISENSOR)
    ENDIF

    ind=0
    DO i=1,insat
      IF (isat == inumsat(i) .AND. isensor == inumsens(i)) ind=i
    ENDDO

    ict=ict+1
    IF(llkeep(ICT))THEN
      IPASS=IPASS+1       ! good messages per message block
      IGOOD=IGOOD+1       ! total number of good messages

! Modify observation error if required
!--------------------------------------
      IF(ZERR_O3(ind) > 0. .OR. zerr_t(ind) > 0. .OR.zerr_pwc(ind) > 0.) THEN

! Set number of variables. 
! MIPAS (162), GOMOS (172), MLS (386) have o3, T and water vapour
!----------------------------------------------------------------
        IF(isensor == 161 .OR. isensor == 172 .OR. isensor == 386 ) THEN
          IVARS = 3
        ELSE
          IVARS = 1
        ENDIF

        je=1
        l_found_o3=.false.
        oe_loop: DO WHILE (je <= ITDEXL)
! Find ozone (T, pwc) entry
!--------------------------------
          IF(.not.l_found_o3) THEN
            IF(ALLOCATED(ZO3)) DEALLOCATE(ZO3)
            IF(ALLOCATED(ZTEMP)) DEALLOCATE(ZTEMP)
            IF(ALLOCATED(ZPWC)) DEALLOCATE(ZPWC)
! Search for delayed replication factor
            IF (ITDEXP(je) /= 031001) THEN  ! 031001 = delayed replication factor
              je = je +1
              CYCLE oe_loop
            ENDIF
            IDLRF=ZVALUES((IK-1)*IEL+je)

! Allocate arrays to hold variables o3, T, pwc
            ierr=0
            ialloc=0
            IF(IVARS == 1) THEN 
              ALLOCATE ( ZO3(IDLRF)  , STAT=ialloc )  ; ierr=ierr + ialloc
            ENDIF
            IF(IVARS == 3) THEN 
              ALLOCATE ( ZO3(IDLRF)  , STAT=ialloc )  ; ierr=ierr + ialloc
              ALLOCATE ( ZTEMP(IDLRF)  , STAT=ialloc )  ; ierr=ierr + ialloc
              ALLOCATE ( ZPWC(IDLRF)  , STAT=ialloc )  ; ierr=ierr + ialloc
            ENDIF
            IF (ierr /= 0) THEN
              CALL ABOR1('REO3__PRESCREEN: Error allocating fields to modify obs. errors')
            ENDIF
 
            je = je + 1
            ii=1
            read_one_level: DO WHILE (ii <= IDLRF)
! search for ozone, temp, pwc entry
              IF(IVARS == 1) THEN
                DO WHILE (ITDEXP(je) /= 15020)
                  je=je+1
                  CYCLE read_one_level
                ENDDO
                ZO3(ii)=ZVALUES((IK-1)*IEL+je)
                ii=ii+1
                je = je + 1
              ELSEIF(IVARS == 3) THEN
                DO WHILE (ITDEXP(je) /= 15020)
                  je=je+1
                  CYCLE read_one_level
                ENDDO
                ZO3(ii)=ZVALUES((IK-1)*IEL+je)
                je = je + 2     !skip next entry = height 
                ZTEMP(ii)=ZVALUES((IK-1)*IEL+je)
                je = je + 1
                ZPWC(ii)=ZVALUES((IK-1)*IEL+je)
                je = je + 1
                ii=ii+1
              ENDIF
              IF(ii == IDLRF+1) l_found_o3=.true.
            ENDDO read_one_level
          ENDIF
! Find and modify observation errors
!-----------------------------------
          IF(l_found_o3) THEN
!           IF (ITDEXP(je) /= 224255) THEN  ! 224255 = first order statistics
            IF (ITDEXP(je) /= 015020) THEN  ! 224255 = first order statistics
              je = je +1
              CYCLE oe_loop
            ENDIF
            DO ii=1,IDLRF
              IF(ZVALUES((IK-1)*IEL+je)>=XMISS) ZVALUES((IK-1)*IEL+je)=0.              
              IF(ZERR_O3(ind) > 0. .AND. ZO3(ii) < XMISS) &
               & ZVALUES((IK-1)*IEL+je)=MAX(ZVALUES((IK-1)*IEL+je),ZERR_O3(ind)*ZO3(ii))
               je=je+1
              IF(IVARS == 3) THEN
                IF(ZVALUES((IK-1)*IEL+je)==XMISS) ZVALUES((IK-1)*IEL+je)=0.
                IF(zerr_t(ind) > 0. .AND. ZTEMP(ii) < XMISS) &
                 & ZVALUES((IK-1)*IEL+je)=MAX(ZVALUES((IK-1)*IEL+je),zerr_t(ind)*ZTEMP(ii)) 
                je=je+1 
                IF(ZVALUES((IK-1)*IEL+je)==XMISS) ZVALUES((IK-1)*IEL+je)=0.
                IF(zerr_pwc(ind) > 0. .AND. ZPWC(ii) < XMISS) &
                 & ZVALUES((IK-1)*IEL+je)=MAX(ZVALUES((IK-1)*IEL+je),zerr_pwc(ind)*ZPWC(ii))

!              IF(ZERR_O3(ind) > 0. .AND. ZVALUES((IK-1)*IEL+je) < XMISS .AND. ZO3(ii) < XMISS) &
!               & ZVALUES((IK-1)*IEL+je)=MAX(ZVALUES((IK-1)*IEL+je),ZERR_O3(ind)*ZO3(ii))  
!              je=je+1
!              IF(IVARS == 3) THEN
!                IF(zerr_t(ind) > 0. .AND. ZVALUES((IK-1)*IEL+je) < XMISS .AND. ZTEMP(ii) < XMISS) &
!                 & ZVALUES((IK-1)*IEL+je)=MAX(ZVALUES((IK-1)*IEL+je),zerr_t(ind)*ZTEMP(ii))  
!                je=je+1 
!                IF(zerr_pwc(ind) > 0. .AND. ZVALUES((IK-1)*IEL+je) < XMISS  .AND. ZPWC(ii) < XMISS) &
!                 & ZVALUES((IK-1)*IEL+je)=MAX(ZVALUES((IK-1)*IEL+je),zerr_pwc(ind)*ZPWC(ii))  
                je=je+1
              ENDIF
            ENDDO
            l_found_o3=.false.
          ENDIF
          DEALLOCATE(ZO3)
          IF (IVARS == 3) DEALLOCATE(ZTEMP)
          IF (IVARS == 3) DEALLOCATE(ZPWC)
          EXIT oe_loop
        ENDDO oe_loop
      ENDIF

! keep selected messages
!-----------------------
      DO IE=1,IEL
        ZXVALUES((IPASS-1)*IEL+IE)=ZVALUES((IK-1)*IEL+IE)
      ENDDO
         
      IF (lout_asc) THEN

        isat=NINT(ZVALUES((IK-1)*IEL+1))
!          ind=0
!          DO i=1,nsat
!            IF (isat == numsat(i) .AND. isensor == inumsens(i)) ind=i
!          ENDDO
        WRITE(31,1000) IYEAR,IMON,IDAY,IHOUR,ISEC, &
         & isat                          , &
         & ZVALUES((IK-1)*IEL+11)         , &
         & ZVALUES((IK-1)*IEL+12)     
                       
      ENDIF
    ENDIF

  ENDDO subsets2

! write selected messages to BUFR file
!--------------------------------------
  ISEC3(3)=IPASS
  IBUFL=JBUFL
  IWLEN=4

!   print*,'OUTPUT pack contains:',IPASS,' subsets ; len=',IEL,' SENSOR = ',isensor
!   print*,' total input count  ',ict
!   print*,' total output count ',IGOOD

  IF(IPASS > 0) THEN
    CALL BUFREN( ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
      &        ITDLEN,ITDLST,IDLEN,IDATA,IEL,&
      &        IVALS,ZXVALUES,CLVALS,IBUFL,IBUFR,IERR)   
    IF(IERR.GT.0) CALL EXIT(2)

    CALL PBWRITE(IUNIT_OUT,IBUFR,IBUFL*IWLEN,IERR)
  ENDIF

ENDDO read_loop2
!-----------------------------------------------------------------
CALL PBCLOSE(IUNIT,IRET)
CALL PBCLOSE(IUNIT_OUT,IRET)
 
PRINT*
PRINT*,' Total number of input data points  ',ict ,' IRET=',IRET
PRINT*,' Total number of output data points ',IGOOD
PRINT*,' End of pre screening REO3 data'

!-----------------------------------------------------------------
END PROGRAM REO3_SCREEN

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
USE PARKIND1  ,ONLY : JPIM     ,JPRD

IMPLICIT NONE

!     DUMMY INTEGER_M SCALARS
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN
INTEGER(KIND=JPIM), INTENT(OUT) :: KBOX(KLEN)

!     DUMMY REAL_B SCALARS
REAL(KIND=JPRD), INTENT(IN) :: PBSIZE
REAL(KIND=JPRD), INTENT(IN) :: PLAT(KLEN),PLON(KLEN)

!     LOCAL SCALARS
REAL(KIND=JPRD), SAVE :: ZPI,ZRADIANS,ZDEGREES
INTEGER(KIND=JPIM) :: ISCALE, IXC, IYC, J
REAL(KIND=JPRD) :: ZLAT, ZLON

!---------------------------------------------------------------------
!    0. Constants
!-----------------

ZPI=2.0_JPRD*ASIN(1.0_JPRD)
ZRADIANS=ZPI/180.
ZDEGREES=180./ZPI

!    1.       THINNING BOX INDEX
!----------------------------------

ISCALE=3000
  !IF(PBSIZE < 360./ISCALE) CALL ABOR1('THIBOX: PBSIZE OR ISCALE TOO SMALL')
IF(PBSIZE < 360./ISCALE) THEN
  CALL ABOR1('GEOBOX: PBSIZE or ISCALE too small')
ENDIF

DO J=1,KLEN

  ZLAT = PLAT(J)
  ZLON = PLON(J)
  IF(ZLON > 180.) ZLON = ZLON - 360.

! formula below means approximatively :
! lat = [-90.,90.] , lon=[-180.,180.]
! IY  = INT(ZLAT/PBSIZE)
! IX  = INT(ZLON*COS(ZLAT*ZRADIANS)/PBSIZE)
! KBOX = (IY+ISCALE/2)*ISCALE + (IX+ISCALE/2)

  IYC  = NINT(ZLAT/PBSIZE)
  IXC  = MAX(NINT(360.*COS(IYC*PBSIZE*ZRADIANS)/PBSIZE),1)
  KBOX(J) = (IYC+ISCALE/2)*ISCALE + NINT(ZLON*IXC/360.) + ISCALE/2

!   PRINT *,'geobox:',ZLAT,ZLON,IYC,IXC,KBOX(J)

ENDDO

!---------------------------------------------------------------------
END SUBROUTINE GEOBOX
