
PROGRAM GEOS_SCREEN
!-------------------------------------------------------------------------------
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
!       And then for each satellite:
!          isat                 satellites identifications in input file
!          thinbox              > 0.  : thinning box size in degrees
!                               = -1. : no thinning, keep all valid data
!                               = -9. : delete all data from this satellite
!          maxdata              Maximum number of data before all data excluded
!          rankindex            Index of value to be used to chose data from
!                               area. 0 => first chosen, >0 => greatest chosen
!                               <0 => smallest chosen.
!          numchk               Number of values checked for QC
!       For each check:
!          Index                Location of check in VALUES
!          Upper_Limit          Maximum value
!          Lower_Limit          Minimum value
!
!        Example:
!          /scratch/rd/stc/cimss/gicsbt.2002002.
!          /scratch/rd/stc/cimss/gicsbt.2002002.filt
!          4
!          252
!          1.5
!          45000
!          0
!          1
!          74
!          400
!          250
!          254
!          1.5
!          45000
!          0
!          1
!          74
!          400
!          250
!          52
!          -1.
!          25000
!          0
!          1
!          74
!          400
!          250
!          54
!          -1.
!          25000
!          0
!          1
!          74
!          400
!          250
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
!
!     HISTORY
!     -------
!         M Szyndel  *ECMWF*     October 2003   Rewrite, alter inputs
!
!-------------------------------------------------------------------------------
! 0. Declarations
!-------------------------------------------------------------------------------
IMPLICIT NONE

TYPE SatQC
  INTEGER(KIND=JPIM) :: Index              ! Index of data for QC
  REAL(KIND=JPRD)    :: Lower_Limit        ! Lower limit on quantity
  REAL(KIND=JPRD)    :: Upper_Limit        ! Upper limit on quantity
END TYPE SatQC

TYPE Sat_Process
  INTEGER(KIND=JPIM) :: numsat               ! index for satellites to treat
  INTEGER(KIND=JPIM) :: maxdata              ! maximum number of data per satellite
  INTEGER(KIND=JPIM) :: rankindex            ! VALUE used to chose which record when
                                    ! thinned
  INTEGER(KIND=JPIM) :: numchk               ! Number of QCs on satellite
  REAL(KIND=JPRD)    :: thinbox              ! size of thinning box
  TYPE (SatQC), POINTER :: QC(:)    ! Quality control
END TYPE Sat_Process
 
TYPE BufrOrder_Type
  INTEGER(KIND=JPIM) :: Index
  INTEGER(KIND=JPIM) :: ISat
  INTEGER(KIND=JPIM) :: ITime
  LOGICAL :: LKeep
  TYPE(BufrOrder_Type), POINTER :: Next
END TYPE BufrOrder_Type

! 1. BUFR related variables
!---------------------------
INTEGER(KIND=JPIM), PARAMETER :: JSUP =     9,  &
                        JSEC0=     3,  &
                        JSEC1=    40,  &
                        JSEC2=  4096,  &
                        JSEC3=     4,  &
                        JSEC4=     2,  &
                        JELEM=160000,  &
                        JSUBS=   400,  &
                        JCVAL=   150,  &
                        JBUFL=  64000, &
                        JBPW =    32,  &
                        JTAB =  3000,  &
                        JCTAB=   120,  &
                        JCTST=  1800,  &
                        JCTEXT= 1200,  &
                        JWORK=4096000, &
                        JKEY=     46,  &
                        JBYTE= 80000
 
INTEGER(KIND=JPIM), PARAMETER :: KELEM= 4000
INTEGER(KIND=JPIM), PARAMETER :: KVALS= 360000
INTEGER(KIND=JPIM), PARAMETER :: KDLEN=     2

INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
INTEGER(KIND=JPIM) :: KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
INTEGER(KIND=JPIM) :: KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)
INTEGER(KIND=JPIM) :: KEY  (JKEY),KREQ(2)
 
REAL(KIND=JPRD) :: VALUES(KVALS),XVALUES(KVALS),VALUE(KVALS),VALS(KVALS),RQV(KELEM)
      
INTEGER(KIND=JPIM) :: KTDLST(KELEM),KTDEXP(KELEM),KRQ(KELEM)
INTEGER(KIND=JPIM) :: KDATA(KDLEN),KBOXR(KELEM*4)

INTEGER(KIND=JPIM) :: IE, IRET, IERR, KBUFL, KERR, KEL, KTDLEN, KTDEXL, IWLEN, &
             KRET, I , IK

CHARACTER*64 CNAMES(KELEM),CBOXN(KELEM*4)
CHARACTER*24 CUNITS(KELEM),CBOXU(KELEM*4)
CHARACTER*80 CVALS(KVALS)
CHARACTER*80 CVAL(KVALS)
      
! 2. Variables and arrays for thinning/QC
!----------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: FirstRec = 0
INTEGER(KIND=JPIM), PARAMETER :: Highest = 1
INTEGER(KIND=JPIM), PARAMETER :: Lowest = 2
INTEGER(KIND=JPIM), PARAMETER :: NoSat = 3

CHARACTER(LEN=80)  :: bufr_input,bufr_output    ! input/output files

INTEGER(KIND=JPIM) :: nsat               ! Number of satellites to be treated
INTEGER(KIND=JPIM) :: mdatsat            ! Maximum number of data for one satellite
                                ! in one timeslot
INTEGER(KIND=JPIM) :: IUNIT=10        ,& ! input unit
             OUNIT=20        ,& ! output unit
             ISAT            ,& ! sat id
             IYEAR,IMON,IDAY ,& ! date of observation
             IHOUR,IMIN,ISEC ,& ! time of observation
             itime           ,& ! time of observation at closest hour (0...23)
             ICT,             & ! counter of all reports,
             ndatok(0:23),    & ! reports kept for one satellite per hour
             ndata           ,& ! temporally used for no. of data per sat/hour
             N,NGOOD         ,& ! total/accepted number of messages
             NPASS           ,& ! number of data that pass, ok-flag
             maxbox          ,& ! maximal number of boxes
             ind,ialloc,ibox,j

REAL(KIND=JPRD)     ::  XLAT            ,& !
               XLON            ,& !
               XRank           ,& !
               time               ! obs time as decimal (including min, secs)

REAL(KIND=JPRD), PARAMETER :: maxbad = 1.0 ! Greatest proportion of suspect data
                                  ! acceptable

INTEGER(KIND=JPIM), ALLOCATABLE :: &
    indbox(:,:,:)     ,& ! index for sorting box (per data,hour,satellite)
    imark(:,:,:)      ,& ! dummy array with 1s to count observations
    ndatsatrej(:,:)   ,& ! number of obs rejected per satellite, hour
    ndatsat(:,:)         ! number of obs per satellite, hour

                           ! arrays for keeping selected info of each data point
REAL(KIND=JPRD), ALLOCATABLE    :: olat(:,:,:)       ,& ! lat of all obs
                          olon(:,:,:)       ,& ! lon of all obs
                          orank(:,:,:)         ! ranking parameter of all obs

REAL(KIND=JPRD),ALLOCATABLE :: boxrank(:,:)    ! flag for each possible box and hour
INTEGER(KIND=JPIM),ALLOCATABLE :: boxindex(:,:)   ! index for current chosen box
INTEGER(KIND=JPIM),ALLOCATABLE :: RankMethod(:)   ! Method of ranking records
LOGICAL,ALLOCATABLE :: lsel(:,:,:)       ! flag for selection of obs sorted by
                                           ! sat and hour

LOGICAL :: lout_asc=.false. ! Switch for ascii McIDAS output of input/selected
                            ! data

TYPE(Sat_Process), ALLOCATABLE :: Sat_Info(:) ! Processing information for sats.

! Linked list variables. If you don't know what a linked list is, refer to
! Metcalf and Read "FORTRAN 90/95 explained" section 2.13 (in the 2nd edition)

TYPE(BufrOrder_Type), POINTER :: First       ! Head of linked list
TYPE(BufrOrder_Type), POINTER :: Current     ! Current position in linked list
TYPE(BufrOrder_Type), POINTER :: Tidy        ! Used to deallocate linked list
    
!-------------------------------------------------------------------------------
! 1. Read namelist parameters , initialize
!-------------------------------------------------------------------------------

ierr=0
PRINT *,'Starting pre-screening of geostationary clear-sky radiances'

READ(5,'(a)') bufr_input
READ(5,'(a)') bufr_output
READ(5,*) nsat

ALLOCATE(Sat_Info(nsat),STAT=ierr)

IF (ierr /= 0) THEN
  CALL ABOR1('GEOS_PRESCREEN: Error allocating fields ')
ENDIF

ALLOCATE(RankMethod(nsat),STAT=ierr)
RankMethod=NoSat

IF (ierr /= 0) THEN
  CALL ABOR1('GEOS_PRESCREEN: Error allocating fields ')
ENDIF

DO i = 1,nsat
  NULLIFY(Sat_Info(i) % QC)
  READ(5,*) Sat_Info(i) % numsat
  READ(5,*) Sat_Info(i) % thinbox
  READ(5,*) Sat_Info(i) % maxdata
  READ(5,*) Sat_Info(i) % rankindex
  READ(5,*) Sat_Info(i) % numchk
  IF (Sat_Info(i) % numchk > 0) &
                      ALLOCATE(Sat_Info(i) % QC(Sat_Info(i) % numchk),STAT=ierr)
  DO j = 1,Sat_Info(i) % numchk
    READ(5,*) Sat_Info(i) % QC(j) % Index
    READ(5,*) Sat_Info(i) % QC(j) % Upper_Limit
    READ(5,*) Sat_Info(i) % QC(j) % Lower_Limit
  END DO
END DO

WRITE(6,*) 'GEOS-screening input        : ',TRIM(bufr_input)
WRITE(6,*) 'GEOS-screening output       : ',TRIM(bufr_output)

DO I=1,NSat
  WRITE(6,*) 'GEOS-screening satellite    : ',Sat_Info(i) % numsat
  WRITE(6,*) 'GEOS-screening boxsize (deg): ',Sat_Info(i) % thinbox
  WRITE(6,*) 'GEOS-screening max. data    : ',Sat_Info(i) % maxdata
  WRITE(6,*) 'GEOS-screening rank index   : ',Sat_Info(i) % rankindex
  WRITE(6,*) 'GEOS-screening Num. Checks  : ',Sat_Info(i) % numchk
  DO J=1,Sat_Info(i) % numchk
    WRITE(6,*) 'GEOS-screening Check index',Sat_Info(i) % QC(j) % Index
    WRITE(6,*) 'GEOS-screening Upper limit',Sat_Info(i) % QC(j) % Upper_Limit
    WRITE(6,*) 'GEOS-screening Lower limit',Sat_Info(i) % QC(j) % Lower_Limit
  END DO
END DO

!-------------------------------------------------------------------------------
! 1a. Allocate data arrays
!-------------------------------------------------------------------------------

! Find the largest number of data for any satellite in a given timeslot
mdatsat = MAXVAL(Sat_Info(:) % maxdata)

! Allocate arrays
ALLOCATE ( ndatsat(0:23,nsat)        , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( ndatsatrej(0:23,nsat)     , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( indbox(mdatsat,0:23,nsat) , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( imark(mdatsat,0:23,nsat)  , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( olat(mdatsat,0:23,nsat)   , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( olon(mdatsat,0:23,nsat)   , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( orank(mdatsat,0:23,nsat)  , STAT=ialloc )  ; ierr=ierr + ialloc
ALLOCATE ( lsel(mdatsat,0:23,nsat)   , STAT=ialloc )  ; ierr=ierr + ialloc

IF (ierr /= 0) THEN
  CALL ABOR1('GEOS_PRESCREEN: Error allocating fields ')
ENDIF

! Initialise Linked List and allocate first link
NULLIFY(First)
NULLIFY(Current)
NULLIFY(Tidy)
ALLOCATE(First)
Current => First
NULLIFY(First % Next)

! Initialise arrays
ndatsat(:,:)=0
ndatsatrej(:,:)=0
imark(:,:,:)=1
lsel(:,:,:) = .true.

!-------------------------------------------------------------------------------
! 2. Open input file
!-------------------------------------------------------------------------------
IRET=0 
CALL PBOPEN(IUNIT,bufr_input,'r',IRET)

IF(IRET.EQ.-1) CALL ABOR1('open failed')
IF(IRET.EQ.-2) CALL ABOR1('Invalid file name')
IF(IRET.EQ.-3) CALL ABOR1('Invalid open mode specified')
If(IRET /= 0) CALL ABOR1('GEOS_PRESCREEN: PBOPEN failure')

IF (lout_asc) THEN
  OPEN (30,FILE='/scratch/rd/stz/cimss/bufrin.asc')
  OPEN (31,FILE='/scratch/rd/stz/cimss/bufrout.asc')
  WRITE(30,'(a)')'DAY TIME SEC IDN LAT LON IBOX'
  WRITE(31,'(a)')'DAY TIME SEC IDN LAT LON IBOX'
ENDIF

!-------------------------------------------------------------------------------
! 3. Read loop
!-------------------------------------------------------------------------------
N=0        ! counter of messages
ICT=0      ! counter of all report subsets (messages*subsets)
read_loop : DO WHILE (IRET == 0)
  IERR=0
  KBUFL=0
  CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

  IF(IRET.EQ.-1) CYCLE read_loop

  N=N+1                ! count number of messages read

!---------------------
! EXPAND BUFR MESSAGE.
!---------------------
  CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

  IF(KERR.NE.0) THEN
    WRITE(6,*) 'Error in BUS012: ',KERR
    WRITE(6,*) ' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
    KERR=0
    CYCLE read_loop
  END IF

  IF(KSUP(6).GT.1) THEN
    KEL=KVALS/KSUP(6)
    IF(KEL.GT.KELEM) KEL=KELEM
    CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
                KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
    IF(IERR.NE.0) CALL EXIT(2)
  ELSE 
    KEL=KELEM
    CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
                KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
    IF(IERR.NE.0) CALL EXIT(2)
  END IF

  CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
  IF(KERR.NE.0) CALL ABOR1('GEOS_PRESCREEN: Error in BUSEL')

!-----------------------------------------
! LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
!-----------------------------------------
  subsets : DO IK=1,KSUP(6)
    ict=ict+1

    ISAT=NINT( min(1000.0_JPRD,VALUES((IK-1)*KEL+1)) )
    ISAT= max(   0_JPIM,ISAT)
    IYEAR=NINT( min(2100.0_JPRD,VALUES((IK-1)*KEL+6)) )
    IYEAR= max(-1_JPIM,IYEAR) 
    IMON=NINT( min(1000.0_JPRD,VALUES((IK-1)*KEL+7)) )
    IMON= max(-1_JPIM,IMON)
    IDAY=NINT( min(1000.0_JPRD,VALUES((IK-1)*KEL+8)) )
    IDAY= max(-1_JPIM,IDAY)
    IHOUR=NINT( min(1000.0_JPRD,VALUES((IK-1)*KEL+9)) )
    IHOUR= max(-1_JPIM,IHOUR)
    IMIN=NINT( min(1000.0_JPRD,VALUES((IK-1)*KEL+10)) )
    IMIN= max(-1_JPIM,IMIN)
    ISEC=NINT( min(1000.0_JPRD,VALUES((IK-1)*KEL+11)) )
    ISEC= max(-1_JPIM,ISEC)
    XLAT=BUFR_ROUND(VALUES((IK-1)*KEL+12))
    XLON=BUFR_ROUND(VALUES((IK-1)*KEL+13))

    ind=0
    DO i=1,nsat
       IF (isat == Sat_Info(i) % numsat) ind=i
    ENDDO
    IF (ind == 0) THEN
      PRINT *,'Unknown satellite number in data file: ' ,isat
      PRINT *,'Please specify it in input variable numsat and rerun!'
      CALL ABOR1('GEOS_PRESCREEN: Unknown satellite ID')
    ENDIF

    IF (Sat_Info(ind) % rankindex > 0) THEN
      Xrank = VALUES((IK-1)*KEL+Sat_Info(ind) % rankindex)
      RankMethod(ind) = Highest
    ELSEIF (Sat_Info(ind) % rankindex < 0) THEN
      Xrank = VALUES((IK-1)*KEL-Sat_Info(ind) % rankindex)
      RankMethod(ind) = Lowest
    ELSE
      Xrank = 0.0
      RankMethod(ind) = FirstRec
    ENDIF

    IF (lout_asc) WRITE(30,1000) 20020102,400,50,ISAT, XLAT,(-1.)*XLON,0
    1000   FORMAT(i8,1x,i4,1x,i2,1x,i3,f8.2,f8.2,i8)

!-------------------------------------------------------------------------------
! 3.a Basic checks :  - valid time
!                     - valid lat lon
!                     - keep only data points where WV channel data present
!                       and reasonable
!-------------------------------------------------------------------------------

    Current % LKeep = .TRUE.

    ! Data are checked at data reception for reasonable date/time since
    ! ~mid Jan 2002 (date check done here is sufficient to screen out any of the
    ! faulty  GOES data that were received before this date)
    ! Warning: no accurate check for days per month and leap years..., introduce
    ! if needed
    IF(IYEAR < 1960 .OR. IMON > 12 .OR. IDAY > 31 .OR. &
       IHOUR >= 24  .OR. IMIN > 60 .OR. ISEC > 60) THEN
      WRITE(6,*) 'Exclude for sat ',Sat_Info(i) % numsat,&
                 ' data at year/mon/day/hour/min/sec: ',&
                 IYEAR,IMON,IDAY,IHOUR,IMIN,ISEC
      Current % LKeep = .FALSE.
    ENDIF

    IF(XLAT.GT. 90. .OR. XLAT.LT. -90. .OR.&
       XLON.GT.180. .OR. XLON.LT.-180.) THEN
      WRITE(6,*) 'Exclude for sat ',Sat_Info(i) % numsat,&
                 ' the point lat/lon: ',XLAT,XLON
      Current % LKeep = .FALSE.
    ENDIF

    DO j = 1,Sat_Info(ind) % numchk
      IF ((BUFR_ROUND(VALUES((IK-1)*KEL+Sat_Info(ind) % QC(j) % Index)) < &
          Sat_Info(ind) % QC(j) % Lower_Limit) .OR.          &
         (BUFR_ROUND(VALUES((IK-1)*KEL+Sat_Info(ind) % QC(j) % Index)) > &
          Sat_Info(ind) % QC(j) % Upper_Limit)) THEN
        Current % LKeep = .FALSE.
      ENDIF
    END DO

    !     keep info needed for thinning in arrays per satellite, hour
    time = IHOUR + REAL(IMIN)/60. + REAL(ISEC)/3600.
    itime = NINT (time)
    IF (itime == 24) itime = 0
    IF (itime < 0 .or. itime > 23) THEN
      ! assign a time also to data with silly times just to allow passing throu'
      ! sorting, but datum will be excluded during selection as it has been#
      ! flagged already with Current % LKeep=.false.
      itime=0
    ENDIF


    IF (.NOT. Current % LKeep) ndatsatrej(itime,ind) = ndatsatrej(itime,ind) + 1

    ndatsat(itime,ind) = ndatsat(itime,ind) + 1

    ! Set values for current link (LKeep already set by now)
    Current % ISat = Ind
    Current % ITime = ITime
    Current % Index = ndatsat(itime,ind)

    IF (ndatsat(itime,ind) > mdatsat) THEN
      Current % LKeep = .FALSE.
    ELSE
      olat(ndatsat(itime,ind),itime,ind)   = xlat
      olon(ndatsat(itime,ind),itime,ind)   = xlon
      orank(ndatsat(itime,ind),itime,ind) = XRank
      lsel  (ndatsat(itime,ind),itime,ind)   = Current % LKeep
    ENDIF

    ! Allocate next link in list and set current to point to new link
    ALLOCATE(Current % Next)
    Current => Current % Next
    NULLIFY(Current % Next)

  ENDDO subsets
ENDDO read_loop

! Set values in final link to mark it out as end of list.
! This as deallocating will leave the final pointer in the list pointing to
! deallocated memory!
Current % LKeep = .FALSE.
Current % ISat = -1
Current % ITime = -1
Current % Index = -1

CALL PBCLOSE(IUNIT,IRET)

WRITE(6,*)
WRITE(6,*) 'Total number of input messages/data(=all subsets) :',N,ICT

DO i=1,nsat
  WRITE(6,*) 'Satellite :',Sat_Info(i) % numsat
  DO itime=0,23
    WRITE(6,*) 'Timeslot: ',itime,' Number of data: ',ndatsat(itime,i),&
                                        ' Number rejected: ',ndatsatrej(itime,i)
    IF ((1.0 * ndatsatrej(itime,i)) > (maxbad * ndatsat(itime,i))) THEN
      Sat_Info(i) % thinbox = -9.
      WRITE(6,*) 'REJECTING ALL DATA FROM ',Sat_Info(i) % numsat,' DUE TO SUSPECT DATASET!'
    ENDIF
    IF (ndatsat(itime,i) > Sat_Info(i) % maxdata) THEN
      Sat_Info(i) % thinbox = -9.
      WRITE(6,*) 'REJECTING ALL DATA FROM ',Sat_Info(i) % numsat,&
                                             ' AS DATASET LARGER THAN EXPECTED!'
    ENDIF
  ENDDO
ENDDO
  

!-------------------------------------------------------------------------------
! 4. Sorting into boxes (per satellite and hour)
!-------------------------------------------------------------------------------

indbox = 0
DO isat=1,nsat
  IF (Sat_Info(isat) % thinbox > 0.) THEN
    DO itime=0,23
      ndata=ndatsat(itime,isat)
      IF (ndata > 0) THEN
        CALL GEOBOX(ndata,olat(1:ndata,itime,isat), &
                          olon(1:ndata,itime,isat), &
                          Sat_Info(isat) % thinbox, &
                          indbox(1:ndata,itime,isat))
        WRITE(6,*) 'Sorting into boxes for sat/hour/ndata : ',&
                   Sat_Info(isat) % numsat,                                    &
                   itime,ndata,'     min/max box index=',                      &
                   MINVAL(indbox(1:ndata,itime,isat)),                         &
                   MAXVAL(indbox(1:ndata,itime,isat))
      ENDIF
    ENDDO
  ELSE
    PRINT *,'NO sorting requested for for sat/ndata : ',                       &
                                    Sat_Info(isat) % numsat,SUM(ndatsat(:,isat))
  ENDIF
  PRINT *
ENDDO

DEALLOCATE(olat)
DEALLOCATE(olon)

!-------------------------------------------------------------------------------
! 5. Do the thinning/keep all/delete all  if thinbox > 0. / =-1. / else (=-9.)
!   
! implement in future :
!    - make data selection not random, but depend upon QI information,
!           e.g. percentage of clear data or quality indicators(if available)
!-------------------------------------------------------------------------------

maxbox=MAX(1,MAXVAL(indbox(:,:,:)))
ialloc = 0
ALLOCATE (boxrank(maxbox,0:23) , STAT=ialloc ) 
IF (ialloc /= 0) THEN
  CALL ABOR1('GEOS_PRESCREEN: Error allocating field')
ENDIF
ALLOCATE (boxindex(maxbox,0:23) , STAT=ialloc ) 
IF (ialloc /= 0) THEN
  CALL ABOR1('GEOS_PRESCREEN: Error allocating field')
ENDIF

DO isat=1,nsat
  boxindex(:,:) = -1
  SELECT CASE(RankMethod(isat))
  CASE(NoSat)
    boxrank(:,:) = 0
  CASE(FirstRec)
    boxrank(:,:) = 0
  CASE(Highest)
    XRank = MINVAL(orank) - 0.1
    boxrank(:,:) = XRank
  CASE(Lowest)
    XRank = MAXVAL(orank) + 0.1
    boxrank(:,:) = XRank
  CASE DEFAULT
    CALL ABOR1('Ranking method error! Undefined ranking method!')
  END SELECT

  !--------------------------
  ! Satellites to be thinned:
  !--------------------------
  IF (Sat_Info(isat) % thinbox > 0.) THEN
    WRITE(6,*) 'Thinning result for sat  :',Sat_Info(isat) % numsat,&
                                '  thinning box size :',Sat_Info(isat) % thinbox
    DO itime=0,23
      ndatok(itime)=0
      DO i=1,ndatsat(itime,isat)
        ibox=indbox(i,itime,isat)
        !     select data point if and only if valid data
        IF (lsel(i,itime,isat)) THEN
          SELECT CASE(RankMethod(isat))
          CASE(FirstRec)
            IF (boxrank(ibox,itime) == 0) THEN
              ndatok(itime)=ndatok(itime)+1
              boxrank(ibox,itime) = 1
              boxindex(ibox,itime) = i
            ELSE
              lsel(i,itime,isat) = .FALSE.
            ENDIF
          CASE(Highest)
            IF (boxrank(ibox,itime) == XRank) ndatok(itime)=ndatok(itime)+1

            IF (orank(i,itime,isat) > boxrank(ibox,itime)) THEN
              IF (boxindex(ibox,itime) /= -1) &
                                 lsel(boxindex(ibox,itime),itime,isat) = .FALSE.
              boxrank(ibox,itime) = orank(i,itime,isat)
              boxindex(ibox,itime) = i
            ELSE
              lsel(i,itime,isat) = .FALSE.
            ENDIF
          CASE(Lowest)
            IF (boxrank(ibox,itime) == XRank) ndatok(itime)=ndatok(itime)+1

            IF (orank(i,itime,isat) < boxrank(ibox,itime)) THEN
              IF (boxindex(ibox,itime) /= -1) &
                                 lsel(boxindex(ibox,itime),itime,isat) = .FALSE.
              boxrank(ibox,itime) = orank(i,itime,isat)
              boxindex(ibox,itime) = i
            ELSE
              lsel(i,itime,isat) = .FALSE.
            ENDIF
          CASE DEFAULT
            CALL ABOR1('Ranking method error! Undefined ranking method!')
          END SELECT
        ELSE
          lsel(i,itime,isat)= .false.
        ENDIF
      ENDDO
      IF (ndatsat(itime,isat) > 0) &
        WRITE(6,*) '  hour/data in/selected data :',&
                                         itime,ndatsat(itime,isat),ndatok(itime)
    ENDDO

    PRINT *,'       total              :   ',SUM(ndatsat(:,isat)),SUM(ndatok(:))
  !-----------------------
  ! Satellites to be kept:
  !-----------------------
  ELSEIF (Sat_Info(isat) % thinbox == -1.) THEN
    WRITE(6,*) 'No thinning for sat ',Sat_Info(isat) % numsat,&
                                               ': All reasonable data are kept:'
    DO itime=0,23
      ndata=SUM( imark(1:ndatsat(itime,isat),itime,isat) ,&
                     mask=lsel(1:ndatsat(itime,isat),itime,isat) )
      IF (ndata > 0) WRITE(6,*) '  hour/data in/valid data    :',&
                                                itime,ndatsat(itime,isat),ndata
    ENDDO
  !---------------------------
  ! Satellites to be rejected:
  !---------------------------
  ELSEIF (Sat_Info(isat) % thinbox == -9.) THEN
    PRINT *,'WARNING: NO DATA of satellite ',Sat_Info(isat) % numsat,' are kept!'
    PRINT *,'         number of excluded data :',SUM(ndatsat(:,isat))
    lsel(:,:,isat) = .false.
  ELSE
    CALL ABOR1('Bad value of thinbox in inputs! Aborting!')
  ENDIF
ENDDO

DEALLOCATE(boxrank)
DEALLOCATE(boxindex)
DEALLOCATE(ndatsat)
DEALLOCATE(ndatsatrej)
DEALLOCATE(indbox)
DEALLOCATE(imark)

!-------------------------------------------------------------------------------
! 6. Second read loop : 
!    - open files
!    - read messages
!    - write back the messages selected to be kept into output file
!-------------------------------------------------------------------------------
! Set Current to the top of the linked list and NULLIFY First.
Current => First
NULLIFY(First)
IRET=0 
! Open file
CALL PBOPEN(IUNIT,bufr_input,'r',IRET)
CALL PBOPEN(OUNIT,bufr_output,'w',IRET)

IF(IRET.EQ.-1) CALL ABOR1('open failed')
IF(IRET.EQ.-2) CALL ABOR1('Invalid file name')
IF(IRET.EQ.-3) CALL ABOR1('Invalid open mode specified')
IF(IRET /= 0) CALL ABOR1('GEOS_PRESCREEN: Error in PBOPEN')

! Read message and split into subsets
!-------------------------------------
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
  !---------------
  ! expand message
  !---------------
  CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

  IF(KERR.NE.0) THEN
    PRINT*,'Error in BUS012: ',KERR
    PRINT*,' BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
    KERR=0
    CYCLE read_loop2
  END IF
  IF(KSUP(6).GT.1) THEN
    KEL=KVALS/KSUP(6)
    IF(KEL.GT.KELEM) KEL=KELEM
    CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
                KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
  ELSE 
    KEL=KELEM
    CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
                KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
  END IF

  CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
  IF(KERR.NE.0) CALL ABOR1('GEOS_PRESCREEN: Error in BUSEL')

  !------------------------------------------
  ! LOOP OVER ALL SUBSETS IN ORIGINAL PACKET
  !------------------------------------------
  NPASS=0
  subsets2 : DO IK=1,KSUP(6)
    IF (Current % ITime < 0 .OR. Current % ITime > 23      .OR. &
        Current % ISat  < 0 .OR. Current % ISat > nsat) THEN
      WRITE(0,*) 'Linked list error!'
      CALL ABOR1('Linked list is not right!')
    END IF
 
    IF (Current % Index < 1 .OR. Current % Index > mdatsat) THEN
      Current % LKeep = .false.
    ELSE
      Current % LKeep = Current % LKeep .AND. &
                        lsel(Current % Index,Current % ITime,Current % ISat)
    END IF

    ict=ict+1
    IF(Current % LKeep)THEN
      NPASS=NPASS+1       ! good messages per message block
      NGOOD=NGOOD+1       ! total number of good messages
      DO IE=1,KEL
        XVALUES((NPASS-1)*KEL+IE)=VALUES((IK-1)*KEL+IE)
      ENDDO
      IF (lout_asc) THEN
        isat=NINT(VALUES((IK-1)*KEL+1))
        ind=0
        DO i=1,nsat
          IF (isat == Sat_Info(i) % numsat) ind=i
        ENDDO
        WRITE(31,1000) 20020102,400,50, &
                       isat                          , &
                       VALUES((IK-1)*KEL+12)         , &
                       VALUES((IK-1)*KEL+13)*(-1.)   , &
                       1
      ENDIF
    ENDIF
    ! Tidy to the current head of the linked list.
    ! Move Current on 1 link.
    ! Deallocate the head of the list and then NULLIFY Tidy.
    Tidy => Current
    Current => Current % Next
    DEALLOCATE(Tidy)
    NULLIFY(Tidy)
  ENDDO subsets2

  KSEC3(3)=NPASS
  KBUFL=JBUFL
  KDATA(1)=0
  KDATA(2)=0
  IWLEN=4

  IF(NPASS.GT.0) THEN
    CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                 KTDLEN,KTDLST,KDLEN,KDATA,KEL,&
                 KVALS,XVALUES,CVALS,KBUFL,KBUFR,KERR) 
    IF(KERR.GT.0) CALL EXIT(2)
    CALL PBWRITE(OUNIT,KBUFR,KBUFL*IWLEN,KRET)
  ENDIF

ENDDO read_loop2
!-----------------------------------------------------------------
CALL PBCLOSE(IUNIT,IRET)
CALL PBCLOSE(OUNIT,IRET)

DO i = 1,nsat
  DEALLOCATE(Sat_Info(i) % QC)
  NULLIFY(Sat_Info(i) % QC)
END DO
DEALLOCATE(Sat_Info)
DEALLOCATE(lsel)
! There should be one link left at this point.
! Check this is the case and then remove it.
IF(ASSOCIATED(Current % Next)) THEN
  WRITE(0,*) 'Linked list error!'
  CALL ABOR1('Linked list is not right!')
END IF
DEALLOCATE(Current)
NULLIFY(Current)
 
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
USE PARKIND1  ,ONLY : JPIM     ,JPRD

IMPLICIT NONE

!     DUMMY INTEGER_M SCALARS
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN
INTEGER(KIND=JPIM), INTENT(OUT) :: KBOX(KLEN)

!     DUMMY REAL_B SCALARS
REAL(KIND=JPRD), INTENT(IN) :: PBSIZE
REAL(KIND=JPRD), INTENT(IN) :: PLAT(KLEN),PLON(KLEN)

!     LOCAL SCALARS
REAL(KIND=JPRD), SAVE :: RPI,RADIANS,RDEGREES
INTEGER(KIND=JPIM) :: ISCALE, IXC, IYC, J
REAL(KIND=JPRD) :: ZLAT, ZLON

!---------------------------------------------------------------------
!    0. Constants
!-----------------

  RPI=2.0_JPRD*ASIN(1.0_JPRD)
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
