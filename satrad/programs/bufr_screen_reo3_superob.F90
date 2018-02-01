PROGRAM BUFR_SCREEN_REO3_SUPEROB
!--------------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE BUFR_MOD, ONLY : BUFR_ROUND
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
REAL(KIND=JPRD) :: Zsurf
  
INTEGER(KIND=JPIM) :: ITDLST(JELEM),ITDEXP(JELEM)
INTEGER(KIND=JPIM) :: IDATA(IDLENMAX)

INTEGER(KIND=JPIM) :: IE, IRET, IERR, IBUFL, IEL, ITDLEN, ITDEXL, IWLEN, &
 &   I , IK, II, IDLEN, j,I_ZSURF,iqc 

INTEGER(KIND=JPIM) ::je,kbox,klen

CHARACTER(LEN=64) :: CLNAMES(IELEM)
CHARACTER(LEN=24) :: CLUNITS(IELEM)
CHARACTER(LEN=80) :: CLVALS(IVALS)

! 2. Variables and arrays for QC
!----------------------------------------

CHARACTER(LEN=80)  :: clbufr_input,clbufr_output,clinst    ! input/output files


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
 & iqc_offset     ,& ! index of qc flag in bufr file
 & in              ,& 
 & IGOOD        ,& ! total/accepted number of messages
 & IFAIL        ,& ! total/accepted number of messages
 & IBAD         ,& ! total/accepted number of messages
 & IPASS            ! number of data that pass, ok-flag
    
REAL(KIND=JPRD)     :: &
 & ZLAT            ,& !
 & ZLON            ,& !
 & ztime              ! obs time as decimal (including min, secs)

LOGICAL ::   &
 & lreject       ,&
 & llkeep          ! flag for selection of input bufrs

LOGICAL :: lout_asc=.false. , &!switch for ascii output of input/selected data
 & l_found_o3=.false.  

!--------------------------------------------------------------------------------
! 1. Read namelist parameters , initialize
!--------------------------------------------------------------------------------

PRINT *,'*************************************************************'
PRINT *,'bufr_screen_reo3_superob: Starting QC pre-screening of reo3 superob data'

READ(5,'(a)') clbufr_input
READ(5,'(a)') clbufr_output
READ (5,*) I_ZSURF
READ (5,*) IQC_OFFSET
READ (5,*) clinst
PRINT*, 'bufr_screen_reo3_superob input  : ',TRIM(clbufr_input)
PRINT*, 'bufr_screen_reo3_superob output : ',TRIM(clbufr_output)
IF ( I_ZSURF == 0 ) THEN
  print *, ' I_ZSURF input: ', I_ZSURF
  print *, ' Considering land as surface type'
ELSE IF ( I_ZSURF == 5 ) THEN
  print *, ' I_ZSURF input: ', I_ZSURF
  print *, ' Considering ocean as surface type'
ELSE IF ( I_ZSURF == 8 ) THEN
  print *, ' I_ZSURF input: ', I_ZSURF
  print *, ' Considering inland water as surface type'
ELSE IF ( I_ZSURF == 99 ) THEN
 print *, ' I_ZSURF input: ', I_ZSURF
  print *, ' Considering any surface type'
ENDIF
PRINT*, 'Location of qc flag: ',IQC_OFFSET
PRINT*, 'Working on Instrument and species: ',clinst

PRINT *,'*************************************************************'

!--------------------------------------------------------------------------------
! 1a. Allocate data arrays
!--------------------------------------------------------------------------------

ierr=0

!--------------------------------------------------------------------------------
! 2. Open input file
!--------------------------------------------------------------------------------
IRET=0 
CALL PBOPEN(IUNIT,clbufr_input,'r',IRET)

IF(IRET == -1) CALL ABOR1('open failed')
IF(IRET == -2) CALL ABOR1('Invalid file name')
IF(IRET == -3) CALL ABOR1('Invalid open mode specified')
If(IRET /= 0) CALL ABOR1('REO3__PRESCREEN: PBOPEN failure')

!--------------------------------------------------------------------------------
! Open file
!----------
IRET=0 
CALL PBOPEN(IUNIT,clbufr_input,'r',IRET)
CALL PBOPEN(IUNIT_OUT,clbufr_output,'w',IRET)

IF(IRET == -1) CALL ABOR1('open failed')
IF(IRET == -2) CALL ABOR1('Invalid file name')
IF(IRET == -3) CALL ABOR1('Invalid open mode specified')
IF(IRET /= 0) CALL ABOR1('bufr_screen_reo3_superob: Error in PBOPEN')

! Read message and split into subsets
!-------------------------------------
IQC=0
ZSURF=99.
IRET=0
IN=0        ! counter of messages
ICT=0      ! counter of all report subsets (messages*subsets)
IGOOD=0    ! counter of all good subsets
IBAD=0    ! counter of all bad subsets
read_loop : DO WHILE (IRET == 0)
  IERR=0
  IBUFL=0
  IRET=0
  CALL PBBUFR(IUNIT,IBUFF,JBYTE,IBUFL,IRET) 
  IF(IRET == -1) CYCLE read_loop

  IN=IN+1                ! count number of messages read
! expland message
!---------------------
  CALL BUS012(IBUFL,IBUFF,ISUP,ISEC0,ISEC1,ISEC2,IERR)

  IF(IERR /= 0) THEN
     PRINT*,'Error in BUS012: ',IERR
     PRINT*,' BUFR MESSAGE NUMBER ',IN,' CORRUPTED.'
     IERR=0
     CYCLE read_loop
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

   print*,'INPUT pack contains:',ISUP(6),' subs: len=',IEL,ISUP(6)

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
  IFAIL=0
  subsets : DO IK=1,ISUP(6)

   print*,'antje ISEC1(7) =',ISEC1(7)
    IF(ISEC1(7) == 208 .OR. ISEC1(7) == 209 .OR. ISEC1(7) == 215 .OR. ISEC1(7) == 228 .OR. ISEC1(7) == 229) THEN
      ISAT=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+2)) )
      ISAT= max(   0_JPIM,ISAT)
      ISENSOR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+3)) )
      ISENSOR= max(   0_JPIM,ISENSOR)
      ZLAT  = ZVALUES ((IK-1)*IEL+12)
      ZLON  = ZVALUES ((IK-1)*IEL+13)
! The next 2 lines work for TROMOMI CO. If flags are located in different places for other
! data sets we need to introduce and if statement based on clinst
      ZSURF = ZVALUES ((IK-1)*IEL+27)
      IQC   = NINT(ZVALUES ((IK-1)*IEL+IQC_OFFSET))
      print*,'qc flag AK ', iqc_offset,IQC
      print*,'surf flag AK ', ZSURF
ELSE
      ISAT=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+1)) )
      ISAT= max(   0_JPIM,ISAT)
      ISENSOR=NINT( min(1000.0_JPRD,ZVALUES((IK-1)*IEL+2)) )
      ISENSOR= max(   0_JPIM,ISENSOR)
! The next 2 lines work for TROMOMI O3 which does not have a surf flag
      ZSURF = 99.
      IQC   = NINT(ZVALUES ((IK-1)*IEL+iqc_offset))
      print*,'qc flag O3 ', iqc_offset,IQC
    ENDIF

    ICT=ICT+1
    IF(INT(ZSURF) == 99 .AND. IQC == 0) THEN
      LREJECT=.FALSE.
      IPASS=IPASS+1       ! good messages per message block
      IGOOD=IGOOD+1       ! total number of good messages
!        PRINT*, 'GOOD REO3 flag:',ISAT,ISENSOR,ZLAT,ZLON,zSURF,iqc
    ELSE
      IF(INT(ZSURF)== I_ZSURF .AND. IQC == 0) THEN
        LREJECT=.FALSE.
        IPASS=IPASS+1       ! good messages per message block
        IGOOD=IGOOD+1       ! total number of good messages
!        PRINT*, 'GOOD REO3 flag:',ISAT,ISENSOR,ZLAT,ZLON,zSURF,iqc
      ELSE
        LREJECT=.TRUE.      
        IFAIL=IFAIL+1       ! bad messages per message block
        IBAD=IBAD+1         ! total numver of bad messages
!        PRINT*, 'Bad REO3 flag:',ISAT,ISENSOR,ZLAT,ZLON,zSURF,iqc
      ENDIF
    ENDIF

! keep selected messages
!-----------------------
    IF (.not.lreject) then
      DO IE=1,IEL
        ZXVALUES((IPASS-1)*IEL+IE)=ZVALUES((IK-1)*IEL+IE)
      ENDDO
    endif
         
  ENDDO subsets

! write selected messages to BUFR file
!--------------------------------------
  ISEC3(3)=IPASS
  IBUFL=JBUFL
  IWLEN=4

!   print*,'OUTPUT pack contains:',IPASS,' subsets ; len=',IEL,' SENSOR = ',isensor
!   print*,' total input count  ',ict
!   print*,' total good output count ',IGOOD
!   print*,' total bad output count ',Ibad

  IF(IPASS > 0) THEN
    CALL BUFREN( ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
      &        ITDLEN,ITDLST,IDLEN,IDATA,IEL,&
      &        IVALS,ZXVALUES,CLVALS,IBUFL,IBUFR,IERR)   
    IF(IERR.GT.0) CALL EXIT(2)

    CALL PBWRITE(IUNIT_OUT,IBUFR,IBUFL*IWLEN,IERR)
  ENDIF

ENDDO read_loop
!-----------------------------------------------------------------
CALL PBCLOSE(IUNIT,IRET)
CALL PBCLOSE(IUNIT_OUT,IRET)
 
PRINT*
PRINT*,' Surface type : ',I_ZSURF
PRINT*,' Total number of input data points  ',ict ,' IRET=',IRET
PRINT*,' Total number of output data points ',IGOOD
PRINT*,' End of QC pre screening REO3 data'
PRINT *,'*************************************************************'

!-----------------------------------------------------------------
END PROGRAM BUFR_SCREEN_REO3_SUPEROB
