PROGRAM BUFR_SCREEN

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input iasi 1c satellite data     
!
!     METHOD
!     ------
!     Decode input BUFR file - determine flags to be used for thinning in 
!       bufr2odb_iasi
!   
!
!     EXTERNALS.
!     ----------
!         CALL PBOPEN
!         CALL PBBUFR
!         CALL BUS012
!         CALL BUFREX
!         CALL BUSEL
!         CALL BUFREN
!         CALL PBWRITE
!         CALL PBCLOSE
!         CALL ABOR1
!
!     AUTHOR.
!     -------
!          Andrew Collard   *ECMWF*       25th Jan 2007
!

      USE PARKIND1  ,ONLY : JPIM     ,JPRB

      IMPLICIT NONE

      INTEGER(KIND=JPIM), PARAMETER :: &
                            JSUP =      9, &
                            JSEC0=      3, &
			    JSEC1=     40, &
			    JSEC2=   4096, &
			    JSEC3=      4, &
                            JSEC4=      2, &
			    JBUFL= 300000, &
                            JWORK= 360000, &
			    JBYTE= 300000
			   
!
      INTEGER(KIND=JPIM), PARAMETER :: Max_UsedFOVs = 350000
      INTEGER(KIND=JPIM), PARAMETER :: Max_Subsets = 100
      INTEGER(KIND=JPIM), PARAMETER :: KELEM= 80000
      INTEGER(KIND=JPIM), PARAMETER :: KVALS= 360000
      INTEGER(KIND=JPIM), PARAMETER :: MaxChans=8461
      INTEGER(KIND=JPIM), PARAMETER :: WindowChannel=2239
! 
      INTEGER(KIND=JPIM) :: KBUFF(JBUFL), KBUFR(JBUFL)
      INTEGER(KIND=JPIM),TARGET :: KSUP(JSUP),KSEC1(JSEC1),KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0),KSEC2(JSEC2),KSEC4(JSEC4)

      INTEGER(KIND=JPIM),POINTER :: Number_of_Subsets
      INTEGER(KIND=JPIM),POINTER :: Number_of_Subsets3

      REAL(KIND=JPRB),POINTER :: Input_Subset(:), Output_Subset(:)
      REAL(KIND=JPRB), TARGET :: VALUES(KVALS), XVALUES(KVALS)
      REAL(KIND=JPRB) :: Radiance(Max_Subsets)
     
      INTEGER(KIND=JPIM) :: KTDLST(KELEM),KTDEXP(KELEM), KDATA(KELEM)
      INTEGER(KIND=JPIM) :: UsedFOVs(Max_UsedFOVs), W_IFOV(1)
                  
      INTEGER(KIND=JPIM) :: I, IChan, IFoot, IScan, N, Index_In, Index_Out
      INTEGER(KIND=JPIM) :: Num_Found, Num_In, Num_Out, Num_QC, Num_Zero
      INTEGER(KIND=JPIM) :: IWLEN
      INTEGER(KIND=JPIM) :: IUNIT, OUNIT, IRET, IRETO, KRET, IERR, KBUFL, KERR, KEL
      INTEGER(KIND=JPIM) :: KTDLEN, KTDEXL, KLEN
      INTEGER(KIND=JPIM) :: KTDLST_Out(KELEM), KTDLEN_Out
      INTEGER(KIND=JPIM) :: I__number_of_channels, Num_Hundreds
      INTEGER(KIND=JPIM) :: I__channels(MaxChans)
      INTEGER(KIND=JPIM) :: I__Thinning_Factor, I__ChooseFOV, IgnoreFOVS, &
&                           I__EnforceQC 

      INTEGER(KIND=JPIM) :: Scanline(Max_Subsets), Footprint(Max_Subsets), &
           &                FOV(Max_Subsets), QCFlag
      INTEGER(KIND=JPIM) :: BUFR_Channels_Mask(MaxChans)
      !
      LOGICAL :: LL__WFOV = .FALSE.
      LOGICAL :: LL__EnforceQC = .FALSE.

      CHARACTER(LEN=64) :: CNAMES(KELEM)
      CHARACTER(LEN=24) :: CUNITS(KELEM)
      CHARACTER(LEN=80) :: CVALS(KVALS)
                                                               
      NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

!     ------------------------------------------------------------------

!* INITIALIZE VARIABLES.
   n=0
   Num_In = 0
   Num_Out = 0
   Num_QC  = 0
   Num_Zero = 0

   DO I=1,MaxChans
     BUFR_Channels_Mask(I)=57+2*I
   END DO

! Read in options

   READ(*,*) I__Thinning_Factor, I__ChooseFOV, IgnoreFOVS, I__EnforceQC

   IF (I__Thinning_Factor < 1_JPIM) I__Thinning_Factor = 1_JPIM
   WRITE(*,*) 'IASI Thinning Factor is ',I__Thinning_Factor

   SELECT CASE (I__ChooseFOV)
      CASE(-1)
          LL__WFOV = .TRUE.
          WRITE(*,*) 'IASI Warmest Field of View Thinning IS being used'
      case(0)
          WRITE(*,*) '1-in-4 Thinning by cycling through each FOV of quartet'
          I__Thinning_Factor = I__Thinning_Factor * 4_JPIM
      case(1)
          WRITE(*,*) 'Choosing only FOV 1 (Numbered 1-4)'
      case(2)
          WRITE(*,*) 'Choosing only FOV 2 (Numbered 1-4)'
      case(3)
          WRITE(*,*) 'Choosing only FOV 3 (Numbered 1-4)'
      case(4)
          WRITE(*,*) 'Choosing only FOV 4 (Numbered 1-4)'
      CASE DEFAULT
          CALL ABOR1('BUFR_SCREEN_IASI: Incorrect choice for I__ChooseFOV '//&
              & ' (should be between -1 and 4 inclusive)')  
   END SELECT

   IF (IgnoreFOVS < 0_JPIM .OR. IgnoreFOVs > 15_JPIM ) IgnoreFOVS = 0_JPIM
   WRITE(*,*) 'Ignoring ',IgnoreFOVS,' 2x2 FOV footprints at edges of scan'
   
   IF (I__EnforceQC == 1_JPIM) LL__EnforceQC = .TRUE.
   IF (LL__EnforceQC) THEN
      WRITE(*,*) 'Obs with QC Flag set are rejected'
   ELSE
      WRITE(*,*) 'Obs with QC Flag set may not be rejected'
   END IF

! Read in required channels 

  ! DEFAULT VALUES
  I__number_of_channels = MaxChans
  DO IChan = 1, I__number_of_channels
     I__channels(IChan) = IChan
  END DO

  open(unit=88,file='iasichannels',status='old')
  read(88,NML=CHANNELS2LOAD,IOSTAT=ierr)
  if (ierr /= 0) THEN
       WRITE(0,*)'Corrupt iasichans namelist file?'           
       call bexit(2)
  endif
  write(0,*) 'Processing ',I__number_of_channels,' channels :'
  write(0,*) I__channels(1:I__number_of_channels)
  close(88)

! Set up output descriptors based on number of required channels

  KTDLST_Out(:) = 0
  KTDLST_Out(1:39) = (/ &
&     001007, 001031, 002019, 002020, 004001, 004002, 004003, 004004, 004005, &
&     202131, 201138, 004006, 201000, 202000, 005001, 006001, 007024, 005021, &
&     007025, 005022, 005043, 005040, 201133, 005041, 201000, 201132, 025070, &
&     201000, 202126, 007001, 202000, 033060, 033061, 033062, 033063, 033064, &
&     033065, 101010, 340002 /)
  IF (I__number_of_channels < 100) THEN
     KTDLST_Out(40:48) = (/ &
&         104000+I__number_of_channels, 201136, 005042, 201000, 014046, &
&         002019, 025051, 101007, 340004 /)
     KTDLEN_Out = 48
  ELSE
     Num_Hundreds = INT(I__number_of_channels/100)
     KTDLST_Out(40:50) = (/ &
&         101000+Num_Hundreds,340003, &
&         104000+I__number_of_channels-100*Num_Hundreds, 201136, 005042, &
&         201000, 014046, 002019, 025051, 101007, 340004 /)
     KTDLEN_Out = 50
  END IF
  
! Some pointers for clarity
   Number_of_Subsets => KSUP(6)
   Number_of_Subsets3 => KSEC3(3)
!

!* OPEN FILE CONTAINING ORIGINAL BUFR DATA.
   IRET=0 
   CALL PBOPEN(IUNIT,'bufr.full','r',IRET)
   IRETO=0
   CALL PBOPEN(OUNIT,'bufr.psc','w',IRET)


   IF(IRET == -1) STOP 'open failed'
   IF(IRET == -2) STOP 'Invalid file name'
   IF(IRET == -3) STOP 'Invalid open mode specified'
!
!* READ BUFR MESSAGE.

   IERR=0
   KBUFL=0
   IRET=0
   CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

   MessageLoop: DO WHILE (IRET /= -1)

      Num_Found=0
      N=N+1
!
!* EXPAND BUFR MESSAGE.

      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

      IF(KERR /= 0) THEN
         WRITE(*,*) 'Error in BUS012: ',KERR
         WRITE(*,*) 'BUFR MESSAGE NUMBER ',N,' CORRUPTED.'
         KERR=0
         CYCLE
      END IF
!

     IF(Number_of_Subsets > 1) THEN   
         KEL=JWORK/Number_of_Subsets
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
              & KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
         IF(IERR.NE.0) CALL EXIT(2)
      ELSE 
         KEL=KELEM
         CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
              & KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)
         IF(IERR.NE.0) CALL EXIT(2)
      END IF
!
      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR /= 0) CALL BEXIT(2)
!

!     

      IF (Number_of_Subsets3 > Max_Subsets) THEN
         WRITE(0,*) 'Number_of_Subsets3, Max_Subsets = ', &
              Number_of_Subsets3, Max_Subsets
         CALL ABOR1('BUFR_SCREEN_IASI: Number_of_Subsets3 > Max_Subsets: ' // &
              & ' Increase Max_Subsets')
      END IF

      SubsetLoop: DO I=1,Number_of_Subsets3
	 
         Scanline(I) = Values( KEL*(I-1) + 19 )
         Footprint(I) = values( KEL*(I-1) + 17 )/4_JPIM
         FOV(I) = values( KEL*(I-1) + 17 )
         QCFlag = values( KEL*(I-1) + 22 )

         IF ( Footprint(I) < IgnoreFOVS .OR. Footprint(I) > (29-IgnoreFOVS) ) &
              & CYCLE

         IF (QCFlag == 1) THEN
            Num_QC = Num_QC + 1
            IF (LL__EnforceQC) CYCLE SubsetLoop
         ENDIF

         ! Reject if any radiances for first 6000 channels are less than or 
         ! equal to zero or if all radiances are missing
         IF (ANY( (VALUES( KEL*(I-1) + BUFR_Channels_Mask(1:6000))) <= 0. ) &
              .OR. ALL( (VALUES( KEL*(I-1) + BUFR_Channels_Mask(1:MaxChans))) &
              > 1.E20 )) THEN
            Num_Zero = Num_Zero + 1
            CYCLE SubsetLoop
         ENDIF

         IF (LL__WFOV) THEN
              Radiance(I) = VALUES( KEL*(I-1) + 57 + 2*WindowChannel )
         ELSE

            ! Thinning in non-WFOV case (minimum thinning is to one
            ! FOV per 2x2 footprint):
            IF (I__ChooseFOV == 0) THEN
               IF (MOD(Scanline(I)+FOV(I),I__Thinning_Factor) == 0) THEN
                  Num_Found = Num_Found+1
                  UsedFOVs(Num_Found) = I
               END IF
            ELSE
               IF (MOD(FOV(I)-I__ChooseFOV+1,4) == 0 .AND.  &
&                  MOD(Footprint(I)+Scanline(I),I__Thinning_Factor) == 0) THEN
                  Num_Found = Num_Found+1
                  UsedFOVs(Num_Found) = I
               END IF
            ENDIF
         END IF
            
      END DO SubsetLoop

      ! Search for warmest FOV in each 2x2 footprint
      IF (LL__WFOV) THEN
         DO IScan=MINVAL(Scanline(1:Number_of_Subsets3)),&
              MAXVAL(Scanline(1:Number_of_Subsets3))
            DO IFoot=0,29
               IF (MOD(IScan+IFoot,I__Thinning_Factor) == 0) THEN
                  W_IFOV = MAXLOC(Radiance(1:Number_of_Subsets3), &
                       MASK= (Scanline(1:Number_of_Subsets3) == IScan .AND. &
                       Footprint(1:Number_of_Subsets3) == IFoot) )
                  IF (W_IFOV(1) > 0) THEN
                     Num_Found = Num_Found+1
                     UsedFOVs(Num_Found) = W_IFOV(1)
                  END IF
               END IF
            END DO
         END DO
      END IF

! Produce new values array

      DO I=1,Num_Found
        Input_Subset => VALUES( (UsedFOVs(I)-1)*KEL + 1 : UsedFOVs(I)*KEL )
        Output_Subset => XVALUES( (I-1)*KEL + 1 : I*KEL )
        Output_Subset(:) = 0
        Output_Subset(1:57) = Input_Subset(1:57)
        DO IChan = 1, I__number_of_channels
           Index_In  = 58+(I__Channels(Ichan)-1)*2
           Index_Out = 58+(Ichan-1)*2
           Output_Subset(Index_Out:Index_Out+1) = &
                Input_Subset(Index_In:Index_In+1)
        END DO
        Output_Subset(Index_Out+2:Index_Out+234) = Input_Subset(17458:17690)
      END DO 

      Num_In = Num_In + Number_of_Subsets3
      Num_Out = Num_Out + Num_Found


      ! Update other bufr values
      Number_of_Subsets3 = Num_Found
      KBUFL = JBUFL
      KDATA(1)=0
      KDATA(2)=0
      KDATA(3)=0
      IWLEN=0
      
      DO I=1,KTDEXL
        IF(KTDEXP(I) == 031001 .OR. KTDEXP(I) == 031002) THEN
        IWLEN=IWLEN+1
        KDATA(IWLEN)=NINT(XVALUES(I))
        ENDIF
      ENDDO

      IF(IWLEN == 0) IWLEN=3

      IF(Num_Found > 0) THEN
        IRETO=IRETO+1

        CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                  KTDLEN_Out,KTDLST_Out(1:KTDLEN_Out),&
                  IWLEN,KDATA,KEL,&
                  KVALS,XVALUES,CVALS,KBUFL,KBUFR,KERR)
        IF(KERR.GT.0) CALL EXIT(2)
        CALL PBWRITE(OUNIT,KBUFR,KBUFL*4,KRET)
      ENDIF

      IERR=0
      KBUFL=0
      IRET=0
      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

   END DO MessageLoop

   WRITE(*,*) 'Number of subsets in: ',Num_In
   WRITE(*,*) 'Number with QC Flag Set : ',Num_QC
   WRITE(*,*) 'Number with non-positive radiances in 1st 6000 channels'
   WRITE(*,*) ' (should be zero if QC flag is being enforced : ',Num_Zero
   WRITE(*,*) 'Number of subsets out',Num_Out
   WRITE(*,*) 'End of pre-screening'

      CALL PBCLOSE(IUNIT,IRET)
      CALL PBCLOSE(OUNIT,IRET)
!     
END PROGRAM BUFR_SCREEN
