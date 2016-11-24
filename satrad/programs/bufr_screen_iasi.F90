PROGRAM BUFR_SCREEN

!
!**** *BUFR*
!
!     PURPOSE.
!     --------
!     Pre-screen input iasi 1c satellite data     
!
!
!     METHOD.
!     -------
!     Decode input BUFR file and produce an output BUFR file consisting of
!     selected channels and FOVs only.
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
!         Andrew Collard   *ECMWF*       25th Jan 2007
!
!
!     MODIFICATIONS.
!     --------------
!         Reima Eresmaa   13th Oct 2010  Rewritten to make spatial thinning to
!                                        operate on complete AMSU-A footprints
!                                        as far as possible.
!         Reima Eresmaa   4th Mar 2011   Use mean radiance of 100 clean window
!                                        channels, instead of a single radiance,
!                                        for selection of the warmest FOV.

      USE PARKIND1  ,ONLY : JPIM     ,JPRD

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

      INTEGER(KIND=JPIM), PARAMETER :: Max_Subsets = 60
      INTEGER(KIND=JPIM), PARAMETER :: Max_Clusters = 7
      INTEGER(KIND=JPIM), PARAMETER :: KELEM= 80000
      INTEGER(KIND=JPIM), PARAMETER :: KVALS= 360000
      INTEGER(KIND=JPIM), PARAMETER :: MaxChans=8461

      INTEGER(KIND=JPIM) :: KBUFF(JBUFL), KBUFR(JBUFL)
      INTEGER(KIND=JPIM),TARGET :: KSUP(JSUP),KSEC1(JSEC1),KSEC3(JSEC3)
      INTEGER(KIND=JPIM) :: KSEC0(JSEC0),KSEC2(JSEC2),KSEC4(JSEC4)

      INTEGER(KIND=JPIM),POINTER :: Number_of_Subsets
      INTEGER(KIND=JPIM),POINTER :: Number_of_Subsets3
      INTEGER(KIND=JPIM) :: Number_of_Subsets_Nominal

      REAL(KIND=JPRD),POINTER :: Input_Subset(:)
      REAL(KIND=JPRD) :: Output_Subset(KELEM)
      REAL(KIND=JPRD), TARGET :: VALUES(KVALS)
      REAL(KIND=JPRD) :: VALUES2(KVALS), XVALUES(KVALS)
      REAL(KIND=JPRD) :: Radiance(Max_Subsets), AVHRR_stddev_ir(Max_Subsets)
      REAL(KIND=JPRD) :: cluster_fraction(Max_Clusters)
      REAL(KIND=JPRD) :: avhrr_cl_mean(Max_Clusters), total_avhrr_mean, sumsq
      REAL(KIND=JPRD) :: avhrr_cl_stddev(Max_Clusters), total_avhrr_stddev

      INTEGER(KIND=JPIM) :: KTDLST(KELEM),KTDEXP(KELEM), KDATA(KELEM)
      INTEGER(KIND=JPIM) :: UsedFOVs(Max_Subsets), U_FOV(1), &
&                           FOVTAB(Max_Subsets)

      INTEGER(KIND=JPIM) :: I, IChan, Index_In, Index_Out, Num_Msgs
      INTEGER(KIND=JPIM) :: Num_Found, Num_In, Num_Out, Num_QC, Num_Zero
      INTEGER(KIND=JPIM) :: IWLEN
      INTEGER(KIND=JPIM) :: IUNIT, OUNIT, IRET, KRET, IERR, KBUFL, KERR, KEL
      INTEGER(KIND=JPIM) :: KTDLEN, KTDEXL, KLEN
      INTEGER(KIND=JPIM) :: KTDLST_Out(KELEM), KTDLEN_Out
      INTEGER(KIND=JPIM) :: I__number_of_channels, Num_Hundreds
      INTEGER(KIND=JPIM) :: I__channels(MaxChans)
      INTEGER(KIND=JPIM) :: I__Thinning_Factor, I__ChooseFOV, IgnoreFOVS, &
&                           I__EnforceQC, JFOV, I__IgnoredPixel1, I__IgnoredPixel2
      INTEGER(KIND=JPIM) :: WindowChannels(100)

      INTEGER(KIND=JPIM) :: Scanline(Max_Subsets), Footprint(Max_Subsets), &
&                           FOV(Max_Subsets), QCFlag(Max_Subsets)
      INTEGER(KIND=JPIM) :: BUFR_Channels_Mask(MaxChans)
      INTEGER(KIND=JPIM) :: Subsets_to_Process, Subsets_in_Queue, I__Copied
      INTEGER(KIND=JPIM) :: Subset1, Subset2, Subsets_in_Footprint
      INTEGER(KIND=JPIM) :: First_in_Queue

      LOGICAL :: L__Useful(Max_Subsets)
      LOGICAL :: LL__EnforceQC = .FALSE.

      CHARACTER(LEN=64) :: CNAMES(KELEM)
      CHARACTER(LEN=24) :: CUNITS(KELEM)
      CHARACTER(LEN=80) :: CVALS(KVALS)

      NAMELIST /CHANNELS2LOAD/ I__number_of_channels, I__channels

!     ------------------------------------------------------------------

!* INITIALIZE VARIABLES.

   Num_Msgs = 0
   Num_In   = 0
   Num_Out  = 0
   Num_QC   = 0
   Num_Zero = 0

   DO I=1,MaxChans
     BUFR_Channels_Mask(I)=57+2*I
   END DO

!  Read in options

   READ(*,*) I__Thinning_Factor, I__ChooseFOV, IgnoreFOVS, I__EnforceQC, I__IgnoredPixel1

   IF (I__Thinning_Factor < 1_JPIM) I__Thinning_Factor = 1_JPIM
   WRITE(*,*) 'IASI Thinning Factor is ',I__Thinning_Factor

   SELECT CASE (I__ChooseFOV)
      CASE(-1)
          WRITE(*,*) 'Choosing the warmest FOV of each quartet'
      CASE(-2)
          WRITE(*,*) 'Choosing the coldest FOV of each quartet'
      CASE(-3)
          WRITE(*,*) 'Choosing the most homogeneous FOV of each quartet'
      CASE(0)
          WRITE(*,*) '1-in-4 Thinning by cycling through each FOV of quartet'
      CASE(1)
          WRITE(*,*) 'Choosing only FOV 1 (Numbered 1-4)'
      CASE(2)
          WRITE(*,*) 'Choosing only FOV 2 (Numbered 1-4)'
      CASE(3)
          WRITE(*,*) 'Choosing only FOV 3 (Numbered 1-4)'
      CASE(4)
          WRITE(*,*) 'Choosing only FOV 4 (Numbered 1-4)'
      CASE DEFAULT
          CALL ABOR1('BUFR_SCREEN_IASI: Incorrect choice for I__ChooseFOV '//&
              & ' (should be between -3 and 4 inclusive)')  
   END SELECT

   IF (I__IgnoredPixel1<1) I__IgnoredPixel1 = 0_JPIM

   IF (I__IgnoredPixel1>=10) THEN
      I__IgnoredPixel2=MOD(I__IgnoredPixel1,10)
      I__IgnoredPixel1=I__IgnoredPixel1/10
   ELSE
      I__IgnoredPixel2=0
   ENDIF

   IF (I__IgnoredPixel1>4) I__IgnoredPixel1 = 0_JPIM
   IF (I__IgnoredPixel2>4) I__IgnoredPixel2 = 0_JPIM

   IF (I__IgnoredPixel1>0) THEN
      WRITE (*,*) 'Pixel ', I__IgnoredPixel1, ' from each quartet is ignored'
   ENDIF

   IF (I__IgnoredPixel2>0) THEN
      WRITE (*,*) 'Pixel ', I__IgnoredPixel2, ' from each quartet is ignored'
   ENDIF

   IF (IgnoreFOVS < 0_JPIM .OR. IgnoreFOVs > 15_JPIM ) IgnoreFOVS = 0_JPIM
   WRITE(*,*) 'Ignoring ',IgnoreFOVS,' 2x2 FOV footprints at edges of scan'
   
   IF (I__EnforceQC == 1_JPIM) LL__EnforceQC = .TRUE.
   IF (LL__EnforceQC) THEN
      WRITE(*,*) 'Obs with QC Flag set are rejected'
   ELSE
      WRITE(*,*) 'Obs with QC Flag set may not be rejected'
   END IF

! Read in required channels 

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

!  Set up output descriptors based on number of required channels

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
      Num_Hundreds = I__number_of_channels/100
      KTDLST_Out(40:50) = (/ &
&         101000+Num_Hundreds,340003, &
&         104000+I__number_of_channels-100*Num_Hundreds, 201136, 005042, &
&         201000, 014046, 002019, 025051, 101007, 340004 /)
      KTDLEN_Out = 50
   END IF
  
!  Define window channel list to be used for selection of the warmest
!  (or coldest) FOV

   WindowChannels = (/ &
&     1802, 1803, 1804, 1805, 1806, 1809, 1810, 1813, 1814, 1835, &
&     1836, 1838, 1839, 1840, 1856, 1857, 1858, 1859, 1860, 1872, &
&     1873, 1876, 1877, 1878, 1883, 1884, 1885, 1886, 1894, 1895, &
&     1912, 1913, 1914, 1919, 1920, 1921, 1922, 1923, 1924, 1926, &
&     1927, 1928, 1929, 1930, 1931, 1932, 1933, 1934, 1935, 1936, &
&     1937, 1938, 1939, 1940, 1944, 1947, 1950, 1951, 1953, 1978, &
&     1979, 1980, 1981, 1982, 1983, 1984, 1985, 1990, 1991, 1992, &
&     1993, 1994, 1997, 1998, 2001, 2003, 2004, 2010, 2049, 2052, &
&     2059, 2062, 2091, 2092, 2093, 2094, 2095, 2096, 2198, 2199, &
&     2229, 2230, 2232, 2233, 2234, 2236, 2237, 2238, 2239, 2240 /)

!  Some pointers for clarity
   Number_of_Subsets => KSUP(6)
   Number_of_Subsets3 => KSEC3(3)


!  Some more initializations

   Num_Msgs=0

   Subsets_to_Process=0  ! Un-processed data that have been read in VALUES
                         ! array earlier

   Subsets_in_Queue=0    ! Data that have not been copied to VALUES array so
                         ! far, but has been read from the input BUFR file

   First_in_Queue=1

   Subset1=1
   Subset2=1

   FOVTAB(:)=0


!* OPEN FILE CONTAINING ORIGINAL BUFR DATA.
   IRET=0 
   CALL PBOPEN(IUNIT,'bufr.full','r',IRET)
   CALL PBOPEN(OUNIT,'bufr.psc','w',IRET)


   IF(IRET == -1) STOP 'open failed'
   IF(IRET == -2) STOP 'Invalid file name'
   IF(IRET == -3) STOP 'Invalid open mode specified'

   KBUFL=0
   IRET=0
   KERR=1
   IERR=1
   Number_of_Subsets_Nominal=0


   DO WHILE (KERR/=0 .OR. IERR/=0)

!*    READ BUFR MESSAGE.

      CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

      Num_Msgs=Num_Msgs+1
      CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

      IF (KERR /= 0) THEN
         WRITE(*,*) 'Error in BUS012: ',KERR
         WRITE(*,*) 'BUFR MESSAGE NUMBER ',Num_Msgs,' CORRUPTED.'
         KERR=0
         IRET=0
         CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
         CYCLE
      ENDIF

      IF (Number_of_Subsets_Nominal==0) &
&        Number_of_Subsets_Nominal=MAX(Number_of_Subsets,15)

      KEL=MIN((JWORK/Number_of_Subsets_Nominal),KELEM)
      CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0 ,KSEC1,KSEC2 ,KSEC3 ,KSEC4,&
&                 KEL,CNAMES,CUNITS,KVALS,VALUES,CVALS,IERR)

      IF (IERR /= 0) THEN
         WRITE (*,*) 'Error in BUFREX: ',IERR
         WRITE (*,*) 'BUFR MESSAGE NUMBER ',Num_Msgs,' CANNOT BE READ.'
         CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
         CYCLE
      ENDIF


!*    RETRIEVE DESCRIPTORS

      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
      IF(KERR /= 0) CALL BEXIT(2)


      IF (Number_of_Subsets3 > Max_Subsets) THEN
         WRITE(0,*) 'Number_of_Subsets3, Max_Subsets = ', &
&                    Number_of_Subsets3, Max_Subsets
         CALL ABOR1('BUFR_SCREEN_IASI: Number_of_Subsets3 > Max_Subsets: ' &
&                   // ' Increase Max_Subsets')
      ENDIF

   ENDDO

   Subsets_to_Process=Number_of_Subsets

   XVALUES(:) = 0.0  ! Output array
   Num_Found  = 0    ! Number of output subsets in the loop


!  Process subsets from one AMSU-A footprint at a time

   Outerloop: DO WHILE (IRET/=-1 .OR. Subsets_to_Process>0)

      FOVTAB(1:Number_of_Subsets_Nominal) = &
&        NINT(VALUES(17:(Number_of_Subsets_Nominal-1)*KEL+17:KEL))

      Subset2=Subset1

      DO WHILE (((Subset2+1)<=Number_of_Subsets_Nominal) .AND. &
 &        FOVTAB(Subset2+1)/4==FOVTAB(Subset1)/4 .AND. &
 &        FOVTAB(Subset2+1)>FOVTAB(Subset2))
         Subset2=Subset2+1
      ENDDO

      Subsets_in_Footprint=Subset2-Subset1+1


      Subsetloop: DO I=Subset1,Subset2

         FOV(I)       = NINT ( Values(KEL*(I-1)+17) )
         Scanline(I)  = NINT ( Values(KEL*(I-1)+19) )
         Footprint(I) = NINT ( Values(KEL*(I-1)+17) )/4_JPIM
         QCFlag(I)    = NINT ( Values(KEL*(I-1)+22) )

!        Flag useless if at least one non-positive radiance is found in
!        first 6000 channels or if all radiances are missing

         L__Useful(I) = .TRUE.    ! Default
         IF ( ANY( (VALUES(KEL*(I-1)+BUFR_Channels_Mask(1:6000))) <= 0. ) &
&           .OR. ALL( (VALUES(KEL*(I-1)+BUFR_Channels_Mask(1:MaxChans))) &
&            > 1.E20 ) ) THEN
            L__Useful(I) = .FALSE.
            IF ( (.NOT. LL__EnforceQC) ) Num_Zero = Num_Zero + 1
         ENDIF

         IF (QCFlag(I)==1) THEN
            Num_QC=Num_QC+1
            IF (LL__EnforceQC) L__Useful(I) = .FALSE.
         ENDIF

         IF (I__ChooseFOV==-1 .OR. I__ChooseFOV==-2) THEN
            Radiance(I) = SUM(Values(KEL*(I-1) + 57 + 2*WindowChannels(:)))
         ELSE
            Radiance(I) = 0.0_JPRD
         ENDIF

         IF (I__ChooseFOV==-3) THEN

            cluster_fraction(:) = Values(KEL*(I-1)+17462:KEL*(I-1)+17660:33)
            cluster_fraction(:) = cluster_fraction(:)/SUM(cluster_fraction(:))
            avhrr_cl_mean(:) = Values(KEL*(I-1)+17485:KEL*(I-1)+17683:33) * &
&                        10**(5.0-Values(KEL*(I-1)+17484:KEL*(I-1)+17682:33))
            avhrr_cl_stddev(:) = Values(KEL*(I-1)+17487:KEL*(I-1)+17685:33) * &
&                        10**(5.0-Values(KEL*(I-1)+17486:KEL*(I-1)+17684:33))

            IF (ANY(ABS(avhrr_cl_mean(:))>1.e10) .OR. &
&               ANY(ABS(avhrr_cl_stddev(:))>1.e10)) THEN

               total_avhrr_mean = 0.0_JPRD
               total_avhrr_stddev = 0.0_JPRD

            ELSE

               sumsq = SUM(cluster_fraction(:)*(avhrr_cl_stddev(:)**2 + &
                       avhrr_cl_mean(:)**2 ))
               total_avhrr_mean = &
                       SUM(cluster_fraction(:)*avhrr_cl_mean(:))
               total_avhrr_stddev = sumsq - total_avhrr_mean**2

               IF (total_avhrr_stddev < 0.) THEN
                  total_avhrr_stddev = 0.0
               ELSE
                  total_avhrr_stddev = SQRT(total_avhrr_stddev)
               ENDIF

            ENDIF

            AVHRR_stddev_ir(I)=total_avhrr_stddev

         ELSE

            AVHRR_stddev_ir(I)=0.0_JPRD

         ENDIF

      ENDDO Subsetloop


!     Select one FOV from this footprint

      U_FOV=0

      IF ( Footprint(Subset1) >= IgnoreFOVs .AND. &
&          Footprint(Subset1) <= (29-IgnoreFOVs) ) THEN

         IF (I__ChooseFOV==-1) THEN        ! Select the warmest FOV

            U_FOV=MAXLOC(Radiance(Subset1:Subset2), &
&                    MASK=(Radiance(Subset1:Subset2)<1.0E20_JPRD .AND. &
&                         (MOD(FOV(Subset1:Subset2),4)+1/=I__IgnoredPixel1) &
&                   .AND. (MOD(FOV(Subset1:Subset2),4)+1/=I__IgnoredPixel2) &
&                         ))+Subset1-1

         ELSE IF (I__ChooseFOV==-2) THEN   ! Select the coldest FOV

            U_FOV=MINLOC(Radiance(Subset1:Subset2), &
&                    MASK=(Radiance(Subset1:Subset2)>0.0_JPRD .AND. &
&                         (MOD(FOV(Subset1:Subset2),4)+1/=I__IgnoredPixel1) &
&                   .AND. (MOD(FOV(Subset1:Subset2),4)+1/=I__IgnoredPixel2) &
&                         ))+Subset1-1

         ELSE IF (I__ChooseFOV==-3) THEN   ! Select the most homogeneous FOV

            U_FOV=MINLOC(AVHRR_stddev_ir(Subset1:Subset2), &
&                    MASK=(AVHRR_stddev_ir(Subset1:Subset2)>0.0_JPRD .AND. &
&                         (MOD(FOV(Subset1:Subset2),4)+1/=I__IgnoredPixel1) &
&                   .AND. (MOD(FOV(Subset1:Subset2),4)+1/=I__IgnoredPixel2) &
&                         ))+Subset1-1

         ELSE IF (I__ChooseFOV==0) THEN

            JFOV=5-MOD(Scanline(Subset1),4)
            IF (JFOV==5) JFOV=1

            U_FOV=Subset1+JFOV-MOD(FOV(Subset1),4)-1
            IF (U_FOV(1)<Subset1 .OR. U_FOV(1)>Subset2) U_FOV=0

         ELSE

            U_FOV=Subset1+I__ChooseFOV-MOD(FOV(Subset1),4)-1
            IF (U_FOV(1)<Subset1 .OR. U_FOV(1)>Subset2) U_FOV=0

         ENDIF

!        Check that the chosen FOV is within expected bounds

         IF (U_FOV(1)<Subset1 .OR. U_FOV(1)>Subset2) U_FOV=0


!        Thinning

         IF (U_FOV(1)>0 .AND. MOD( Scanline(U_FOV(1))+FOV(U_FOV(1))/4, &
&                                  I__Thinning_Factor)/=0 ) U_FOV=0


!        Check that the chosen FOV is not flagged useless earlier

         IF (U_FOV(1)>0) THEN

            IF ( L__Useful(U_FOV(1))) THEN
               Num_Found=Num_Found+1
               UsedFOVs(Num_Found)=U_FOV(1)
            ELSE
               U_FOV=0
            ENDIF

         ENDIF

      ENDIF


!     Pick up selected channels and some additional information from the
!     chosen FOV to be copied to the output array

      IF (U_FOV(1)>0) THEN

         Input_Subset => VALUES( (UsedFOVs(Num_Found)-1)*KEL+1 : &
&                                 UsedFOVs(Num_Found)*KEL )
         Output_Subset(:) = 0.0
         Output_Subset(1:57) = Input_Subset(1:57)
         DO IChan = 1, I__number_of_channels
            Index_In  = 58+(I__Channels(Ichan)-1)*2
            Index_Out = 58+(Ichan-1)*2
            Output_Subset(Index_Out:Index_Out+1) = &
&              Input_Subset(Index_In:Index_In+1)
         END DO
         Output_Subset(Index_Out+2:Index_Out+234) = Input_Subset(17458:17690)

         DO I=1,Index_Out+234
            XVALUES((Num_Found-1)*KEL+I)=Output_Subset(I)
         ENDDO

         Num_Out = Num_Out + 1

      ENDIF

      Num_In = Num_In + Subsets_in_Footprint

      Subsets_to_Process=Subsets_to_Process-Subsets_in_Footprint
      Subset1=Subset2+1


!     If output array is full or if all data has been processed,
!     proceed to writing out a BUFR message

      IF ( (Num_Found==Number_of_Subsets_Nominal .OR. (IRET==-1 .AND. &
&            Subsets_to_Process==0 .AND. Subsets_in_Queue==0) ) .AND. &
&            Num_Found>0) THEN

!        Update other bufr values for writing the output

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

         CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                      KTDLEN_Out,KTDLST_Out(1:KTDLEN_Out),&
                      IWLEN,KDATA,KEL,&
                      KVALS,XVALUES,CVALS,KBUFL,KBUFR,KERR)
         IF(KERR>0) CALL EXIT(2)
         CALL PBWRITE(OUNIT,KBUFR,KBUFL*4,KRET)

         XVALUES(:)=0.0
         Num_Found=0

      ENDIF


!     If there are less than four subsets left un-processed, move remaining
!     subsets to beginning of the VALUES array and complete the array from
!     next BUFR message.

      IF (Subsets_to_Process<4 .AND. IRET/=-1) THEN

!        Move un-processed subsets to beginning of VALUES array

         DO I=1,Subsets_to_Process
	    Values((I-1)*KEL+1:I*KEL) = &
&              Values((Subset2+I-1)*KEL+1:(Subset2+I)*KEL)
         ENDDO
         Subset1=1


!        Copy as many as possible subsets from VALUES2 to VALUES array

         I__Copied=0
         DO I=Subsets_to_Process+1, Subsets_to_Process+Subsets_in_Queue
            IF (I>Number_of_Subsets_Nominal) EXIT
            Values((I-1)*KEL+1:I*KEL) = &
&              Values2((First_in_Queue+I-Subsets_to_Process-2)*KEL+1: &
&                       (First_in_Queue+I-Subsets_to_Process-1)*KEL)
            I__Copied=I__Copied+1
         ENDDO
         First_in_Queue=First_in_Queue+I__Copied


         Subsets_to_Process=Subsets_to_Process+I__Copied
         Subsets_in_Queue=Subsets_in_Queue-I__Copied


!        If there are no subsets in queue, read next BUFR message into
!        VALUES2 array

         IF (Subsets_in_Queue==0 .AND. IRET/=-1) THEN

            KBUFL=0
            IRET=0
            KERR=1
            IERR=1

            CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 

            DO WHILE (IRET/=-1 .AND. (KERR/=0 .OR. IERR/=0) )

               Num_Msgs=Num_Msgs+1
               CALL BUS012(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KERR)

               IF (KERR /= 0) THEN
                  WRITE(*,*) 'Error in BUS012: ',KERR
                  WRITE(*,*) 'BUFR MESSAGE NUMBER ',Num_Msgs,' CORRUPTED.'
                  KERR=0
                  IRET=0
                  CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
                  CYCLE
               ENDIF

               IF (Number_of_Subsets > Number_of_Subsets_Nominal) THEN
                  WRITE(0,*) 'Too many subsets in BUFR message number ', &
&                            Num_Msgs
                  WRITE(0,*) 'Message will be skipped'
                  CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
                  CYCLE
               ENDIF

               CALL BUFREX(KBUFL,KBUFF,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
&                          KEL,CNAMES,CUNITS,KVALS,VALUES2,CVALS,IERR)

               IF (IERR /= 0) THEN
                  WRITE (*,*) 'Error in BUFREX: ',IERR
                  WRITE (*,*) 'BUFR MESSAGE NUMBER ',Num_Msgs,' CANNOT BE READ.'
                  WRITE(0,*) 'Message will be skipped'
                  CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET) 
                  CYCLE
               ENDIF


!*             RETRIEVE DESCRIPTORS

               CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR)
               IF(KERR /= 0) CALL BEXIT(2)

               Subsets_in_Queue=Number_of_Subsets

               First_in_Queue=1

               IF (Subsets_to_Process<4*(Number_of_Subsets_Nominal/4)) THEN


!                 Move as many as possible subsets from new VALUES2 array
!                 to VALUES

                  I__Copied=0
                  DO I=Subsets_to_Process+1,Subsets_to_Process+Subsets_in_Queue
                     IF (I>Number_of_Subsets_Nominal) EXIT

                     Values((I-1)*KEL+1:I*KEL) = &
&                    Values2((First_in_Queue+I-Subsets_to_Process-2)*KEL+1: &
&                               (First_in_Queue+I-Subsets_to_Process-1)*KEL)

                     I__Copied=I__Copied+1
                  ENDDO
                  First_in_Queue=First_in_Queue+I__Copied


                  Subsets_to_Process=Subsets_to_Process+I__Copied
                  Subsets_in_Queue=Subsets_in_Queue-I__Copied

               ENDIF

            ENDDO

         ENDIF

      ENDIF

      IF ((Subset1+Subsets_to_Process-1)<Number_of_Subsets_Nominal) THEN
         VALUES((Subset1+Subsets_to_Process-1)*KEL+1:JWORK)=0.0
      ENDIF

   END DO Outerloop

   WRITE(*,*) 'Number of subsets in: ',Num_In
   WRITE(*,*) 'Number with QC Flag Set : ',Num_QC
   WRITE(*,*) 'Number with non-positive radiances in 1st 6000 channels'
   WRITE(*,*) ' (should be zero if QC flag is being enforced : ',Num_Zero
   WRITE(*,*) 'Number of subsets out',Num_Out
   WRITE(*,*) 'End of pre-screening'

   CALL PBCLOSE(IUNIT,IRET)
   CALL PBCLOSE(OUNIT,IRET)

END PROGRAM BUFR_SCREEN
