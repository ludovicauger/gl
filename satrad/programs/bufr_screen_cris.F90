PROGRAM BUFR_SCREEN_CRIS

   USE PARKIND1  ,ONLY : JPIM     ,JPRD
   USE BUFR_MODULE ,ONLY : RVIND

   IMPLICIT NONE

!**** *BUFR*
!
!  PURPOSE
!  -------
!  Pre-screen input CRIS 1c satellite data
!
!  METHOD
!  ------
!  Decode input BUFR file - screen/thin data and recode output BUFR file
!
!  EXTERNALS
!  ---------
!
!  CALL PBOPEN
!  CALL PBCLOSE
!  CALL PBBUFR
!  CALL PBWRITE
!  CALL BUS012
!  CALL BUFREX
!  CALL BUFREN
!  CALL BUSEL
!  CALL BEXIT
!  CALL ABOR1
!
!  AUTHOR
!  ------
!  Reima Eresmaa    *ECMWF*       31/12/2013
!
!  MODIFICATIONS
!  -------------
!  NONE

   INTEGER(KIND=JPIM), PARAMETER ::     &
                         JSUP =      9, &
                         JSEC0=      3, &
                         JSEC1=     40, &
                         JSEC2=   4096, &
                         JSEC3=      4, &
                         JSEC4=      2, &
                         JBUFL=5000000, &
                         JBYTE= 160000, &
                         KELEM=  40000, &
                         KVALS=1024000, &
                         KDLEN=      3

   INTEGER(KIND=JPIM) :: KBUFF(JBUFL)
   INTEGER(KIND=JPIM) :: KBUFR(JBUFL)
   INTEGER(KIND=JPIM),TARGET :: KSUP(JSUP)  ,KSEC0(JSEC0),KSEC1(JSEC1)
   INTEGER(KIND=JPIM),TARGET :: KSEC2(JSEC2),KSEC3(JSEC3),KSEC4(JSEC4)

   REAL(KIND=JPRD) :: VALUES(KVALS),VALUES2(KVALS),XVALUES(KVALS)

   INTEGER(KIND=JPIM) :: KTDLST(KELEM),KTDEXP(KELEM),KRQ(KELEM)
   INTEGER(KIND=JPIM) :: KDATA(KDLEN),KBOXR(KVALS)
   INTEGER(KIND=JPIM) :: ICHAN

   INTEGER(KIND=JPIM) :: IUNIT, OUNIT, IRET, IERR, KBUFL, KERR, KEL, KTDLEN, KTDEXL
   INTEGER(KIND=JPIM) :: IWLEN, KRET, I

   CHARACTER(LEN=64) :: CNAMES(KELEM)
   CHARACTER(LEN=24) :: CUNITS(KELEM)
   CHARACTER(LEN=80) :: CVALS(KVALS)

   INTEGER(KIND=JPIM), PARAMETER :: Max_Subsets = KVALS/KELEM
   INTEGER(KIND=JPIM), PARAMETER :: MaxChans=1305
   INTEGER(KIND=JPIM), PARAMETER :: N__Pixels=9

   INTEGER(KIND=JPIM),POINTER :: Number_of_Subsets
   INTEGER(KIND=JPIM),POINTER :: Number_of_Subsets3
   INTEGER(KIND=JPIM) :: Number_of_Subsets_Target

   REAL(KIND=JPRD) :: Input_Subset(KELEM)
   REAL(KIND=JPRD) :: Radiance(Max_Subsets)
   REAL(KIND=JPRD) :: Radiance_FOR_Mean, Radiance_FOR_Sdev
   REAL(KIND=JPRD) :: Latitude, Longitude, Zenith_Angle

   INTEGER(KIND=JPIM) :: UsedFOVs(Max_Subsets), U_FOV(1), &
&                        FOVTAB(Max_Subsets), FORTAB(Max_Subsets)

   INTEGER(KIND=JPIM) :: Num_Msgs, Num_Found, Num_In, Num_Out
   INTEGER(KIND=JPIM) :: I__ChooseFOV, I__IgnoreFOVs
   INTEGER(KIND=JPIM) :: WindowChannels(10)

   INTEGER(KIND=JPIM) :: Scanline(Max_Subsets), FOR(Max_Subsets), &
&                        FOV(Max_Subsets)
   INTEGER(KIND=JPIM) :: BUFR_Channels_Mask(MaxChans)
   INTEGER(KIND=JPIM) :: Subsets_to_Process, Subsets_in_Queue, I__Copied
   INTEGER(KIND=JPIM) :: Subset1, Subset2, Subsets_in_FOR
   INTEGER(KIND=JPIM) :: First_in_Queue, I_Useful_Count
   INTEGER(KIND=JPIM) :: N__Count_Per_Pixel(N__Pixels)

   LOGICAL :: L__Useful(Max_Subsets), L__IgnoreFOV(N__Pixels)

!     ------------------------------------------------------------------

!* Read input parameters

!  I__ChooseFOV in range [1-9] refers to pixel numbers 1 to 9
!  I__ChooseFOV=-1 will choose the warmest FOV
!  I__ChooseFOV=-2 will choose the coldest FOV

   READ (*,*) I__ChooseFOV, I__IgnoreFOVs
   WRITE(*,*) 'Pre-screening parameters: (I__ChooseFOV, I__IgnoreFOVs) ', &
&             I__ChooseFOV, I__IgnoreFOVs

   IF (I__ChooseFOV>=1 .AND. I__ChooseFOV<=9) THEN
      WRITE(*,*) 'Choosing pixel ', I__ChooseFOV, ' from each Field-of-Regard'
   ELSE IF (I__ChooseFOV==-1) THEN
      WRITE(*,*) 'Choosing the warmest pixel from each Field-of-Regard'
   ELSE IF (I__ChooseFOV==-2) THEN
      WRITE(*,*) 'Choosing the coldest pixel from each Field-of-Regard'
   ELSE
      WRITE(*,*) 'Option not implemented: I__ChooseFOV=', I__ChooseFOV
      WRITE(*,*) 'As a default, middle pixel (pixel 5) will be chosen ' // &
&                'from each Field-of-Regard'
      I__ChooseFOV=5
   ENDIF

   L__IgnoreFOV(:)=.FALSE.

   DO WHILE (I__IgnoreFOVs>0)
     I=MOD(I__IgnoreFOVs,10)
     IF (I>0 .AND. I<=N__Pixels) THEN
       WRITE(*,*) 'Ignoring pixel ', I
       L__IgnoreFOV(I)=.TRUE.
     ENDIF
     I__IgnoreFOVs=I__IgnoreFOVs/10
   ENDDO


   IUNIT=1
   OUNIT=2


!* Set some pointers for clarity

   Number_of_Subsets => KSUP(6)
   Number_of_Subsets3 => KSEC3(3)


!* Set BUFR channel mask

   DO I=1,MaxChans
     BUFR_Channels_Mask(I)=57+2*I
   END DO


!* Define window channel list to be used for selection of the warmest
!  (or coldest) FOV

   WindowChannels = (/ 403, 408, 458, 464, 498, 499, 501, 503, 710, 711 /)


!* Initialize variables

   Num_Msgs = 0
   Num_In   = 0
   Num_Out  = 0

   Subsets_to_Process=0  ! Un-processed data that have been read in VALUES
                         ! array earlier

   Subsets_in_Queue=0    ! Data that have not been copied to VALUES array so
                         ! far, but has been read from the input BUFR file

   First_in_Queue=1      ! Array index of the first subset in queue
                         ! for processing

   Subset1=1
   Subset2=1

   FORTAB(:)=0
   FOVTAB(:)=0

   N__Count_Per_Pixel(:)=0_JPIM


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
   Number_of_Subsets_Target=17


!* READ THE FIRST MESSAGE FROM THE INPUT FILE.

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

      KEL=MIN((KVALS/Number_of_Subsets_Target),KELEM)
      VALUES(:)=0.0_JPRD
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
         CALL ABOR1('BUFR_SCREEN_CRIS: Number_of_Subsets3 > Max_Subsets: ' &
&                   // ' Increase Max_Subsets')
      ENDIF

   ENDDO

   Subsets_to_Process=Number_of_Subsets

   XVALUES(:) = 0.0  ! Output array
   Num_Found  = 0    ! Number of output subsets in the loop


!  Process subsets from one field-of-regard (FOR) at a time

   Outerloop: DO WHILE (IRET/=-1 .OR. Subsets_to_Process>0)

      FORTAB(:)=0
      FOVTAB(:)=0

      FORTAB(1:Max_Subsets) = &
&        NINT(VALUES(22:(Max_Subsets-1)*KEL+22:KEL))

      FOVTAB(1:Max_Subsets) = &
&        NINT(VALUES(23:(Max_Subsets-1)*KEL+23:KEL))

      Subset2=Subset1

      DO WHILE (((Subset2+1)<=Max_Subsets) .AND. &
&        FORTAB(Subset2+1)==FORTAB(Subset1))
         Subset2=Subset2+1
      ENDDO

      Subsets_in_FOR=Subset2-Subset1+1

      Radiance(Subset1:Subset2)=0.0
      Radiance_FOR_Mean=0.0
      Radiance_FOR_Sdev=0.0
      I_Useful_Count=0

      Subsetloop: DO I=Subset1,Subset2

         FOV(I)       = NINT ( Values(KEL*(I-1)+23) )
         Scanline(I)  = NINT ( Values(KEL*(I-1)+21) )
         FOR(I) = NINT ( Values(KEL*(I-1)+22) )
         Latitude     = Values(KEL*(I-1)+14)
         Longitude    = Values(KEL*(I-1)+15)
         Zenith_Angle = Values(KEL*(I-1)+16)

         L__Useful(I) = .TRUE.    ! Default

         IF (L__IgnoreFOV(FOV(I))) L__Useful(I)=.FALSE.

         IF ( ABS(Latitude)>90.0_JPRD) L__Useful(I)=.FALSE.
         IF ( ABS(Longitude)>360.0_JPRD) L__Useful(I)=.FALSE.
         IF ( Zenith_Angle>84.0_JPRD .OR. Zenith_Angle<0.0_JPRD ) L__Useful(I)=.FALSE.

!        Flag useless if at least one non-positive radiance is found in
!        first 1146 channels or if all radiances in the LW band are missing

         IF ( ANY( (VALUES(KEL*(I-1)+BUFR_Channels_Mask(1:1146))) <= 0. ) &
&           .OR. ALL( (VALUES(KEL*(I-1)+BUFR_Channels_Mask(1:713))) &
&            > 1.E20 ) ) THEN
            L__Useful(I) = .FALSE.
         ENDIF

         IF (.NOT. L__Useful(I)) THEN
            Radiance(I)=1.0E21_JPRD
         ELSE IF (I__ChooseFOV==-1) THEN
            Radiance(I) = SUM(Values(KEL*(I-1) + 57 + 2*WindowChannels(:)))
         ELSE IF (I__ChooseFOV==-2) THEN
            Radiance(I) = -SUM(Values(KEL*(I-1) + 57 + 2*WindowChannels(:)))
         ELSE IF (FOV(I)==I__ChooseFOV) THEN
            Radiance(I) = 1.0_JPRD
         ELSE
            Radiance(I) = 0.0_JPRD
         ENDIF

! Missing data values are being used so filter out with RVIND

         IF(Radiance(I) == RVIND)Radiance(I) = 0.0_JPRD

         IF (L__Useful(I)) THEN
           I_Useful_Count=I_Useful_Count+1
           IF(VALUES(KEL*(I-1) + BUFR_Channels_Mask(WindowChannels(1))) /= RVIND)THEN
             Radiance_FOR_Mean=Radiance_FOR_Mean+VALUES(KEL*(I-1) + &
&                            BUFR_Channels_Mask(WindowChannels(1)))
             Radiance_FOR_Sdev=Radiance_FOR_Sdev+VALUES(KEL*(I-1) + &
&                            BUFR_Channels_Mask(WindowChannels(1)))**2
           ENDIF
         ENDIF

      ENDDO Subsetloop

      IF (I_Useful_Count>1) THEN
        Radiance_FOR_Sdev=Radiance_FOR_Sdev-Radiance_FOR_Mean**2/I_Useful_Count
        IF(Radiance_FOR_Sdev >= 0.0_JPRD)THEN
          Radiance_FOR_Sdev=SQRT(Radiance_FOR_Sdev/(I_Useful_Count-1))
        ELSE
          write(0,*)'Bad values for Radiance_FOR_Sdev,Radiance_FOR_Mean',Radiance_FOR_Sdev,Radiance_FOR_Mean
          Radiance_FOR_Sdev=0.0
        ENDIF
      ELSE
         Radiance_FOR_Sdev=0.0
      ENDIF

      IF (I_Useful_Count>0) THEN
         Radiance_FOR_Mean=Radiance_FOR_Mean/I_Useful_Count
      ELSE
         Radiance_FOR_Mean=0.0
      ENDIF

!     Select one FOV from this footprint

      U_FOV=0
      IF (I__ChooseFOV>=-2 .AND. I__ChooseFOV<=9 .AND. I__ChooseFOV/=0) THEN

         U_FOV=MAXLOC(Radiance(Subset1:Subset2), &
&                 MASK=(Radiance(Subset1:Subset2)<1.0E20_JPRD))

      ELSE

         U_FOV=0

      ENDIF
      IF (U_FOV(1)>0) U_FOV(1)=U_FOV(1)+Subset1-1

!     Check that the chosen FOV is not flagged useless earlier

      IF (U_FOV(1)>0) THEN

         Num_Found=Num_Found+1
         UsedFOVs(Num_Found)=U_FOV(1)

      ENDIF


!     Copy the chosen FOV from input to output array

      IF (U_FOV(1)>0) THEN

         Input_Subset(1:KEL) = VALUES( (UsedFOVs(Num_Found)-1)*KEL+1 : &
&                                 UsedFOVs(Num_Found)*KEL )

         DO I=1,KEL
            XVALUES((Num_Found-1)*KEL+I)=Input_Subset(I)
         ENDDO
         XVALUES((Num_Found-1)*KEL+24)=Radiance_FOR_Mean
         XVALUES((Num_Found-1)*KEL+20)=Radiance_FOR_Sdev
         N__Count_Per_Pixel(NINT(XVALUES((Num_Found-1)*KEL+23))) = &
&          N__Count_Per_Pixel(NINT(XVALUES((Num_Found-1)*KEL+23)))+1_JPIM
         Num_Out = Num_Out + 1

      ENDIF

      Num_In = Num_In + Subsets_in_FOR

      Subsets_to_Process=Subsets_to_Process-Subsets_in_FOR
      Subset1=Subset2+1


!     Proceed to writing output message if either output array is full or
!     all input data has been processed.

      IF ( Num_Found>0 .AND. &
&          ( (Num_Found>=Number_of_Subsets_Target-2 .AND. &
&             Number_of_Subsets>1) .OR. &
&            (IRET==-1 .AND. Subsets_to_Process==0 .AND. &
&             Subsets_in_Queue==0) ) ) THEN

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

         DO I=1,KVALS
           IF(XVALUES(I) > 1.0E9_JPRD)THEN
             IF(XVALUES(I) /= RVIND) THEN
                write(0,*)'Strange large values reset to missing data',I,XVALUES(I)
                XVALUES(I)=RVIND
             ENDIF
           ENDIF
         ENDDO

         KSEC3(4) = 192 ! override data compression flag (see COPE-50)
         CALL BUFREN( KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,&
                      KTDLEN,KTDLST,&
                      IWLEN,KDATA,KEL,&
                      KVALS,XVALUES,CVALS,KBUFL,KBUFR,KERR)
         IF(KERR>0) CALL BEXIT(2)
         CALL PBWRITE(OUNIT,KBUFR,KBUFL*4,KRET)

         XVALUES(:)=0.0
         Num_Found=0

      ENDIF


!     If there are less than nine subsets left un-processed, move remaining
!     subsets to beginning of the VALUES array and complete the array from
!     next BUFR message.

      IF (Subsets_to_Process<9 .AND. IRET/=-1) THEN

!        Move un-processed subsets to beginning of VALUES array

         DO I=1,Subsets_to_Process
            Values((I-1)*KEL+1:I*KEL) = &
&              Values((Subset2+I-1)*KEL+1:(Subset2+I)*KEL)
         ENDDO
         Subset1=1


!        Copy as many as possible subsets from VALUES2 to VALUES array

         I__Copied=0
         DO I=Subsets_to_Process+1, Subsets_to_Process+Subsets_in_Queue
            IF (I>Max_Subsets) EXIT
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

               IF (Number_of_Subsets > Max_Subsets) THEN
                  WRITE(0,*) 'Too many subsets in BUFR message number ', &
&                            Num_Msgs
                  WRITE(0,*) 'Message will be skipped'
                  CALL PBBUFR(IUNIT,KBUFF,JBYTE,KBUFL,IRET)
                  CYCLE
               ENDIF

               VALUES2(:)=0.0_JPRD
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

               IF (Subsets_to_Process<9*(Max_Subsets/9)) THEN


!                 Move as many as possible subsets from new VALUES2 array
!                 to VALUES

                  I__Copied=0
                  DO I=Subsets_to_Process+1,Subsets_to_Process+Subsets_in_Queue
                     IF (I>Max_Subsets) EXIT
                     Values((I-1)*KEL+1:I*KEL) = &
&                       Values2((First_in_Queue+I-Subsets_to_Process-2)*KEL+1: &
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

      IF ((Subset1+Subsets_to_Process-1)<Max_Subsets) THEN
         VALUES((Subset1+Subsets_to_Process-1)*KEL+1:KVALS)=0.0
      ENDIF

   END DO Outerloop

   WRITE(*,*) 'Number of subsets in: ',Num_In
   WRITE(*,*) 'Number of subsets out',Num_Out
   WRITE(*,*) 'End of pre-screening'
   WRITE(*,*) 'Counts per pixel: '
   DO I=1,N__Pixels
      WRITE (*,*) I, N__Count_Per_Pixel(I)
   ENDDO

   CALL PBCLOSE(IUNIT,IRET)
   CALL PBCLOSE(OUNIT,IRET)

END PROGRAM BUFR_SCREEN_CRIS
