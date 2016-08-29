      PROGRAM BUFR_SCREEN_WINDSAT_1d
   
!===============================================================================
!     BUFR_SCREEN_WINDSAT_1d
!
!     PURPOSE.
!     --------
!     Pre-screen input Coriolis-Windsat satellite data 
!
!     METHOD
!     ------
!     Decode input bufr file - screen/thin data and output bufr file.
!     Involves the following steps:
!
!     (1) Open input/output BUFR files, and read in thinning parameters
!         from calling script.
!     (2) Get BUFR message from input file (Call PBBUFR).
!     (3) Read BUFR message sections 0,1,2 to get size of values array etc.
!         (Call BUS012)
!     (4) Expand BUFR message to get values array (Call BUFREX).
!     (5) Get parameters of BUFR message in preparation for encoding 
!         updated values array (Call BUSEL).
!     (6) Perform QC checks (on Tb's, lands sea, lat.lon/thinning)
!     (7) Encode new values array (Call BUFREN)
!     (8) Write BUFR message (Call PBWRITE)
!     (9) Close files (call PBCLOSE) and end program.
!                           
!     EXTERNALS.
!     ----------
!
!         CALL BUSEL
!         CALL BUFREX
!         CALL BUFREN
!         CALL PBOPEN
!         CALL PBWRITE
!         CALL PBBUFR
!         CALL BUS012
!         CALL PBCLOSE
!         CALL BUFREN
!
!     MODS
!     ----     
! 
!     10-Feb-2009   W. Bell       First version. Based on AMSR-E equivalent. 
!     03-Aug-2010   W. Bell       Screen out backward scans.
!
!===============================================================================
!2345678901234567890123456789012345678901234567890123456789012345678901234567890
!===============================================================================

      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE BUFR_MODULE

      IMPLICIT NONE

!=====Declarations==============================================================
      
      ! scalar integers    
      
      INTEGER (KIND=JPIM) :: I_LINE_THIN  ! line thinning interval. INPUT.
      INTEGER (KIND=JPIM) :: I_FOV_THIN   ! fov thinning interval. INPUT.
      INTEGER (KIND=JPIM) :: IUNIT        ! input unit no. for input BUFR data 
      INTEGER (KIND=JPIM) :: IOUNIT       ! output unit no.for output BUFR(.psc)
      INTEGER (KIND=JPIM) :: I_MESSAGE    ! counter for bufr messages read.
      INTEGER (KIND=JPIM) :: I_SUBSET     ! counter for VALID BUFR messages.
      INTEGER (KIND=JPIM) :: J_SUBSET     ! omitted sets counter(no valid obs)
      INTEGER (KIND=JPIM) :: IEL          ! max. num elementes in vlaues array
      INTEGER (KIND=JPIM) :: IK           ! LoopOverObs counter
      INTEGER (KIND=JPIM) :: IRET         ! return code (BUFR file open/close)
      INTEGER (KIND=JPIM) :: IERR         ! return code  (BUFR message EXpand)
      INTEGER (KIND=JPIM) :: JERR         ! return code (BUFR message decodes)
      INTEGER (KIND=JPIM) :: KDLEN        ! dim of KDATA (expansion params)
      INTEGER (KIND=JPIM) :: IFOV         ! field of view index (for thinning)
      INTEGER (KIND=JPIM) :: ISCAN        ! scan number index (for thinning)
      INTEGER (KIND=JPIM) :: ISCAN_TYPE   ! fwd(1)/ bkwd(0) index (for thinning)
      INTEGER (KIND=JPIM) :: ISFC         ! surface type (not used  - ****)
      INTEGER (KIND=JPIM) :: ISAT         ! satellite platform id (Coriolis=283)
      INTEGER (KIND=JPIM) :: ISENS        ! satellite sensor ID
      INTEGER (KIND=JPIM) :: IOFF         ! offset in values array
      INTEGER (KIND=JPIM) :: IHOUR        ! hour of observation (not used)
      INTEGER (KIND=JPIM) :: I_IN         ! index in values array
      INTEGER (KIND=JPIM) :: I_OUT        ! index in values array
      INTEGER (KIND=JPIM) :: MaxLen_Values ! maximum length of values array
      
      ! scalar reals
      
      REAL    (KIND=JPRB) :: ZLAT         ! latitude (used for screening)     
      REAL    (KIND=JPRB) :: ZLON         ! longitude ( "               )
          
      ! vector reals
      
      REAL    (KIND=JPRB), DIMENSION (KVALS)  :: ZVALUES (KVALS) 
                                           ! values array  
      
      ! logicals
           
      LOGICAL             :: LREJECT       ! reject ob if screening failed
      
!=====End of Declarations========================================================  
    

!*  set parameters for pre-screening

      CALL BUFR_ALLOC
      IUNIT  = 1          ! BUFR input file unit no.
      IOUNIT = 2          ! BUFR output file unit no.

      I_LINE_THIN = 5     ! Default line thining.
      I_FOV_THIN  = 5     ! Default fov thining.
      
      KDLEN = 3           ! Dimension of KDATA.

!===============================================================================
! 1.0 I_LINE_THIN and I_FOV_THIN passed as input to 
! bufr_screen_windsat_1d from calling script.  Currently set to 3,3 for windsat.
! Open input/output BUFR files.
!===============================================================================
      
      READ (5,*) I_LINE_THIN, I_FOV_THIN

!* open file containing original bufr data and output file.

      IRET = 0 
      CALL PBOPEN (IOUNIT,'windsat_bufr.psc', 'W',IRET)
      CALL PBOPEN (IUNIT ,'windsat_bufr.full','R',IRET)

      IF(IRET == -1) STOP 'OPEN FAILED'
      IF(IRET == -2) STOP 'Invalid file name'
      IF(IRET == -3) STOP 'Invalid open mode specified'
      
      I_MESSAGE = 0
      J_SUBSET  = 0
      IRET      = 0
      
 LoopBufrMessages:     DO WHILE (IRET /= -1) 

          KBUFL = 0
 
 !==============================================================================
 ! 2.0 Call PBBUFR to get BUFR message from file.
 ! WB Note: KBUFF is used from module BUFR_MODULE and is 
 ! currently dimensioned to be 5000000.  This could be reduced for windsat.
 ! =============================================================================
          
      CALL PBBUFR(IUNIT,   &   ! in : unit number of BUFR file.
       &          KBUFF,   &   ! in : array to hold BUFR data. 
       &          JBYTE,   &   ! in : size of KBUFF in bytes.
       &          KBUFL,   &   ! out: size of BUFR message read.
       &          IRET)        ! out: 0=OK,-1=EOF,-3=KBUFF too small.

  
      CheckforBUFRMessage:     IF (IRET == 0) THEN

!* expand bufr message

              JERR = 0

!===============================================================================
! 3.0 Call BUS012 (BUFR sections 0,1 and 2) to get header information.
! Note: MaxLen_Values is set to 200 (obs) * 100 (elements)
! At time of writing max number of windsat obs per message will be 80 (forward
! fovs) + 40 (aft fovs) = 120 and num elements ~70.
! so 200*100 should allow for some extensions without taking up too much
! memory. Previous code used 'JWORK' from BUFR_MODULE (= 4 000 000)
!===============================================================================

MaxLen_Values = 20000

      CALL BUS012(KBUFL,   &  ! in : length of BUFR message
      &           KBUFF,   &  ! in : array with BUFR message
      &           KSUP,    &  ! out: supplementary info (see BUS012 hdr)
      &           KSEC0,   &  ! out: Section 0 info     (       "      )
      &           KSEC1,   &  ! out: Section 1 info     (       "      )
      &           KSEC2,   &  ! out: Section 2 info     (       "      )
      &           JERR)       ! out: 

              I_MESSAGE = I_MESSAGE + 1
              
     CheckNoBUFRErrors:        IF (JERR == 0) THEN
                 IF (KSUP(6) > 1) THEN           ! KSUP(6) is num_obs in values
!                     IEL = JWORK / KSUP (6)
                      IEL =  MaxLen_Values/ KSUP (6)
                 ELSE 
                     IEL = KELEM
                 ENDIF
!===============================================================================
 ! 4.0 Call BUFREX to EXpand BUFR message
 !==============================================================================
                      
 
      CALL BUFREX  (KBUFL,   &  ! in : bufr message length.
      &             KBUFF,   &  ! in : integer array containing BUFR message.
      &             KSUP,    &  ! out: integer array of supplementary info.
      &             KSEC0,   &  ! out: section 0 info (see BUFREX hdr)
      &             KSEC1,   &  ! out: Section 1 info (      "       )
      &             KSEC2,   &  ! out: Section 2 info (      "       )
      &             KSEC3,   &  ! out: Section 3 info (      "       )
      &             KSEC4,   &  ! out: Section 4 info (      "       )
      &             IEL,     &  ! in : (Max) num. elements in values array.
      &             CNAMES,  &  ! out: char. array (KVALS) of element. names.
      &             CUNITS,  &  ! out: char. array (KVALS) of element. units.
      &             KVALS,   &  ! in : number of obs in the BUFR message.
      &             VALUES,  &  ! out: values array containing data values.
      &             CVALS,   &  ! out: char. array (KVALS).
      &             IERR)       ! out: returned error code.


!===============================================================================
! 5.0 Call BUSEL to decode element descriptors. Not clear where the input comes 
! from???
!===============================================================================
 

      CALL BUSEL (KTDLEN,    & ! out : number of sect 3 data descriptors
      &           KTDLST,    & ! out : array of Sect 3 descriptor codes
      &           KTDEXL,    & ! out : number of elements in expanded list
      &           KTDEXP,    & ! out : array of expanded descriptor codes
      &           JERR)        ! out : error codes

                             
                 IF (JERR /= 0) CALL EXIT (2)

                 I_SUBSET = 0

        LoopOverObs:     DO IK = 1, KSUP (6)
		    
        IOFF = (IK-1)*IEL
		 	 
                    ISAT  = VALUES (IOFF+ 1)
                    ISENS = VALUES (IOFF+ 2)
                    IHOUR = VALUES (IOFF+ 6)
                    IFOV  = VALUES (IOFF+13)            ! scan position

! Fix for too large values of VALUES
                      IF(VALUES (IOFF+12) > 1.0E9_JPRB)THEN
                        write(0,*)'Scanline number missing in bufr file:',VALUES (IOFF+12), I_MESSAGE, IK
                        ISCAN=-99999_JPRB
                      ELSE
                        ISCAN = VALUES (IOFF+12)            ! scan line
                      ENDIF

                    ISCAN_TYPE = VALUES (IOFF+16)       ! forward(1)/backward(0)
      
                    ZLAT  = BUFR_ROUND(VALUES (IOFF+9))
                    ZLON  = BUFR_ROUND(VALUES (IOFF+10))


!===============================================================================
! 6.0 QC checks:
! for initial implementation use simple screening, however longer term
! we may need to implement checks on warm and cold load cal flags. 
!===============================================================================

!===============================================================================
! 6.1 QC Check 1: Are brightness temperatures in the range 0-350 K ?
! 0 because I'm not sure what the 3rd and 4th Stokes vectors will look like.
!===============================================================================


Check_TBS:       IF( ANY( VALUES(IOFF+44:IOFF+62:2) > 350.0 .OR.  &
                 &        VALUES(IOFF+44:IOFF+62:2) <  -20.0 ) ) THEN
                  LREJECT=.TRUE.
                  PRINT*, 'Bad Windsat radiance(s):',VALUES(IOFF+35:IOFF+62)
               
                ELSE
               
                  LREJECT=.FALSE.
               
                END IF Check_TBS

!===============================================================================
! 6.2 QC check 2: Are lats and longs in the range (-90 to 90) and (-180 to 180)?
!     (& perform scan lone and fov thinning) . Use forward scans (fovs 1-80)only 
!     using backward causes problems in all-sky superobbing
!===============================================================================


                  
Check_validity:  IF (ZLAT  <=  90.0  .AND. ZLAT  >=  -90.0 .AND. &
                &   ZLON  <= 180.0  .AND. ZLON  >= -180.0 .AND. &
                &   ISCAN /= -99999_JPRB .AND. &
                &   MOD (ISCAN,I_LINE_THIN) == 0          .AND. &
                &   MOD (IFOV ,I_FOV_THIN ) == 0          .AND. &
                &   ISCAN_TYPE == 1                       .AND. &
                &   .NOT. LREJECT  ) THEN   

              ! Copy this observation into the output message. Testing showed 
              ! that the copying of the mostly empty and very large VALUES 
              ! array was by far the slowest part of this code. For speed we 
              ! copy only the part actually containing data elements. 

                    I_IN      = (IK-1)*IEL + 1
                    I_OUT     = I_SUBSET*KTDEXL + 1  
                    ZVALUES (I_OUT : I_OUT+KTDEXL-1) =  &
                     &       VALUES (I_IN : I_IN+KTDEXL-1)                

                    I_SUBSET = I_SUBSET + 1   

                END IF  Check_validity

          END DO LoopOverObs  

   Check_numobs:   IF (I_SUBSET > 0) THEN  ! If num valid obs > 1, then ...
         
         KSEC3 (3) = I_SUBSET ! Set this number of obs in values array

!===============================================================================
! Set KSEC1(6)= 12: this defines data type as 1D/4D rain
! commented out for testing. Existing buf2cmat_new.F90 maps bufr type/subtype
! (12/156) to codetype/obstype (215/7) to send down rainy 4D path.  Should not 
! be necessary to reset BUFR type from 3->12 :  add IF block in bufr2cmat_new
! to map (3/156) to (215/7).  Also setting bufr type to 12  causes problems in 
! feedback/mergeback.
!===============================================================================

!		   KSEC1 (6) = 12  ! for 1d-var path

!===============================================================================
! 7.0 Call BUFREN to encode new values array in bufr message
!===============================================================================

       CALL BUFREN  (KSEC0,  &  ! in : Section 0 (see BUFREN hdr)
       &             KSEC1,  &  ! in : Section 1 (    "         )
       &             KSEC2,  &  ! in : Section 2 (    "         )
       &             KSEC3,  &  ! in : Section 3 (    "         )
       &             KSEC4,  &  ! in : Section 4 (    "         )
       &             KTDLEN, &  ! in : int. (len. of Sect. 3 descr. array)
       &             KTDLST, &  ! in : int. array (KTDLEN) with descriptors
       &             KDLEN,  &  ! in : int. (len of KDATA)
       &             KDATA,  &  ! in : data required for expansion
       &             KTDEXL, &  ! in : num of elements in values array
       &             KVALS,  &  ! in : dimension of vlaues array
       &             ZVALUES, & ! in : real array of values
       &             CVALS,  &  ! in : char.*80 array
       &             KBUFL, &   ! out : len of BUFR message
       &             KBUFR, &   ! out : bufr message
       &             JERR)      ! out : return code

                   
!===============================================================================
! 8.0 Call PBWRITE to write BUFR message
!===============================================================================                   
                   
                    
       CALL PBWRITE (IOUNIT, KBUFR, KBUFL*4, IRET)
		
    
    ELSE    ! else if valid obs <1 then increment omitted sets counter
	    
     J_SUBSET = J_SUBSET + 1
  
    END IF Check_numobs
    
             ELSE
          
                WRITE (*,*) 'Error in BUS012: ', JERR
                WRITE (*,*) 'BUFR message number ', I_MESSAGE, ' corrupted'
          
             END IF CheckNoBUFRErrors
          
          END IF CheckforBUFRMessage
      
    END DO LoopBufrMessages
      WRITE (*,*) 'End of Windsat pre-screening:', I_MESSAGE,  &
      &           '. Omitted sets: ', J_SUBSET

!===============================================================================
! 9.0 Call PBCLOSE to close input and output files and stop
!===============================================================================      


      CALL PBCLOSE(IUNIT ,IRET)
      CALL PBCLOSE(IOUNIT,IRET)
     
      STOP
      
      END PROGRAM BUFR_SCREEN_WINDSAT_1d
