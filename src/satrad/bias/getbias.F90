SUBROUTINE GETBIAS(ISERIES,ISATID,ISUBTYPE,ISENSOR,KSCPOS,P1DIN,PAV, &
                         PSSV,NMXCH,NDVCH,KDVCH,BCOR,PRED,IFAIL,KCHOFF)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
 
!     ROUTINE.
!     --------
!     GETBIAS

!     PURPOSE.
!     --------
!     ROUTINE CALLED BY ADVAR TO GENERATE BIAS CORRECTIONS TO
!     BE APPLIED TO MEASURED BRIGHTNESS TEMPERATURES             

!     INTERFACE.
!     ----------
!     CALL GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCPOS,P1DIN,PAV,
!     PSSV,NDVCH,KDVCH,BCOR,PRED,IFAIL)

!     INPUT.
!     ------
!     ISERIES  - satellite series index from available list
!     ISATID   - satellite id index from available list
!     ISUBTYPE - satellite subtype index from available list
!     ISENSOR  - satellite sensor index from available list
!     P1DIN    - array of TOVS measurement data             
!     PAV      - model air variables profile
!     PSSV     - model surface skin variables
!     KDVCH    - indices of TOVS channels used in 1DVAR 

!     OUTPUT.
!     -------
!     BCOR    - bias corrections                 
!     KSCPOS  - minibox (scan) number 
!     PRED    - bias predictors  
!     IFAIL   - Error code set to 999 if bad scan angle or bias coeffs
!               or no MSU data

!     EXTERNALS.
!     ----------
!     FUNCTION SCORR(LAT,KCHAN,KSCPOS,ISERIES,ISATID,ISUBTYPE) ! returns scan correction
!     FUNCTION IYMD2CD(YYYYMMDD,IRET)                          ! converts date (to Julian?)
!     SUBROUTINE GETPRED(NX,PAV,PSSV,PRED)                     ! gets bias predictors

!     AUTHOR.
!     -------
!     Tony McNally (Oct 95)
!     Modified to check for non-zero coefficients R.Saunders (Oct 96)
!     Corrected bug in check R. Saunders (Jan 97)
!     Added check for no MSU data (Apr 97)
!     Converted to F90, generalized predictors, B. Harris (Apr 97)
!     Rose Munro (July 97) Modified for multiple satellite series, id's and subtypes
!     Matt Szyndel (March 2005) Added MTSAT, FY-2.
!     Vincent Guidard (March 2008) Write on nulerr are encapsulated using NPRINTLEV

      USE YOMLUN2 , ONLY : NULOUT,NULERR
      USE YOAMSU  , ONLY : MFREQ
      USE YOMCT0  , ONLY : NPRINTLEV

      USE PARAM_1DVAR   
      USE COMIDSAT   
      USE COMBCOR
      USE COMSCOR

!  Dummy Variables
      IMPLICIT NONE


      INTEGER(KIND=JPIM), INTENT(IN)  :: NDVCH, NMXCH
      INTEGER(KIND=JPIM), INTENT(IN)  :: ISERIES,ISATID,ISUBTYPE,ISENSOR
      INTEGER(KIND=JPIM), INTENT(IN)  :: KDVCH(NMXCH),KCHOFF
      INTEGER(KIND=JPIM), INTENT(OUT) :: IFAIL
      INTEGER(KIND=JPIM), INTENT(OUT) :: KSCPOS
      REAL(KIND=JPRB)                 :: P1DIN(132)
      REAL(KIND=JPRB),    INTENT(IN)  :: PAV(JPRTLEV,JPRTAV)
      REAL(KIND=JPRB),    INTENT(IN)  :: PSSV(JPRTSSV)
      REAL(KIND=JPRB),    INTENT(OUT) :: BCOR(NDVCH)
      REAL(KIND=JPRB),    INTENT(OUT) :: PRED(JPRED,1)
      REAL(KIND=JPRB)                 :: DTBSCAN(MFREQ)     

!  External Functions

      INTEGER(KIND=JPIM), EXTERNAL :: IYMD2CD
      REAL(KIND=JPRB),    EXTERNAL :: SCORR

!  Common Blocks


!  Local Variables

      INTEGER(KIND=JPIM) :: IND1(30) = (/1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,&
                              1,2,3,4,5,6,1,2,3,4,5,6/)
      INTEGER(KIND=JPIM) :: IND2(6)  = (/1,2,3,1,2,3/)

      INTEGER(KIND=JPIM) :: ITVYMD, ITVDAT, ISCAN, I1, I2, JCH, IRET
      REAL(KIND=JPRB)    :: BCHECK, LAT,ZTMP,ZTMP1,ZTMP2,ZTMP3
      INTEGER(KIND=JPIM) :: KNPF,I,J,J1,J2
      INTEGER(KIND=JPIM) , SAVE :: IERRC
      LOGICAL :: LLFIRST=.TRUE.


! Start of Routine
! ----------------

      IFAIL=0

! Calculate radiance bias for sounding
! ------------------------------------
      ITVYMD = NINT(P1DIN(2))*10000 + NINT(P1DIN(3))*100&
               + NINT(P1DIN(4))
      ITVDAT = IYMD2CD(ITVYMD,IRET)
      IF (IRET.NE.0 .OR.&
       ABS(IBCDAT(ISERIES,ISATID,ISUBTYPE)-ITVDAT) > 150) THEN

!      IF(IERRC.NE.999)THEN

!       WRITE(NULOUT,*)' BIAS OUT OF DATE ',&
!       'COEFFICIENTS DATE:', IBCYMD(ISERIES,ISATID,ISUBTYPE)
!       WRITE(NULOUT,*) 'DATA DATE:', ITVYMD

!       WRITE(0,*)' BIAS OUT OF DATE ',&
!       'COEFFICIENTS DATE:', IBCYMD(ISERIES,ISATID,ISUBTYPE)
!       WRITE(0,*) 'DATA DATE:', ITVYMD


!      ENDIF

        SELECT CASE(KSERIES(ISERIES))
        CASE (1)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)('TOVS BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' TOVS BIAS FILE DATES PROBLEM')
        CASE (2)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' DMSP BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' DMSP BIAS FILE DATES PROBLEM')
        CASE (3)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' METEO BIAS FILE DATES')
!         IF(IERRC.NE.999)WRITE(0,*)(' METEOSAT BIAS FILE DATES PROB')
        CASE (4)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' GOES BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' GOES BIAS FILE DATES PROB')
        CASE (5)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' GMS BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' GMS BIAS FILE DATES PROB')
        CASE (6)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' FY-2 BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' FY-2 BIAS FILE DATES PROB')
        CASE (9)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' EOS BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' EOS BIAS FILE DATES PROB')
        CASE (10)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' METOP BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' METOP BIAS FILE DATES PROB')
        CASE (15)
!         IF(IERRC.NE.999)WRITE(NULOUT,*)(' MTSAT BIAS FILE DATES ')
!         IF(IERRC.NE.999)WRITE(0,*)(' MTSAT BIAS FILE DATES PROB')
        CASE DEFAULT
          IF(IERRC.NE.999)WRITE(NULOUT,*)('UNKNOWN BIAS FILE ')
          IF(IERRC.NE.999)WRITE(0,*)('UNKNOWN BIAS FILE DATES ')
        END SELECT
          IERRC=999

      ENDIF

!  Get scan position

      KSCPOS = 0
      ISCAN = INT(P1DIN(13))

      SELECT CASE(KSERIES(ISERIES))
      CASE (1,10)
        IF (KSUBTYPE(ISERIES,ISUBTYPE) == 3) THEN  ! level-1c
          ISCAN = NINT(P1DIN(13))
          KSCPOS = ISCAN
          ! IF ((ISCAN > 90) .OR. (ISCAN < 1)) THEN
          IF ((ISCAN > 120) .OR. (ISCAN < 1)) THEN ! VG push the limits for IASI
            WRITE(NULOUT,*)&
            'UNRECOGNIZED LEVEL-1C SCAN POSITION: ISCAN ', ISCAN
            CALL ABOR1('TOVCODE: LEVEL-1C SCAN PROBLEM')
          ENDIF
        ELSE IF (KSUBTYPE(ISERIES,ISUBTYPE) == 2) THEN  ! RTOVS
          ISCAN = MOD(ISCAN,100)
          IF ((ISCAN > 56) .OR. (ISCAN < 1)) THEN
            WRITE(NULOUT,*)&
            'UNRECOGNIZED SCAN POSITION: ISCAN ', ISCAN
            IFAIL = 999
            RETURN
          ENDIF
          ISCAN = MAX(2,ISCAN)
          ISCAN = MIN(55,ISCAN)
          KSCPOS = 1 + (ISCAN-2)/3
        ELSE
          I1 = MOD(ISCAN,1000)/10
          IF ((I1 < 1) .OR. (I1 > 30)) THEN
            WRITE(NULOUT,*) ' UNRECOGNIZED SCAN POSITION:'
            IFAIL = 999
            RETURN
          ENDIF
          I1 = IND1(I1)
          I2 = MOD(ISCAN,10)
          IF ((I2 < 1) .OR. (I2 > 6)) THEN
            WRITE(NULOUT,*) ' UNRECOGNIZED SCAN POSITION:'
            IFAIL = 999
            RETURN
          ENDIF
          I2 = IND2(I2)
          KSCPOS = (I1-1)*3 + I2
          IF ((KSCPOS < 1) .OR. (KSCPOS > 18)) THEN
            WRITE(NULOUT,*) ' UNRECOGNIZED SCAN POSITION:', KSCPOS
            IFAIL = 999
            RETURN
          ENDIF
        ENDIF
      CASE (2)
       KSCPOS = INT(P1DIN(13))  
      CASE (9)
         KSCPOS = INT(P1DIN(13))   !for NASA data
         IF (ISENSOR == 11) THEN
             IF ((KSCPOS > 90) .OR. (KSCPOS < 1)) THEN
                  WRITE(NULOUT,*) 'UNRECOGNIZED LEVEL-1C SCAN POSITION: KSCPOS ',KSCPOS 
                  CALL ABOR1('NASA AIRS: LEVEL-1C SCAN PROBLEM')
             ENDIF
         ELSEIF (ISENSOR == 17) THEN
             IF ((KSCPOS > 242) .OR. (KSCPOS < 1)) THEN
                  WRITE(NULOUT,*) 'UNRECOGNIZED LEVEL-1C SCAN POSITION: KSCPOS ',KSCPOS 
                  CALL ABOR1('NASA AMSRE: LEVEL-1C SCAN PROBLEM')
             ENDIF
         ELSE
	 	 KSCPOS = 999	 
         ENDIF
      CASE DEFAULT 
        KSCPOS = 999
      END SELECT

      LAT = P1DIN(8)          ! Latitude for scan band correction

!  Calculate bias correction

      BCOR(:) = 0.0      
      BCHECK  = 0.0
      PRED(:,:) = 0.0

      SELECT CASE(KSERIES(ISERIES))
      CASE (2)
        
        IF (ISENSOR == 10) THEN
          BCOR (:)   = 0.0_JPRB
          PRED (:,:) = 0.0_JPRB
        ELSE

!  dmsp pred in p1din

          DO  I=1,4
            PRED(I,1)=P1DIN(13+I)
          ENDDO

          DO JCH=1+KCHOFF, NDVCH+KCHOFF
            ZTMP1 =0.
            DO J=1,NX(ISERIES,ISATID,ISUBTYPE)
              IF(.NOT.BCCOEF(KDVCH(JCH),J)%MSETUPBCC == JPSETUPB) THEN
                ZTMP=0.
                IF (NPRINTLEV >= 1) THEN
                  WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED', &
                     'FOR the channel', KDVCH(JCH),&
                     'FOR the bias predictor',J,&
                     'FOR the number of satellite series ', ISERIES,&
                     'FOR the number of satellite used by this serie ',ISATID,&
                     'and FOR number of subtypes used by this serie ',ISUBTYPE
                ENDIF
              ELSE
                ZTMP=BCCOEF(KDVCH(JCH),J)%DATACO(ISERIES,ISATID,ISUBTYPE)
              ENDIF
              ZTMP1 = ZTMP1 + ZTMP*PRED(J,1)
            ENDDO
            IF(.NOT.BCCOEF(KDVCH(JCH),&
                NX(ISERIES,ISATID,ISUBTYPE)+1)%MSETUPBCC == JPSETUPB) THEN
                ZTMP2=0.
                IF (NPRINTLEV >= 1) THEN
                  WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED', &
                     'FOR the channel', KDVCH(JCH),&
                     'FOR the bias predictor',NX(ISERIES,ISATID,ISUBTYPE)+1,&
                     'FOR the number of satellite series ', ISERIES,&
                     'FOR the number of satellite used by this series ',ISATID,&
                     'and FOR number of subtypes used by this series ',ISUBTYPE
                ENDIF 
            ELSE
                ZTMP2=BCCOEF(KDVCH(JCH),NX(ISERIES,ISATID,ISUBTYPE)+1)&
                  %DATACO(ISERIES,ISATID,ISUBTYPE)
            ENDIF
            ZTMP3=SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE)
            BCOR(JCH-KCHOFF) = ZTMP1+ZTMP2+ZTMP3
            BCHECK = BCHECK + ABS(BCOR(JCH-KCHOFF))            
          ENDDO
        ENDIF
      CASE (7)                     ! TRMM TMI data
        BCOR (:)   = 0.0_JPRB
        PRED (:,:) = 0.0_JPRB
      CASE DEFAULT 
      IF (NX(ISERIES,ISATID,ISUBTYPE) == 0) THEN          ! Old MSU Predictors
        PRED(1:3,1) = P1DIN(102:104)
!       Check MSU data is valid
        IF ((PRED(1,1) > 350.0) .OR. (PRED(1,1) < 150.0)) IFAIL = 999
        IF ((PRED(2,1) > 350.0) .OR. (PRED(2,1) < 150.0)) IFAIL = 999
        IF ((PRED(3,1) > 350.0) .OR. (PRED(3,1) < 150.0)) IFAIL = 999
        IF (IFAIL == 999) THEN
          WRITE(NULOUT,*) ' *** MSU DATA MISSING ***'
          RETURN
        ENDIF
        DO JCH=1+KCHOFF, NDVCH+KCHOFF
          ZTMP1 =0.
          DO J=1,3
            IF(.NOT.BCCOEF(KDVCH(JCH),J)%MSETUPBCC == JPSETUPB) THEN
              ZTMP=0.
              IF (NPRINTLEV >=1) THEN
                WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED', &
                   'FOR the channel', KDVCH(JCH),&
                   'FOR the bias predictor',J,&
                   'FOR the number of satellite series ', ISERIES,&
                   'FOR the number of satellite used by this serie ',ISATID,&
                   'and FOR number of subtypes used by this serie ',ISUBTYPE
              ENDIF
            ELSE
              ZTMP=BCCOEF(KDVCH(JCH),J)%DATACO(ISERIES,ISATID,ISUBTYPE)
            ENDIF
            ZTMP1 = ZTMP1 + ZTMP*PRED(J,1)
          ENDDO
          IF(.NOT.BCCOEF(KDVCH(JCH),4)%MSETUPBCC == JPSETUPB) THEN
              ZTMP2=0.
              IF (NPRINTLEV >= 1) THEN
                WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED',&
                   'FOR the channel', KDVCH(JCH),&
                   'FOR the bias predictor',NX(ISERIES,ISATID,ISUBTYPE)+1,&
                   'FOR the number of satellite series ', ISERIES,&
                   'FOR the number of satellite used by this series ',ISATID,&
                   'and FOR number of subtypes used by this series ',ISUBTYPE
              ENDIF
          ELSE
              ZTMP2=BCCOEF(KDVCH(JCH),4)%DATACO(ISERIES,ISATID,ISUBTYPE)
          ENDIF
          ZTMP3=SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE)
          BCOR(JCH-KCHOFF) = ZTMP1+ZTMP2+ZTMP3
          BCHECK = BCHECK + ABS(BCOR(JCH-KCHOFF))            
        ENDDO

      ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) >=   0) .AND. &! New Bias Predictors
             & (NX(ISERIES,ISATID,ISUBTYPE) /= 999) .AND. &
	     &  ISENSOR == 17 ) THEN     ! AMSRE 
	   BCOR (:)   = 0.0_JPRB
	   PRED (:,:) = 0.0_JPRB
      ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) >=   0) .AND. &! New Bias Predictors
             & (NX(ISERIES,ISATID,ISUBTYPE) /= 999) .AND. &
	     &  ISENSOR /= 17) THEN
           KNPF = 1
           CALL GETPRED(NX(ISERIES,ISATID,ISUBTYPE),KNPF,PAV,PSSV,PRED)

           DO JCH=1+KCHOFF, NDVCH+KCHOFF
              ZTMP1 =0.
              DO J=1,NX(ISERIES,ISATID,ISUBTYPE)
                 if (KDVCH(JCH) > 324 .OR. KDVCH(JCH)<= 0 .OR. &
                      (ISENSOR /= 11 .AND. KDVCH(JCH) > 47)) then
                    write(0,*) 'JCH, ISENSOR =',JCH, ISENSOR
                    write(0,*) 'KDVCH(JCH),J=',KDVCH(JCH),J
                    write(0,*) 'SIZE(BCCOEF)=',SIZE(BCCOEF)
                 End if
                 IF(.NOT.BCCOEF(KDVCH(JCH),J)%MSETUPBCC == JPSETUPB) THEN
                    ZTMP=0.
                    IF (NPRINTLEV >= 1) THEN
                      WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED',&
                                      'FOR the channel', KDVCH(JCH),&
                                      'FOR the bias predictor',J,&
                                      'FOR the number of satellite series ', ISERIES,&
                                      'FOR the number of satellite used by this serie ',ISATID,&
                                      'and FOR number of subtypes used by this serie ',ISUBTYPE
                    ENDIF
                 ELSE
                    ZTMP=BCCOEF(KDVCH(JCH),J)%DATACO(ISERIES,ISATID,ISUBTYPE)
                 ENDIF
                 ZTMP1 = ZTMP1 + ZTMP*PRED(J,1)
              ENDDO
              IF(.NOT.BCCOEF(KDVCH(JCH),&
                 NX(ISERIES,ISATID,ISUBTYPE)+1)%MSETUPBCC == JPSETUPB) THEN
                 ZTMP2=0.
                 IF (NPRINTLEV >= 1) THEN
                   WRITE(NULERR,*) 'BCCOEF NOT ALLOCATED and NOT INITIALISED',&
                                   'FOR the channel', KDVCH(JCH),&
                                   'FOR the bias predictor',NX(ISERIES,ISATID,ISUBTYPE)+1,&
                                   'FOR the number of satellite series ', ISERIES,&
                                   'FOR the number of satellite used by this series ',ISATID,&
                                   'and FOR number of subtypes used by this series ',ISUBTYPE
                 ENDIF
              ELSE
                 ZTMP2=BCCOEF(KDVCH(JCH),NX(ISERIES,ISATID,ISUBTYPE)+1)&
                      %DATACO(ISERIES,ISATID,ISUBTYPE)
              ENDIF
              ZTMP3=SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE)
              BCOR(JCH-KCHOFF) = ZTMP1+ZTMP2+ZTMP3

	
              IF(NDVCH.LE.47) THEN  !i.e. not AIRS 
!         do  not correct amsua 1 2 3 15          
                 IF(JCH == 28 )BCOR(JCH-KCHOFF) = 0
                 IF(JCH == 29 )BCOR(JCH-KCHOFF) = 0
                IF(JCH == 30 )BCOR(JCH-KCHOFF) = 0
                IF(JCH == 42 )BCOR(JCH-KCHOFF) = 0
                BCHECK = BCHECK + ABS(BCOR(JCH-KCHOFF))            
              ENDIF
           ENDDO
      ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) < 0) THEN  ! New Bias Predictors - do scan only.
        DO JCH=1+KCHOFF, NDVCH+KCHOFF
          BCOR(JCH-KCHOFF) = &
         SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) 
          BCHECK = BCHECK + ABS(BCOR(JCH-KCHOFF))            
        ENDDO

      ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) == 999) THEN   ! No Bias Predictors
        DO JCH=1+KCHOFF, NDVCH+KCHOFF                     ! Scan correction only
          BCOR(JCH-KCHOFF) = &
         SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE)
        ENDDO
      ENDIF

      IF ((NX(ISERIES,ISATID,ISUBTYPE) /= 999) .AND. &
                              (BCHECK == 0.0)) THEN
        IF(LLFIRST) THEN
          WRITE(NULOUT,*) &
          ' BIAS COEFFICIENTS ZERO FOR SERIES, SATID AND SUBTYPE:',&
          KSERIES(ISERIES), KSATID(ISERIES,ISATID), &
          KSUBTYPE(ISERIES,ISUBTYPE)
          LLFIRST = .FALSE.
        ENDIF
        IFAIL = 999
      ENDIF

      END SELECT

! overwrite scan bias from  F Weng scan biases amsua noaa 15 16, metop

      IF((KSERIES(ISERIES) == 1 .AND. KSATID(ISERIES,ISATID) >= 15) &
       & .OR. KSERIES(ISERIES) == 10  )THEN 
        IF(P1DIN(131) /= 1 .OR. P1DIN(131) /= 2 )P1DIN(131) = 0
        IF(P1DIN(13) < 15) P1DIN(132) =-P1DIN(132) 
        CALL SCAN_BIAS(KSATID(ISERIES,ISATID), P1DIN(131),P1DIN(132),DTBSCAN)
!xxxx        BCOR(29)=DTBSCAN(2)
!xxxx        BCOR(30)=DTBSCAN(3)
!xxxx        BCOR(42)=DTBSCAN(15)
!       WRITE(NULOUT,*)' BIAS over  ',KSATID(ISERIES,ISATID),P1DIN(13),P1DIN(131),P1DIN(132),DTBSCAN(1),&
!       DTBSCAN(2),DTBSCAN(3),DTBSCAN(4),DTBSCAN(15),KSERIES(ISERIES)

      ENDIF
       
! End of Routine
! --------------

      RETURN
      END SUBROUTINE GETBIAS



