SUBROUTINE SUADVAR(NLEV,ZLEVS,SATDIM,SUBDIM,&
                        NSERIES1,NSATID1,NSUBTYPE1,&
                        KSERIES1,KSATID1,KSUBTYPE1,KPPF)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
USE YOMCT0B  , ONLY : LECMWF

! ROUTINE.
! --------
!     SUADVAR

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO
!     SETUP COEFFICIENTS AND DATA REQUIRED FOR THE 1DVAR ANALYSIS
!     OF RADIANCES 

! INTERFACE.
! ----------
!     SUBROUTINE SUADVAR(NLEV,ZLEVS,SATDIM,SUBDIM,
!     NSERIES1,NSATID1,NSUBTYPE1,KSERIES1,KSATID1,KSUBTYPE1,KPPF)
!
! INPUT
! -----
!   SATDIM     - USED FOR DIMENSIONING NSATID
!   SUBDIM     - USED FOR DIMENSIONING NSUBTYPE
!   NSERIES1   - NUMBER OF SATELLITE SERIES
!   NSATID1    - NUMBER OF SATELLITES TO PROCESS FOR EACH SERIES
!   NSUBTYPE1  - NUMBER OF SUBTYPES FOR EACH SERIES
!   KSERIES1   - ARRAY OF SERIES NUMBERS
!   KSATID1    - ARRAY OF SAT IDs (E.G. 14 FOR NOAA-14) FOR EACH SERIES
!   KSUBTYPE1  - ARRAY OF SUBTYPES FOR EACH SERIES
!   KPPF       - max no. profiles processed in parallel 

! OUTPUT.
! -------
!   NLEV   - number of pressure levels in RT model             
!   ZLEVS  - array  of pressure levels in RT model             

! EXTERNALS.
! ----------
!   IYMD2CD

! AUTHOR.
! -------
! Tony McNally (July 95)
! Roger Saunders modified to add a third satellite (Sep 96)
! Roger Saunders modified to add check on bias file version id (Dec 96) 
! Brett Harris modified for new bias predictors (Apr 97)
! and latitude dependent scan correction (May 97), and F90 (Jun 97).
! Rose Munro (July 97) Modified to accept multiple satellite series, 
! id's and subtypes
! C Koepken (Oct 01): Remove reading of 1DVAR specifications for GEOS
! A McNally, M Hamrud (July 02) Remove call to rttvi
! JF Estrade (june 03) Introduce TYPE structure for TMP BCCOEF SCCOEF arrays
! M Szyndel (March 2005) Add MTSAT and FY-2


      USE YOMLUN2 , ONLY : NULOUT
      USE DISTIO_MIX  , ONLY : MRFSFILE
      USE YOMOBS  , ONLY : LAMSUB_FULL

      USE param_1dvar
      USE cparam      
      USE data_files
      USE combker
      USE comtber
      USE combcor
      USE comscor
      USE comauxrt
      USE comauxdv
      USE comfmch
      USE com1dch
      USE comidsat
      USE cplevs

      IMPLICIT NONE

      INTEGER(KIND=JPIM), PARAMETER :: IUTMP=77

!  Dummy Variables


      INTEGER(KIND=JPIM), INTENT(IN) :: SATDIM
      INTEGER(KIND=JPIM), INTENT(IN) :: SUBDIM
      INTEGER(KIND=JPIM), INTENT(IN) :: NSERIES1
      INTEGER(KIND=JPIM), INTENT(IN) :: NSATID1(NSERIES1)
      INTEGER(KIND=JPIM), INTENT(IN) :: NSUBTYPE1(NSERIES1)
      INTEGER(KIND=JPIM), INTENT(IN) :: KSERIES1(NSERIES1)
      INTEGER(KIND=JPIM), INTENT(IN) :: KSATID1(NSERIES1,SATDIM)
      INTEGER(KIND=JPIM), INTENT(IN) :: KSUBTYPE1(NSERIES1,SUBDIM)

      INTEGER(KIND=JPIM), INTENT(OUT) :: KPPF
      INTEGER(KIND=JPIM), INTENT(OUT) :: NLEV
      INTEGER(KIND=JPIM) JPSCAN2
      INTEGER(KIND=JPIM), ALLOCATABLE :: JPSCANX(:,:)
      REAL(KIND=JPRB)   , INTENT(OUT) :: ZLEVS(JPRTLEV)

!  External Routines

      INTEGER(KIND=JPIM), EXTERNAL :: IYMD2CD

!  Common Blocks


!  Local Variables
 
      ! Temporary arrays for storing complete data arrays before selection
      INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:)     :: ITMP2
      INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:)     :: ITMP2A
      INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:)     :: ITMP2B
      INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:)     :: ITMP2C
      INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:,:)   :: ITMP3A

      REAL(KIND=JPRB), ALLOCATABLE, DIMENSION(:,:)        :: TMP2

      LOGICAL,ALLOCATABLE, DIMENSION(:,:)        :: LLALLOTMP4
      LOGICAL,ALLOCATABLE, DIMENSION(:,:)        :: LLALLOTMP5

      REAL(KIND=JPRB) :: PRESLEV(JPRTLEV)
      REAL(KIND=JPRB) :: OTMIN(JPRTLEV), OTMAX(JPRTLEV), OQMIN(JPRTLEV)
      REAL(KIND=JPRB) :: OQMAX(JPRTLEV),OOZMIN(JPRTLEV),OOZMAX(JPRTLEV)

      INTEGER(KIND=JPIM) :: KIU1,KPNSAT,KPLEV,KPCH,KPCHUS
      INTEGER(KIND=JPIM) :: KPNAV,KPNSAV,KPNSSV,KPNCV,J1,J2,J3

      ! Number of satellite id's and offset, subtypes and channels in each file
      INTEGER(KIND=JPIM) :: NO_SATID, OFFSET, NO_SUBTYPE
      INTEGER(KIND=JPIM), ALLOCATABLE, DIMENSION(:,:) :: NO_CHAN

      ! Actual satellite series number id and subtype 
      INTEGER(KIND=JPIM) :: SERIES, SATID, SUBTYPE 

      ! Indices used for arrays of pointers
      INTEGER(KIND=JPIM) :: ISERIES,ISATID,ISUBTYPE,ITYP,ICHAN
  
      ! Other counter variables
      INTEGER(KIND=JPIM) :: I,J,K,L,IB,ICH,ISATDUM,ISUBDUM

      ! Error flags
      INTEGER(KIND=JPIM) :: IERR, IRET

      ! Date variables
      REAL(KIND=JPRB)    :: ZYY,ZMM,ZDD,ZTMP

      CHARACTER(LEN=3)  :: CBIASF, CNPRED
      CHARACTER(LEN=6)  :: CNBAND           
      CHARACTER(LEN=6)  :: CHECK = '      '
      CHARACTER(LEN=17) :: CSHEAD
      INTEGER(KIND=JPIM) :: NBIASF, BIAS_SATID, BIAS_SUBTYPE
      INTEGER(KIND=JPIM) :: JX, JS, JBCYMD, JBCDAT
      REAL(KIND=JPRB)    :: X1, X2, X3, X4, X5
      LOGICAL :: LEXIST,LLP

      CHARACTER(LEN=255) :: filename
      CHARACTER(LEN=255) :: err_mssg, err_mssg2

      TYPE TYPE_TMP5
         REAL(KIND=JPRB),    POINTER, DIMENSION(:,:,:) :: DATA5
      END TYPE TYPE_TMP5

      TYPE TYPE_TMP4
         REAL(KIND=JPRB),    POINTER, DIMENSION(:,:) :: DATA4
      END TYPE TYPE_TMP4

      TYPE TYPE_ITMP4
         INTEGER(KIND=JPIM),    POINTER, DIMENSION(:,:) :: DATAI4
      END TYPE TYPE_ITMP4

      TYPE TYPE_ITMP3
         INTEGER(KIND=JPIM),    POINTER, DIMENSION(:) :: DATAI3
      END TYPE TYPE_ITMP3


      TYPE (TYPE_TMP5) ,ALLOCATABLE :: TMP5(:,:)
      TYPE (TYPE_TMP4) ,ALLOCATABLE :: TMP4(:,:)
      TYPE (TYPE_ITMP4),ALLOCATABLE :: ITMP4(:,:)
      TYPE (TYPE_ITMP3),ALLOCATABLE :: ITMP3(:,:)

! Start of Routine
! ----------------

BCCOEF(:,:)%MSETUPBCC = 0 
SCCOEF(:,:,:)%MSETUPSCC = 0 

! Construct vector of NESDIS pressure levels
! ------------------------------------------

      PPRES(1:JPRTLEV) = (/ 0.10,    0.29,    0.69,   1.42,    2.61,&
                           4.41,    6.95,   10.37,  14.81,   20.40,&
                          27.26,   35.51,   45.29,  56.73,   69.97,&
                          85.18,  102.05,  122.04, 143.84,  167.95, &
                         194.36,  222.94,  253.71, 286.60,  321.50,&
                         358.28,  396.81,  436.95, 478.54,  521.46, & 
                         565.54,  610.60,  656.43, 702.73,  749.12,&
                         795.09,  839.95,  882.80, 922.46,  957.44,&
                         985.88, 1005.43, 1013.25 /)

!****************
LLP = .FALSE.

! Check maximum number of series, satellites and subtypes
! -------------------------------------------------------

      IF (NSERIES1 > JPTSERIES_USED)&   
     CALL ABOR1('TOVSCODE - SUADVAR: NSERIES1 > JPTSERIES_USED')

      IF (SATDIM > JPTSATID_USED)&
     CALL ABOR1('TOVSCODE - SUADVAR: SATDIM > JPTSATID_USED')

      IF (SUBDIM > JPTSUBTYPE_USED)&
     CALL ABOR1('TOVSCODE - SUADVAR: SUBDIM > JPTSUBTYPE_USED')

! Construct DLP and DP arrays for thickness and TCW calculations
! --------------------------------------------------------------
 
      DLP(1:JPRTLEV-1) = LOG(PPRES(2:JPRTLEV)) - LOG(PPRES(1:JPRTLEV-1))
      DP(1:JPRTLEV-1)  = PPRES(2:JPRTLEV) - PPRES(1:JPRTLEV-1)

! Return radiative transfer information 
! -------------------------------------

      NSERIES  = 0      ! Load pointer arrays into a common variable for use in 1DVAR     
      NSATID   = 0
      NSUBTYPE = 0
      KSERIES  = 0      
      KSATID   = 0 
      KSUBTYPE = 0

      NSERIES = NSERIES1
      DO ISERIES = 1, NSERIES
        NSATID(ISERIES) = NSATID1(ISERIES)
        NSUBTYPE(ISERIES) = NSUBTYPE1(ISERIES)
        KSERIES(ISERIES) = KSERIES1(ISERIES)
        DO ISATID = 1, NSATID(ISERIES)       
          DO ISUBTYPE = 1, NSUBTYPE(ISERIES)
            KSATID(ISERIES,ISATID) = KSATID1(ISERIES,ISATID)
            KSUBTYPE(ISERIES,ISUBTYPE) = KSUBTYPE1(ISERIES,ISUBTYPE) 
          END DO
        END DO
      END DO

      WRITE(NULOUT,*)' CAN USE UP TO SIX BIAS PREDS    '
      CALL FLUSH(NULOUT)

! Call To RTTVI removed, called in rtsetup

      NLEV = JPRTLEV
      ZLEVS(1:NLEV) = PPRES(1:NLEV)*100.0  ! Convert to Pa
                                                     
! Set up dummy cloud,ozone and emissivity parameters
! --------------------------------------------------

      YEMIS  = 1.0              ! Surface emissivity
      IEMIS  = 1.0              ! Infrared surface emissivity
      YNCLD  = 0.0              ! Cloud amount
      YPCLD  = 500.0            ! Cloud pressure
      YOZONE = 347.0            ! Total column ozone in DU
      KSURF(1)  = 1             ! RTTOV surface type (dummy)     
      PANGA(1)  = 0.0             
      PANGS(1)  = 0.0             
      PANGSA(1) = 0.0             
      PGRODY(1:6,1) = 0.0       ! Set Grody parameters

! Open and read background errors and correlations and form covariance
! ------------------------------------------------------------------

      CALL MRFSFILE('sigmab.dat', filename)

      ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'

      OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',&
       STATUS='OLD',FILE=trim(filename),ERR=999)

      READ (IUTMP,5) CHECK
 5    FORMAT(A6)
      IF (CHECK(1:6) /= 'SIGMAB') THEN
        ERR_MSSG2 = 'TOVSCODE: '//trim(filename)//' FILE PROBLEM'
        CALL ABOR1(trim(ERR_MSSG2))
      END IF
      READ(IUTMP,4) SIGMAB(1:JPTLNPF-5)
 4    FORMAT(10E9.2)
      CLOSE(IUTMP)

      CALL MRFSFILE('correl.dat', filename)

      ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'

      OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',&
       STATUS='OLD',FILE=trim(filename),ERR=999)

      READ(IUTMP,5) CHECK
      IF (CHECK(1:6) /= 'CORREL') THEN
        ERR_MSSG2 = 'TOVSCODE: '//trim(filename)//' FILE PROBLEM'
        CALL ABOR1(trim(ERR_MSSG2))
      END IF
      DO I = 1, JPTLNPF
        READ(IUTMP,6) IREL(I,1:43)
        READ(IUTMP,6) IREL(I,44:86)
        READ(IUTMP,6) IREL(I,87:129)
        READ(IUTMP,6) IREL(I,130:141)
      END DO
 6    FORMAT(1X,43I3)
      CLOSE(IUTMP)   

      DO I=1, JPTLNPF-5
        DO J=1, JPTLNPF-5
          FCBKERR(I,J) = SIGMAB(I)*SIGMAB(J)*REAL(IREL(I,J))/100.0
        END DO
      END DO

! Open and read random TB errors for all satellites
! -------------------------------------------------

      SERIES_LOOP1 : DO ISERIES = 1, NSERIES  ! Loop over all possible satellite series

        SERIES = KSERIES(ISERIES)

        IF (SERIES == 2) CYCLE SERIES_LOOP1   ! Exclude DMSP so far
        IF (SERIES == 7) CYCLE SERIES_LOOP1   ! Exclude TRMM so far
        IF (SERIES == 9) CYCLE SERIES_LOOP1   ! Exclude EOS so far
        IF (SERIES == 10) CYCLE SERIES_LOOP1  ! Exclude METOP so far
        IF (SERIES == 3 .OR. SERIES == 4 .OR. SERIES == 6 .OR. SERIES == 15) CYCLE SERIES_LOOP1 
                                      ! Exclude METEOSAT, MSG, GOES, MTSAT, FY-2
        CALL MRFSFILE(RMTBERR_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'
        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',&
         FILE=trim(filename), ERR=999)

        NO_SATID   = 999
        OFFSET     = 999
        NO_SUBTYPE = 999

        READ(IUTMP,*)NO_SATID, OFFSET, NO_SUBTYPE
        ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
       ' FILE DESCRIPTION PROBLEM'
        IF ((NO_SATID == 999) .OR. (OFFSET == 999) .OR.&
       (NO_SUBTYPE == 999)) CALL ABOR1(trim(ERR_MSSG))
          
        ALLOCATE(NO_CHAN(NO_SATID,NO_SUBTYPE))

        NO_CHAN = 0
        ALLOCATE(TMP4(NO_SATID,NO_SUBTYPE))
        ALLOCATE(LLALLOTMP4(NO_SATID,NO_SUBTYPE))

        LLALLOTMP4=.FALSE.

        DO J = 1, NO_SATID

          READ(IUTMP,*) ISATDUM
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SATID PROBLEM'
          IF (J + OFFSET /= ISATDUM) CALL ABOR1(trim(ERR_MSSG))

          ! Loop over all possible sub-types

          DO K = 1, NO_SUBTYPE

            READ(IUTMP,*) ISUBDUM
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SUBTYPE PROBLEM'
            IF (K /= ISUBDUM) CALL ABOR1(trim(ERR_MSSG))
  
            READ(IUTMP,*)NO_CHAN(J,K)

            ALLOCATE(TMP4(J,K)%DATA4(JPTTYPS,NO_CHAN(J,K)))
            LLALLOTMP4(J,K)=.TRUE.
            DO L = 1, JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
              READ(IUTMP,*)
              READ(IUTMP,2) TMP4(J,K)%DATA4(L,1:NO_CHAN(J,K))
            END DO
          END DO

        END DO

        SATID_LOOP1 : DO ISATID = 1, NSATID(ISERIES)
          SATID   = KSATID(ISERIES,ISATID)
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
         ' SATID > NO_SATID + OFFSET'
          IF (SATID > NO_SATID + OFFSET) CALL ABOR1(trim(ERR_MSSG))

          SUBTYPE_LOOP1 : DO ISUBTYPE = 1, NSUBTYPE(ISERIES)

            SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)
            ! 1dvar files are only available for TOVS/RTOVS
            IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
             ' NOAA SUBTYPE > NO_SUBTYPE'
              WRITE(NULOUT,*)ERR_MSSG
              CYCLE SUBTYPE_LOOP1
            ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
             ' SUBTYPE > NO_SUBTYPE'
              CALL ABOR1(trim(ERR_MSSG))
            END IF

            RMTBERR(ISERIES,ISATID,ISUBTYPE,1:JPTTYPS,&
           1:NO_CHAN(SATID - OFFSET, SUBTYPE))=&
           TMP4(SATID - OFFSET,SUBTYPE)%DATA4(1:JPTTYPS,&
           1:NO_CHAN(SATID - OFFSET, SUBTYPE))

           END DO SUBTYPE_LOOP1
        END DO SATID_LOOP1

        CLOSE(IUTMP)

        DO J = 1, NO_SATID   ! Loop over all possible sat id's
          DO K = 1, NO_SUBTYPE  ! Loop over all possible sub-types
             IF (LLALLOTMP4(J,K)) DEALLOCATE(TMP4(J,K)%DATA4)
             IF (LLP) WRITE(NULOUT,*) 'DEALLOCATE TMP4  FOR  ',J,K
          ENDDO
        ENDDO

        DEALLOCATE(LLALLOTMP4)
        DEALLOCATE(TMP4)
        DEALLOCATE(NO_CHAN)

      END DO SERIES_LOOP1
 
! Set convergence and QC criteria
! -------------------------------
      ICNVLIM = 5

! Open file and read cost limits for all satellites and subtypes 
! --------------------------------------------------------------

      SERIES_LOOP2 : DO ISERIES = 1, NSERIES ! Loop over all possible satellite series

        SERIES = KSERIES(ISERIES)

        IF (SERIES == 2) CYCLE SERIES_LOOP2  ! Exclude DMSP so far
        IF (SERIES == 7) CYCLE SERIES_LOOP2  ! Exclude TRMM so far
        IF (SERIES == 9) CYCLE SERIES_LOOP2  ! Exclude EOS so far
        IF (SERIES == 10) CYCLE SERIES_LOOP2 ! Exclude METOP so far
        IF (SERIES == 3 .OR. SERIES == 4 .OR. SERIES == 6 .OR. SERIES == 15) CYCLE SERIES_LOOP2 
                                      ! Exclude METEOSAT, MSG, GOES, MTSAT, FY-2

        CALL MRFSFILE(CSTLIM_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'
        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',&
         STATUS='OLD',FILE=trim(filename),ERR=999)
 
        NO_SUBTYPE = 999
        READ(IUTMP,*)NO_SUBTYPE

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
       ' FILE DESCRIPTION PROBLEM'
        IF (NO_SUBTYPE == 999) CALL ABOR1(trim(ERR_MSSG))

        ALLOCATE(TMP2(NO_SUBTYPE,JPTCHAN))
        ALLOCATE(NO_CHAN(1,NO_SUBTYPE))

        TMP2 = 0
        NO_CHAN = 0

        DO K = 1, NO_SUBTYPE ! Loop over all possible sub-types

          READ(IUTMP,*) ISUBDUM
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SUBTYPE PROBLEM'
          IF (K /= ISUBDUM) CALL ABOR1(trim(ERR_MSSG))

          READ(IUTMP,*) NO_CHAN(1,K)
          READ(IUTMP,2) TMP2(K,1:NO_CHAN(1,K))
        END DO

        SUBTYPE_LOOP2 : DO ISUBTYPE = 1, NSUBTYPE(ISERIES)

          SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)
          ! 1dvar files are only available for TOVS/RTOVS
          IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
           ' NOAA SUBTYPE > NO_SUBTYPE'
            WRITE(NULOUT,*)ERR_MSSG
            CYCLE SUBTYPE_LOOP2
          ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
           ' SUBTYPE > NO_SUBTYPE'
            CALL ABOR1(trim(ERR_MSSG))
          END IF

          CSTLIM(ISERIES,ISUBTYPE,1:NO_CHAN(1,SUBTYPE))=&
         TMP2(SUBTYPE,1:NO_CHAN(1,SUBTYPE))

        END DO SUBTYPE_LOOP2

        CLOSE(IUTMP)

        DEALLOCATE(TMP2)
        DEALLOCATE(NO_CHAN)

      END DO SERIES_LOOP2

 2    FORMAT(10F7.2)
 
! Open and read channel information on all satellites
! ---------------------------------------------------

      SERIES_LOOP3 : DO ISERIES = 1, NSERIES ! Loop over all possible satellite series

        SERIES = KSERIES(ISERIES)

        IF (SERIES == 2) CYCLE SERIES_LOOP3  ! Exclude DMSP so far
        IF (SERIES == 7) CYCLE SERIES_LOOP3  ! Exclude TRMM so far
        IF (SERIES == 9) CYCLE SERIES_LOOP3  ! Exclude EOS so far
        IF (SERIES == 10) CYCLE SERIES_LOOP3 ! Exclude METOP so far
        IF (SERIES == 3 .OR. SERIES == 4 .OR. SERIES == 6 .OR. SERIES == 15) CYCLE SERIES_LOOP3
                                      ! Exclude METEOSAT, MSG, GOES, MTSAT, FY-2

        CALL MRFSFILE(CHANSPEC_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'
        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',&
         STATUS='OLD',FILE=trim(filename), ERR=999)

        NO_SATID   = 999
        OFFSET     = 999
        NO_SUBTYPE = 999

        READ(IUTMP,*)NO_SATID, OFFSET, NO_SUBTYPE
        ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
       ' FILE DESCRIPTION PROBLEM'
        IF ((NO_SATID == 999) .OR. (OFFSET == 999) .OR. &
       (NO_SUBTYPE == 999)) CALL ABOR1(trim(ERR_MSSG))
          
        ALLOCATE(ITMP2(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP3A(NO_SATID,NO_SUBTYPE,JPTTYPS))
        ITMP2  = 0
        ITMP3A = 0

        ALLOCATE(ITMP4(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP3(NO_SATID,NO_SUBTYPE))
        ALLOCATE(LLALLOTMP4(NO_SATID,NO_SUBTYPE))
        ALLOCATE(LLALLOTMP5(NO_SATID,NO_SUBTYPE))

        LLALLOTMP4=.FALSE.
        LLALLOTMP5=.FALSE.

        DO J = 1, NO_SATID

          READ(IUTMP,*) ISATDUM
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SATID PROBLEM'
          IF (J + OFFSET /= ISATDUM) CALL ABOR1(trim(ERR_MSSG))

          DO K = 1, NO_SUBTYPE

            ALLOCATE(ITMP3(J,K)%DATAI3(JPCH))
            LLALLOTMP5(J,K)=.TRUE.
            IF (LLP) WRITE(NULOUT,9) 'ITMP3   ',SIZE(ITMP3),SHAPE(ITMP3)

            READ(IUTMP,*) ISUBDUM
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SUBTYPE PROBLEM'
            IF (K /= ISUBDUM) CALL ABOR1(trim(ERR_MSSG))

            READ(IUTMP,*)
            READ(IUTMP,10) ITMP2(J,K)
 10         FORMAT(I7)
            READ(IUTMP,11) ITMP3(J,K)%DATAI3(1:ITMP2(J,K))
 11         FORMAT(10I7)
            ALLOCATE(ITMP4(J,K)%DATAI4(JPTTYPS,JPCH))
            LLALLOTMP4(J,K)=.TRUE.
            IF (LLP) WRITE(NULOUT,9) 'ITMP4   ',SIZE(ITMP4),SHAPE(ITMP4)
            DO L = 1, JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
              READ(IUTMP,*)
              READ(IUTMP,10) ITMP3A(J,K,L)
              READ(IUTMP,11) ITMP4(J,K)%DATAI4(L,1:ITMP3A(J,K,L))
            END DO
          END DO

        END DO
   
        SATID_LOOP3 : DO ISATID = 1, NSATID(ISERIES)

          SATID   = KSATID(ISERIES,ISATID)
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//& 
         ' SATID > NO_SATID + OFFSET'
          IF (SATID > NO_SATID + OFFSET) CALL ABOR1(trim(ERR_MSSG))

          SUBTYPE_LOOP3 : DO ISUBTYPE = 1, NSUBTYPE(ISERIES)

            SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)
            ! 1dvar files are only available for TOVS/RTOVS
            IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
             ' NOAA SUBTYPE > NO_SUBTYPE'
              WRITE(NULOUT,*)ERR_MSSG
              CYCLE SUBTYPE_LOOP3
            ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
             ' SUBTYPE > NO_SUBTYPE'
              CALL ABOR1(trim(ERR_MSSG))
            END IF

            NFMCHAN(ISERIES,ISATID,ISUBTYPE) = &
           ITMP2(SATID - OFFSET,SUBTYPE)
            KFMCHAN(ISERIES,ISATID,ISUBTYPE, &
           1:NFMCHAN(ISERIES,ISATID,ISUBTYPE)) = &
           ITMP3(SATID - OFFSET,SUBTYPE)%DATAI3(&
           1:ITMP2(SATID - OFFSET,SUBTYPE))

            DO ITYP = 1, JPTTYPS
              N1DCHAN(ISERIES,ISATID,ISUBTYPE,ITYP) = &
             ITMP3A(SATID - OFFSET,SUBTYPE,ITYP)
              K1DCHAN(ISERIES,ISATID,ISUBTYPE,ITYP, &
             1:N1DCHAN(ISERIES,ISATID,ISUBTYPE,ITYP)) =&
             ITMP4(SATID - OFFSET,SUBTYPE)%DATAI4(ITYP,&
             1:ITMP3A(SATID - OFFSET,SUBTYPE,ITYP))
            END DO
          END DO SUBTYPE_LOOP3
        END DO SATID_LOOP3
 
        CLOSE(IUTMP)

        DO J = 1, NO_SATID   ! Loop over all possible sat id's
          DO K = 1, NO_SUBTYPE  ! Loop over all possible sub-types
             IF (LLALLOTMP4(J,K)) DEALLOCATE(ITMP4(J,K)%DATAI4)
             IF (LLP) WRITE(NULOUT,*) 'DEALLOCATE ITMP4  FOR  ',J,K
             IF (LLALLOTMP5(J,K)) DEALLOCATE(ITMP3(J,K)%DATAI3)
             IF (LLP) WRITE(NULOUT,*) 'DEALLOCATE ITMP3  FOR  ',J,K
          ENDDO
        ENDDO

        DEALLOCATE(ITMP2)
        DEALLOCATE(ITMP3)
        DEALLOCATE(ITMP3A)
        DEALLOCATE(ITMP4)
        DEALLOCATE(LLALLOTMP4)
        DEALLOCATE(LLALLOTMP5)

      END DO SERIES_LOOP3

! Open and read TB bias correction coefficients
! ---------------------------------------------

      SERIES_LOOP4 : DO ISERIES = 1, NSERIES ! Loop over all possible satellite series

        SERIES = KSERIES(ISERIES)

!       IF (SERIES == 2) CYCLE SERIES_LOOP4  ! Exclude DMSP so far
        IF ((SERIES == 7)) CYCLE SERIES_LOOP4  ! Exclude TRMM so far
        IF ((SERIES == 9) .AND. (.NOT. LECMWF)) CYCLE SERIES_LOOP4  ! Exclude EOS so far
        !IF ((SERIES == 3) .AND. (.NOT. LECMWF)) CYCLE SERIES_LOOP4  ! Exclude MSG/METEOSAT
        IF (SERIES == 9) write(nulout,*)'EOS BIAS CORRECTION NOW ON:',JPTCHAN 

        CALL MRFSFILE(BCOR_FILE(SERIES), filename)
        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'

        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',&
         STATUS='OLD',FILE=trim(filename),ERR=999)

        NO_SATID   = 999
        OFFSET     = 999
        NO_SUBTYPE = 999

        READ(IUTMP,*)NO_SATID, OFFSET, NO_SUBTYPE

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
       ' FILE DESCRIPTION PROBLEM'
        IF ((NO_SATID == 999) .OR. (OFFSET == 999) .OR. &
       (NO_SUBTYPE == 999)) CALL ABOR1(trim(ERR_MSSG))
          
        ALLOCATE(ITMP2(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP2A(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP2B(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP2C(NO_SATID,NO_SUBTYPE))
        ALLOCATE(NO_CHAN(NO_SATID,NO_SUBTYPE))
        ITMP2  = 0
        ITMP2A = 0
        ITMP2B = 0
        ITMP2C = 0
        NO_CHAN = 0

        JX = 0
        JS = 0

        ALLOCATE(TMP5(NO_SATID,NO_SUBTYPE))
        ALLOCATE(TMP4(NO_SATID,NO_SUBTYPE))
        ALLOCATE(LLALLOTMP5(NO_SATID,NO_SUBTYPE))
        ALLOCATE(LLALLOTMP4(NO_SATID,NO_SUBTYPE))
        ALLOCATE(JPSCANX(NO_SATID,NO_SUBTYPE))

        LLALLOTMP5=.FALSE.
        LLALLOTMP4=.FALSE.

        DO J = 1, NO_SATID   ! Loop over all possible sat id's

          DO K = 1, NO_SUBTYPE  ! Loop over all possible sub-types
            READ(IUTMP,*)
            READ(IUTMP,110)BIAS_SATID,BIAS_SUBTYPE,NO_CHAN(J,K), &
           ZYY,ZMM,ZDD,CBIASF,CNPRED
           write(nulout,*)' header BIAS_SATID,BIAS_SUBTYPE,NO_CHAN(J,K)'
           write(nulout,110)BIAS_SATID,BIAS_SUBTYPE,NO_CHAN(J,K), &
          & ZYY,ZMM,ZDD,CBIASF,CNPRED
 110        FORMAT&
           (1X,I2,1X,I2,1X,I3,1X,F7.0,1X,F4.0,1X,F4.0,1X,A3,2X,A3)

            ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SATID PROBLEM'
            IF (J + OFFSET /= BIAS_SATID) CALL ABOR1(trim(ERR_MSSG))

            ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SUBTYPE PROBLEM'
            IF (K /= BIAS_SUBTYPE) CALL ABOR1(trim(ERR_MSSG))

            IF (CBIASF(1:3) == '   ') THEN
              NBIASF=-1  
            ELSE
              READ(CBIASF,'(I3)') NBIASF
            END IF
            IF (CNPRED(1:3) == '   ') THEN
              JX = 0
              WRITE(NULOUT,*) 'USING OLD MSU BIAS PREDICTORS'
            ELSE
              READ(CNPRED,'(I3)') JX
              IF  (JX == 999) WRITE(NULOUT,*)'NOT USING BIAS PREDICTORS'
              IF ((JX /= 999) .AND. (JX > 0)) &
             WRITE(NULOUT,*)&
             'USING MODEL BIAS PREDICTORS, NX = ', ABS(JX)
              IF (JX < 0) WRITE(NULOUT,*) 'ADJOINT BIAS CORRECTION ON'
            ENDIF

            ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
                      'TOO MANY BIAS PREDICTORS '
            IF ((ABS(JX) >= JPRED) .AND. (JX /= 999)) &
           CALL ABOR1(trim(ERR_MSSG))

            JBCYMD = NINT(ZYY)*10000+NINT(ZMM)*100+NINT(ZDD)
            JBCDAT = IYMD2CD(JBCYMD,IRET)

            ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
                      ' BIAS FILE DATE PROBLEM'
            IF(IRET.NE.0) CALL ABOR1(trim(ERR_MSSG))

            READ(IUTMP,*)
            IF (JX == 0) THEN
              ALLOCATE(TMP4(J,K)%DATA4(NO_CHAN(J,K),4))
              LLALLOTMP4(J,K)=.TRUE.
              DO L = 1, NO_CHAN(J,K)
                READ(IUTMP,20) ICH, TMP4(J,K)%DATA4(L,1:4)
 20             FORMAT(I3,4F12.4)
              END DO
            ELSE IF ((JX >= 0) .AND. (JX /= 999)) THEN
              ALLOCATE(TMP4(J,K)%DATA4(NO_CHAN(J,K),ABS(JX)+1))
              LLALLOTMP4(J,K)=.TRUE.
              DO L = 1, NO_CHAN(J,K)
                READ(IUTMP,21) ICH, TMP4(J,K)%DATA4(L,1:ABS(JX)+1)
 21             FORMAT(I3,8F16.8)
              END DO
            END IF

            READ(IUTMP,25) CSHEAD, CNBAND
 25         FORMAT(1X,A17,1X,A6)
            IF (CNBAND(1:3) == '   ') THEN
              JS = -1
              WRITE(NULOUT,*) 'USING GLOBAL SCAN CORRECTION'
            ELSE
              READ(CNBAND,'(2I3)') JS,JPSCANX(J,K)
              IF(JPSCANX(J,K).EQ.0)THEN
               WRITE(NULOUT,*)'FOUND NO SCAN# IN BIAS FILE:ASSUMING 18'
               JPSCANX(J,K)=18
              ENDIF
              IF  (JS == 999) WRITE(NULOUT,*)'NOT USING SCAN CORRECTION'
              IF ((JS /= 999) .AND. (JS >= 0)) WRITE(NULOUT,*) &
             'USING BANDED SCAN CORRECTION, NS = ', JS
            END IF
              WRITE(NULOUT,*)  'NUMBER OF SCAN POSITIONS ',JPSCANX(J,K)
            IF ((JS > JBAND) .AND. (JS /= 999)) THEN
              CALL ABOR1('TOO MANY SCAN BANDS IN BCOR.DAT:ABORTING')
            END IF
            IF (JPSCANX(J,K) > JPSCAN )  THEN
              CALL ABOR1('TOO MANY SCAN POSITIONS IN BCOR.DAT:ABORTING')
            END IF

            IF(JPSCANX(J,K).EQ.18) THEN
              JPSCAN2=JPSCANX(J,K) !RTOVS SINGLE READ OF SC COEFS 
            ELSE IF(JPSCANX(J,K).GT.18) THEN
              JPSCAN2=JPSCANX(J,K)/2 !LEVEL-1C SPLIT READ OF SC COEFS
            ELSE 
              WRITE(NULOUT,*)'JPSCANX=',JPSCANX(J,K)
              CALL ABOR1('# SCAN POSITIONS WRONG:ABORTING')
            ENDIF

 30         FORMAT(I3,18F6.2)
 130        FORMAT(I3,90F6.2)
            IF (JS == -1) THEN
              ALLOCATE(TMP5(J,K)%DATA5(NO_CHAN(J,K),JPSCANX(J,K),1))
              LLALLOTMP5(J,K)=.TRUE.
              IF (LLP) WRITE(NULOUT,9) 'TMP5   ',SIZE(TMP5),SHAPE(TMP5)
              IF (.NOT.LAMSUB_FULL) THEN
                DO L = 1, NO_CHAN(J,K)
                  READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,1:JPSCAN2,1)
                   IF(JPSCANX(J,K).GT.18)&
                  READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,JPSCAN2:JPSCANX(J,K),1)
                END DO
              ELSE
                DO L = 1, NO_CHAN(J,K)
                  READ(IUTMP,130) ICH, TMP5(J,K)%DATA5(L,1:JPSCANX(J,K),1)
                END DO
              ENDIF
            ELSE IF ((JS >= 0) .AND. (JS /= 999)) THEN
              ALLOCATE(TMP5(J,K)%DATA5(NO_CHAN(J,K),JPSCANX(J,K),JS))
              LLALLOTMP5(J,K)=.TRUE.
              IF (LLP) WRITE(NULOUT,9) 'TMP5   ',SIZE(TMP5),SHAPE(TMP5)
              IF (.NOT.LAMSUB_FULL) THEN 
                DO L = 1, NO_CHAN(J,K)

! ssmis 
                 IF(JPSCANX(J,K) == 60 )THEN
                   DO IB=1, JS
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,1:15,IB)
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,16:30,IB)
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,31:45,IB)
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,46:60,IB)
                  END DO

                  ELSE 
                  DO IB=1, JS
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,1:JPSCAN2,IB)
                   IF(JPSCANX(J,K).GT.18)&
                  READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,JPSCAN2:JPSCANX(J,K),IB)
                  END DO
                 ENDIF
                END DO
              ELSE
                DO L = 1, NO_CHAN(J,K)

! ssmis
                 IF(JPSCANX(J,K) == 60 )THEN
                   DO IB=1, JS
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,1:15,IB)
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,16:30,IB)
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,31:45,IB)
                    READ(IUTMP,30) ICH, TMP5(J,K)%DATA5(L,46:60,IB)
                  END DO

                 ELSE
                  DO IB=1, JS
                    READ(IUTMP,130) ICH, TMP5(J,K)%DATA5(L,1:JPSCANX(J,K),IB)
                  END DO
                 ENDIF
                END DO
              ENDIF
            END IF

            ITMP2(J,K)  = JX
            ITMP2A(J,K) = JS
            ITMP2B(J,K) = JBCYMD
            ITMP2C(J,K) = JBCDAT

          END DO

        END DO

!  Select only those satellites and sub-types required for each series

        SATID_LOOP4 : DO ISATID = 1,NSATID(ISERIES)

          SATID   = KSATID(ISERIES,ISATID)

          IF(KSERIES(ISERIES) == 2 .AND. SATID > 15) CYCLE ! No H&K bias files
                                                         ! for DMSP-16 onwards

          ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
         ' SATID > NO_SATID + OFFSET'
          IF (SATID > NO_SATID + OFFSET) CALL ABOR1(trim(ERR_MSSG))

          SUBTYPE_LOOP4 : DO ISUBTYPE = 1,NSUBTYPE(ISERIES)

            SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

            ! 1dvar files are only available for TOVS/RTOVS
            IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
             ' NOAA SUBTYPE > NO_SUBTYPE'
              WRITE(NULOUT,*)ERR_MSSG
              CYCLE SUBTYPE_LOOP4
            ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//&
             ' SUBTYPE > NO_SUBTYPE'
              CALL ABOR1(trim(ERR_MSSG))
            END IF

            NX(ISERIES,ISATID,ISUBTYPE) = ITMP2(SATID - OFFSET,SUBTYPE)
            NS(ISERIES,ISATID,ISUBTYPE) = ITMP2A(SATID - OFFSET,SUBTYPE)
            IBCYMD(ISERIES,ISATID,ISUBTYPE) &
                                       = ITMP2B(SATID - OFFSET,SUBTYPE)
            IBCDAT(ISERIES,ISATID,ISUBTYPE) &
                                       = ITMP2C(SATID - OFFSET,SUBTYPE)

!Problem with the initialisation of GOES(not done)for BCCOEF.
!But ISERIES=4 is used in getbias.  need to be corrected!!!!!!
!so temporaly initialise to zero
            IF (ISERIES.EQ.4) THEN
              DO J2=1,JPRED
                DO J1=1,JPTCHAN
                  IF(.NOT.BCCOEF(J1,J2)%MSETUPBCC == JPSETUPB) &
                  CALL ALLOBCCOEF(J1,J2,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  BCCOEF(J1,J2)%DATACO(ISERIES,ISATID,ISUBTYPE) = 0.0
                ENDDO
              ENDDO
            ENDIF

            IF (NX(ISERIES,ISATID,ISUBTYPE) == 0) THEN
              DO J2=1,4
                DO J1=1,NO_CHAN(SATID - OFFSET, SUBTYPE)
                  IF(.NOT.BCCOEF(J1,J2)%MSETUPBCC == JPSETUPB) &
                  CALL ALLOBCCOEF(J1,J2,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  BCCOEF(J1,J2)%DATACO(ISERIES,ISATID,ISUBTYPE)=&
                  TMP4(SATID - OFFSET,SUBTYPE)%DATA4(J1,J2)
                ENDDO
              ENDDO
            ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) >= 0) .AND.&
                    (NX(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
              DO J2=1,NX(ISERIES,ISATID,ISUBTYPE)+1
                DO J1=1,NO_CHAN(SATID - OFFSET, SUBTYPE)
                  IF(.NOT.BCCOEF(J1,J2)%MSETUPBCC == JPSETUPB) &
                  CALL ALLOBCCOEF(J1,J2,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  IF (SIZE(BCCOEF(J1,J2)%DATACO,2) == 0) THEN
                    write(0,*) 'J1,J2,SIZE(BCCOEF): ',J1,J2,SIZE(BCCOEF,1),&
                       SIZE(BCCOEF,2)
                    write(0,*) 'SATID, OFFSET, SIZE(TMP4):',SATID, OFFSET, &
                       SIZE(TMP4,1),SIZE(TMP4,2)
                    write(0,*) 'J1,J2,SIZE(TMP4%DATA4): ',J1,J2,&
                       SIZE(TMP4(SATID - OFFSET,SUBTYPE)%DATA4,1),&
                       SIZE(TMP4(SATID - OFFSET,SUBTYPE)%DATA4,2)
                    write(0,*) 'ISERIES,ISATID,ISUBTYPE, SIZE(DATACO)=',&
                       ISERIES,ISATID,ISUBTYPE, SIZE(BCCOEF(J1,J2)%DATACO,1),&
                       SIZE(BCCOEF(J1,J2)%DATACO,2),&
                       SIZE(BCCOEF(J1,J2)%DATACO,3)
                    write(0,*) 'JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED=',&
                         JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED
                    CALL ABOR1('Some dodgy allocations here')
                 END IF
                  BCCOEF(J1,J2)%DATACO(ISERIES,ISATID,ISUBTYPE)=&
                    TMP4(SATID - OFFSET,SUBTYPE)%DATA4(J1,J2)
                ENDDO
              ENDDO

            ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) == 999) THEN
              DO J2=1,JPRED
                DO J1=1,JPTCHAN
                  IF(.NOT.BCCOEF(J1,J2)%MSETUPBCC == JPSETUPB) &
                  CALL ALLOBCCOEF(J1,J2,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  BCCOEF(J1,J2)%DATACO(ISERIES,ISATID,ISUBTYPE) = 0.0
                ENDDO
              ENDDO
            END IF

            IF (NS(ISERIES,ISATID,ISUBTYPE) == -1) THEN
              DO J2=1,JPSCANX(SATID - OFFSET,SUBTYPE)
                DO J1=1,NO_CHAN(SATID - OFFSET, SUBTYPE)
                  IF(.NOT.SCCOEF(J1,J2,J3)%MSETUPSCC == JPSETUPS) &
                  CALL ALLOSCCOEF(J1,J2,1,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  SCCOEF(J1,J2,1)%DATASO(ISERIES,ISATID,ISUBTYPE)=&
                        TMP5(SATID - OFFSET,SUBTYPE)%DATA5(J1,J2,1)
                ENDDO
              ENDDO
            ELSE IF ((NS(ISERIES,ISATID,ISUBTYPE) >= 0) .AND.&
                    (NS(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
              DO J3=1,NS(ISERIES,ISATID,ISUBTYPE)
               DO J2=1,JPSCANX(SATID - OFFSET,SUBTYPE)
                DO J1=1,NO_CHAN(SATID - OFFSET, SUBTYPE)
                  IF(.NOT.SCCOEF(J1,J2,J3)%MSETUPSCC == JPSETUPS) &
                  CALL ALLOSCCOEF(J1,J2,J3,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  IF (SIZE(SCCOEF(J1,J2,J3)%DATASO,2) == 0) THEN
                    write(0,*) 'J1,J2,J3,SIZE(SCCOEF): ',J1,J2,J3, &
                         SIZE(SCCOEF,1),SIZE(SCCOEF,2),SIZE(SCCOEF,3)
                    write(0,*) 'SATID, OFFSET, SIZE(TMP4):',SATID, OFFSET, &
                       SIZE(TMP5,1),SIZE(TMP5,2)
                    write(0,*) 'J1,J2,J3,SIZE(TMP5%DATA5): ',J1,J2,J3, &
                       SIZE(TMP5(SATID - OFFSET,SUBTYPE)%DATA5,1),&
                       SIZE(TMP5(SATID - OFFSET,SUBTYPE)%DATA5,2),&
                       SIZE(TMP5(SATID - OFFSET,SUBTYPE)%DATA5,3)
                    write(0,*) 'ISERIES,ISATID,ISUBTYPE, SIZE(DATASO)=',&
                       ISERIES,ISATID,ISUBTYPE, &
                       SIZE(SCCOEF(J1,J2,J3)%DATASO,1),&
                       SIZE(SCCOEF(J1,J2,J3)%DATASO,2),&
                       SIZE(SCCOEF(J1,J2,J3)%DATASO,3)
                    write(0,*) 'JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED=',&
                         JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED
                    CALL ABOR1('2: Some dodgy allocations here')
                 END IF
                  
                  SCCOEF(J1,J2,J3)%DATASO(ISERIES,ISATID,ISUBTYPE)=&
                   TMP5(SATID - OFFSET,SUBTYPE)%DATA5(J1,J2,J3)
                ENDDO
               ENDDO
              ENDDO
            ELSE IF (NS(ISERIES,ISATID,ISUBTYPE) == 999) THEN
              DO J3=1,JBAND
               DO J2=1,JPSCAN
                DO J1=1,JPTCHAN
                  IF(.NOT.SCCOEF(J1,J2,J3)%MSETUPSCC == JPSETUPS) &
                  CALL ALLOSCCOEF(J1,J2,J3,JPTSERIES_USED,&  
                                  JPTSATID_USED,JPTSUBTYPE_USED)
                  IF (SIZE(SCCOEF(J1,J2,J3)%DATASO,2) == 0) THEN
                    write(0,*) 'J1,J2,J3,SIZE(SCCOEF): ',J1,J2,J3, &
                         SIZE(SCCOEF,1),SIZE(SCCOEF,2),SIZE(SCCOEF,3)
                    write(0,*) 'ISERIES,ISATID,ISUBTYPE, SIZE(DATASO)=',&
                       ISERIES,ISATID,ISUBTYPE, &
                       SIZE(SCCOEF(J1,J2,J3)%DATASO,1),&
                       SIZE(SCCOEF(J1,J2,J3)%DATASO,2),&
                       SIZE(SCCOEF(J1,J2,J3)%DATASO,3)
                    write(0,*) 'JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED=',&
                         JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED
                    CALL ABOR1('3: Some dodgy allocations here')
                 END IF
                  SCCOEF(J1,J2,J3)%DATASO(ISERIES,ISATID,ISUBTYPE) = 0.0
                ENDDO
               ENDDO
              ENDDO
            END IF

         END DO SUBTYPE_LOOP4
        END DO SATID_LOOP4

        CLOSE(IUTMP)

        DO J = 1, NO_SATID   ! Loop over all possible sat id's
          DO K = 1, NO_SUBTYPE  ! Loop over all possible sub-types
             IF (LLALLOTMP5(J,K)) DEALLOCATE(TMP5(J,K)%DATA5)
             IF (LLP) WRITE(NULOUT,*) 'DEALLOCATE TMP5  FOR  ',J,K
             IF (LLALLOTMP4(J,K)) DEALLOCATE(TMP4(J,K)%DATA4)
             IF (LLP) WRITE(NULOUT,*) 'DEALLOCATE TMP4  FOR  ',J,K
          ENDDO
        ENDDO

        DEALLOCATE(ITMP2)                          
        DEALLOCATE(ITMP2A)
        DEALLOCATE(ITMP2B)
        DEALLOCATE(ITMP2C)
        DEALLOCATE(TMP4)
        DEALLOCATE(TMP5)
        DEALLOCATE(LLALLOTMP5)
        DEALLOCATE(LLALLOTMP4)
        DEALLOCATE(NO_CHAN)
        DEALLOCATE(JPSCANX)

      END DO SERIES_LOOP4

! End of Routine
! --------------

      WRITE(NULOUT,*)'TOVSCODE: SUADVAR completed OK'   
      RETURN

 999  CONTINUE
      CALL ABOR1(trim(ERR_MSSG))

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    ------------------------------------------------------------------

      RETURN
END SUBROUTINE SUADVAR
