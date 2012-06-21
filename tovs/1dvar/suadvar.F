      SUBROUTINE SUADVAR(NLEV,ZLEVS,SATDIM,SUBDIM,
     *                   NSERIES1,NSATID1,NSUBTYPE1,
     *                   KSERIES1,KSATID1,KSUBTYPE1,KPPF)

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
!   IYMD2C

! AUTHOR.
! -------
! Tony McNally (July 95)
! Roger Saunders modified to add a third satellite (Sep 96)
! Roger Saunders modified to add check on bias file version id (Dec 96) 
! Brett Harris modified for new bias predictors (Apr 97)
! and latitude dependent scan correction (May 97), and F90 (Jun 97).
! Rose Munro (July 97) Modified to accept multiple satellite series, 
! id's and subtypes 

      USE YOMLUN, ONLY : NULOUT
      USE DISTIO, ONLY : MRFSFILE

#include "param_1dvar.h"

      INTEGER, PARAMETER :: IUTMP=77

!  Dummy Variables

      INTEGER, INTENT(IN) :: SATDIM
      INTEGER, INTENT(IN) :: SUBDIM
      INTEGER, INTENT(IN) :: NSERIES1
      INTEGER, INTENT(IN) :: NSATID1(NSERIES1)
      INTEGER, INTENT(IN) :: NSUBTYPE1(NSERIES1)
      INTEGER, INTENT(IN) :: KSERIES1(NSERIES1)
      INTEGER, INTENT(IN) :: KSATID1(NSERIES1,SATDIM)
      INTEGER, INTENT(IN) :: KSUBTYPE1(NSERIES1,SUBDIM)

      INTEGER, INTENT(IN)  :: KPPF
      INTEGER, INTENT(OUT) :: NLEV
      REAL   , INTENT(OUT) :: ZLEVS(JPRTLEV)

!  External Routines

      INTEGER, EXTERNAL :: IYMD2C

!  Common Blocks

#include "data_files.h"
#include "combker.h"
#include "comtber.h"
#include "combcor.h"
#include "comscor.h"
#include "comauxrt.h"
#include "comauxdv.h"
#include "comfmch.h"
#include "com1dch.h"
#include "comidsat.h"
#include "cplevs.h"

!  Local Variables
 
      ! Temporary arrays for storing complete data arrays before selection
      INTEGER, ALLOCATABLE, DIMENSION(:)       :: ITMP1
      INTEGER, ALLOCATABLE, DIMENSION(:,:)     :: ITMP2
      INTEGER, ALLOCATABLE, DIMENSION(:,:)     :: ITMP2A
      INTEGER, ALLOCATABLE, DIMENSION(:,:)     :: ITMP2B
      INTEGER, ALLOCATABLE, DIMENSION(:,:)     :: ITMP2C
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:)   :: ITMP3
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:)   :: ITMP3A
      INTEGER, ALLOCATABLE, DIMENSION(:,:,:,:) :: ITMP4

      REAL, ALLOCATABLE, DIMENSION(:,:)        :: TMP2
      REAL, ALLOCATABLE, DIMENSION(:,:,:)      :: TMP3
      REAL, ALLOCATABLE, DIMENSION(:,:,:)      :: TMP3A
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:)    :: TMP4
      REAL, ALLOCATABLE, DIMENSION(:,:,:,:,:)  :: TMP5

      ! Number of satellite id's and offset, subtypes and channels in each file
      INTEGER :: NO_SATID, OFFSET, NO_SUBTYPE
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: NO_CHAN

      ! Actual satellite series number id and subtype 
      INTEGER :: SERIES, SATID, SUBTYPE 

      ! Indices used for arrays of pointers
      INTEGER :: ISERIES,ISATID,ISUBTYPE,ITYP,ICHAN
  
      ! Other counter variables
      INTEGER :: I,J,K,L,IB,ICH,ISATDUM,ISUBDUM

      ! Error flag
      INTEGER :: IERR

      ! Date variables
      REAL    :: ZYY,ZMM,ZDD

      CHARACTER(LEN=3)  :: CBIASF, CNPRED, CNBAND
      CHARACTER(LEN=6)  :: CHECK = '      '
      CHARACTER(LEN=17) :: CSHEAD
      INTEGER :: NBIASF, BIAS_SATID, BIAS_SUBTYPE
      INTEGER :: JX, JS, JBCYMD, JBCDAT
      REAL    :: X1, X2, X3, X4, X5
      LOGICAL :: LEXIST

      CHARACTER(LEN=255) :: filename
      CHARACTER(LEN=255) :: err_mssg


! Start of Routine
! ----------------

! Construct vector of NESDIS pressure levels
! ------------------------------------------

      PLEVS(1:JPRTLEV) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0,
     *                     10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,
     *                     85.0,100.0,115.0,135.0,150.0,200.0,250.0,
     *                     300.0,350.0,400.0,430.0,475.0,500.0,
     *                     570.0,620.0,670.0,700.0,780.0,850.0,
     *                     920.0,950.0,1000.0/)


! Check maximum number of series, satellites and subtypes
! -------------------------------------------------------

      IF (NSERIES1 > JPTSERIES_USED) 
     *CALL ABOR1('TOVSCODE - SUADVAR: NSERIES1 > JPTSERIES_USED')

      IF (SATDIM > JPTSATID_USED)
     *CALL ABOR1('TOVSCODE - SUADVAR: SATDIM > JPTSATID_USED')

      IF (SUBDIM > JPTSUBTYPE_USED)
     *CALL ABOR1('TOVSCODE - SUADVAR: SUBDIM > JPTSUBTYPE_USED')

! Construct DLP and DP arrays for thickness and TCW calculations
! --------------------------------------------------------------
 
      DLP(1:JPRTLEV-1) = LOG(PLEVS(2:JPRTLEV)) - LOG(PLEVS(1:JPRTLEV-1))
      DP(1:JPRTLEV-1)  = PLEVS(2:JPRTLEV) - PLEVS(1:JPRTLEV-1)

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
        DO ISATID = 1, NSATID(ISERIES)       
          DO ISUBTYPE = 1, NSUBTYPE(ISERIES)
            KSERIES(ISERIES) = KSERIES1(ISERIES)
            KSATID(ISERIES,ISATID) = KSATID1(ISERIES,ISATID)
            KSUBTYPE(ISERIES,ISUBTYPE) = KSUBTYPE1(ISERIES,ISUBTYPE) 
          END DO
        END DO
      END DO

      CALL RTTVI(IERR,KPPF,NSERIES,NSATID,NSUBTYPE,
     *KSERIES,KSATID,KSUBTYPE,JPTSERIES_USED,JPTSATID_USED,
     *JPTSUBTYPE_USED)

      NLEV = JPRTLEV
      ZLEVS(1:NLEV) = PLEVS(1:NLEV)*100.0  ! Convert to Pa
                                                     
! Set up dummy cloud,ozone and emissivity parameters
! --------------------------------------------------

      YEMIS = 1.0              ! Surface emissivity
      YNCLD = 0.0              ! Cloud amount
      YPCLD = 500.0            ! Cloud pressure
      YOZONE = 347.0           ! Total column ozone in DU
      KSURF(1) = 1             ! RTTOV surface type (dummy)     
      PANGS(1) = 0.0             

! Open and read background error covariance matrix
! ------------------------------------------------------------------

      CALL MRFSFILE('fcbkerr.dat', filename)

      ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'

      OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',
     *  STATUS='OLD',FILE=trim(filename),ERR=999)

      DO I=1, JPTLNPF-5
        READ(IUTMP,1) FCBKERR(I,1:JPTLNPF-5), X1, X2, X3, X4, X5
      ENDDO
 1    FORMAT(6E13.6)

      CLOSE(IUTMP)

! Open and read random TB errors for all satellites
! -------------------------------------------------

      SERIES_LOOP1 : DO ISERIES = 1, NSERIES  ! Loop over all possible satellite series

        SERIES = KSERIES(ISERIES)

        IF (SERIES == 2) CYCLE SERIES_LOOP1   ! Exclude DMSP so far

        CALL MRFSFILE(RMTBERR_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'
        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *    FILE=trim(filename), ERR=999)

        NO_SATID   = 999
        OFFSET     = 999
        NO_SUBTYPE = 999

        READ(IUTMP,*)NO_SATID, OFFSET, NO_SUBTYPE
        ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *  ' FILE DESCRIPTION PROBLEM'
        IF ((NO_SATID == 999) .OR. (OFFSET == 999) .OR. 
     *  (NO_SUBTYPE == 999)) CALL ABOR1(trim(ERR_MSSG))
          
        ALLOCATE(TMP4(NO_SATID,NO_SUBTYPE,JPTTYPS,JPTCHAN))
        ALLOCATE(NO_CHAN(NO_SATID,NO_SUBTYPE))

        TMP4 = 0
        NO_CHAN = 0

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

            DO L = 1, JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
              READ(IUTMP,*)
              READ(IUTMP,2) TMP4(J,K,L,1:NO_CHAN(J,K))
            END DO
          END DO

        END DO

        SATID_LOOP1 : DO ISATID = 1, NSATID(ISERIES)

          SATID   = KSATID(ISERIES,ISATID)
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *    ' SATID > NO_SATID + OFFSET'
          IF (SATID > NO_SATID + OFFSET) CALL ABOR1(trim(ERR_MSSG))

          SUBTYPE_LOOP1 : DO ISUBTYPE = 1, NSUBTYPE(ISERIES)

            SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)
            ! 1dvar files are only available for TOVS/RTOVS
            IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *        ' NOAA SUBTYPE > NO_SUBTYPE'
              WRITE(NULOUT,*)ERR_MSSG
              CYCLE SUBTYPE_LOOP1
            ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *        ' SUBTYPE > NO_SUBTYPE'
              CALL ABOR1(trim(ERR_MSSG))
            END IF

            RMTBERR(ISERIES,ISATID,ISUBTYPE,1:JPTTYPS,
     *      1:NO_CHAN(SATID - OFFSET, SUBTYPE))=
     *      TMP4(SATID - OFFSET,SUBTYPE,1:JPTTYPS,
     *      1:NO_CHAN(SATID - OFFSET, SUBTYPE))

           END DO SUBTYPE_LOOP1
        END DO SATID_LOOP1

        CLOSE(IUTMP)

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

        CALL MRFSFILE(CSTLIM_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'
        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',
     *    STATUS='OLD',FILE=trim(filename),ERR=999)
 
        NO_SUBTYPE = 999
        READ(IUTMP,*)NO_SUBTYPE

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *  ' FILE DESCRIPTION PROBLEM'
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
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *      ' NOAA SUBTYPE > NO_SUBTYPE'
            WRITE(NULOUT,*)ERR_MSSG
            CYCLE SUBTYPE_LOOP2
          ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *      ' SUBTYPE > NO_SUBTYPE'
            CALL ABOR1(trim(ERR_MSSG))
          END IF

          CSTLIM(ISERIES,ISUBTYPE,1:NO_CHAN(1,SUBTYPE))=
     *    TMP2(SUBTYPE,1:NO_CHAN(1,SUBTYPE))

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

        CALL MRFSFILE(CHANSPEC_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'
        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',
     *    STATUS='OLD',FILE=trim(filename), ERR=999)

        NO_SATID   = 999
        OFFSET     = 999
        NO_SUBTYPE = 999

        READ(IUTMP,*)NO_SATID, OFFSET, NO_SUBTYPE
        ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *  ' FILE DESCRIPTION PROBLEM'
        IF ((NO_SATID == 999) .OR. (OFFSET == 999) .OR. 
     *  (NO_SUBTYPE == 999)) CALL ABOR1(trim(ERR_MSSG))
          
        ALLOCATE(ITMP2(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP3(NO_SATID,NO_SUBTYPE,JPTCHAN))
        ALLOCATE(ITMP3A(NO_SATID,NO_SUBTYPE,JPTTYPS))
        ALLOCATE(ITMP4(NO_SATID,NO_SUBTYPE,JPTTYPS,JPTCHAN))
        ITMP2  = 0
        ITMP3  = 0
        ITMP3A = 0
        ITMP4  = 0

        DO J = 1, NO_SATID

          READ(IUTMP,*) ISATDUM
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SATID PROBLEM'
          IF (J + OFFSET /= ISATDUM) CALL ABOR1(trim(ERR_MSSG))

          DO K = 1, NO_SUBTYPE

            READ(IUTMP,*) ISUBDUM
            ERR_MSSG = 'TOVSCODE: '//trim(filename)//' SUBTYPE PROBLEM'
            IF (K /= ISUBDUM) CALL ABOR1(trim(ERR_MSSG))

            READ(IUTMP,*)
            READ(IUTMP,10) ITMP2(J,K)
 10         FORMAT(I7)
            READ(IUTMP,11) ITMP3(J,K,1:ITMP2(J,K))
 11         FORMAT(10I7)
            DO L = 1, JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
              READ(IUTMP,*)
              READ(IUTMP,10) ITMP3A(J,K,L)
              READ(IUTMP,11) ITMP4(J,K,L,1:ITMP3A(J,K,L))
            END DO
          END DO

        END DO
   
        SATID_LOOP3 : DO ISATID = 1, NSATID(ISERIES)

          SATID   = KSATID(ISERIES,ISATID)
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *    ' SATID > NO_SATID + OFFSET'
          IF (SATID > NO_SATID + OFFSET) CALL ABOR1(trim(ERR_MSSG))

          SUBTYPE_LOOP3 : DO ISUBTYPE = 1, NSUBTYPE(ISERIES)

            SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)
            ! 1dvar files are only available for TOVS/RTOVS
            IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *        ' NOAA SUBTYPE > NO_SUBTYPE'
              WRITE(NULOUT,*)ERR_MSSG
              CYCLE SUBTYPE_LOOP3
            ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *        ' SUBTYPE > NO_SUBTYPE'
              CALL ABOR1(trim(ERR_MSSG))
            END IF

            NFMCHAN(ISERIES,ISATID,ISUBTYPE) = 
     *      ITMP2(SATID - OFFSET,SUBTYPE)
            KFMCHAN(ISERIES,ISATID,ISUBTYPE,
     *      1:NFMCHAN(ISERIES,ISATID,ISUBTYPE)) =
     *      ITMP3(SATID - OFFSET,SUBTYPE,
     *      1:ITMP2(SATID - OFFSET,SUBTYPE))
 
            DO ITYP = 1, JPTTYPS
              N1DCHAN(ISERIES,ISATID,ISUBTYPE,ITYP) = 
     *        ITMP3A(SATID - OFFSET,SUBTYPE,ITYP)
              K1DCHAN(ISERIES,ISATID,ISUBTYPE,ITYP, 
     *        1:N1DCHAN(ISERIES,ISATID,ISUBTYPE,ITYP)) =
     *        ITMP4(SATID - OFFSET,SUBTYPE,ITYP,
     *        1:ITMP3A(SATID - OFFSET,SUBTYPE,ITYP))
            END DO
          END DO SUBTYPE_LOOP3
        END DO SATID_LOOP3
 
        CLOSE(IUTMP)

        DEALLOCATE(ITMP2)
        DEALLOCATE(ITMP3)
        DEALLOCATE(ITMP3A)
        DEALLOCATE(ITMP4)

      END DO SERIES_LOOP3

! Open and read TB bias correction coefficients
! ---------------------------------------------

      SERIES_LOOP4 : DO ISERIES = 1, NSERIES ! Loop over all possible satellite series

        SERIES = KSERIES(ISERIES)

        IF (SERIES == 2) CYCLE SERIES_LOOP4  ! Exclude DMSP so far

        CALL MRFSFILE(BCOR_FILE(SERIES), filename)

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//' FILE OPEN PROBLEM'

        OPEN(IUTMP,FORM='FORMATTED',ACTION='READ',
     *    STATUS='OLD',FILE=trim(filename),ERR=999)

        NO_SATID   = 999
        OFFSET     = 999
        NO_SUBTYPE = 999

        READ(IUTMP,*)NO_SATID, OFFSET, NO_SUBTYPE

        ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *  ' FILE DESCRIPTION PROBLEM'
        IF ((NO_SATID == 999) .OR. (OFFSET == 999) .OR. 
     *  (NO_SUBTYPE == 999)) CALL ABOR1(trim(ERR_MSSG))
          
        ALLOCATE(ITMP2(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP2A(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP2B(NO_SATID,NO_SUBTYPE))
        ALLOCATE(ITMP2C(NO_SATID,NO_SUBTYPE))
        ALLOCATE(TMP4(JPTCHAN,JPRED,NO_SATID,NO_SUBTYPE))
        ALLOCATE(TMP5(JPTCHAN,18,JBAND,NO_SATID,NO_SUBTYPE))
        ALLOCATE(NO_CHAN(NO_SATID,NO_SUBTYPE))
        ITMP2  = 0
        ITMP2A = 0
        ITMP2B = 0
        ITMP2C = 0
        TMP4   = 0
        TMP5   = 0
        NO_CHAN = 0

        JX = 0
        JS = 0

        DO J = 1, NO_SATID   ! Loop over all possible sat id's

          DO K = 1, NO_SUBTYPE  ! Loop over all possible sub-types
 
            READ(IUTMP,*)
            READ(IUTMP,110)BIAS_SATID,BIAS_SUBTYPE,NO_CHAN(J,K),
     *      ZYY,ZMM,ZDD,CBIASF,CNPRED
 110        FORMAT
     *      (1X,I2,1X,I2,1X,I3,1X,F7.0,1X,F4.0,1X,F4.0,1X,A3,2X,A3)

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
              IF ((JX /= 999) .AND. (JX > 0)) 
     &        WRITE(NULOUT,*)
     &        'USING MODEL BIAS PREDICTORS, NX = ', ABS(JX)
              IF (JX < 0) WRITE(NULOUT,*) 'ADJOINT BIAS CORRECTION ON'
            ENDIF
            IF ((ABS(JX) >= JPRED) .AND. (JX /= 999)) 
     &      CALL ABOR1('TOO MANY BIAS PREDICTORS IN BCOR.DAT:ABORTING')

            JBCYMD = MOD(NINT(ZYY),100)*10000+NINT(ZMM)*100+NINT(ZDD)
            JBCDAT = IYMD2C(JBCYMD)

            READ(IUTMP,*)
            IF (JX == 0) THEN
              DO L = 1, NO_CHAN(J,K)
                READ(IUTMP,20) ICH, TMP4(L,1:4,J,K)
 20             FORMAT(I3,4F12.4)
              END DO
            ELSE IF ((JX >= 0) .AND. (JX /= 999)) THEN
              DO L = 1, NO_CHAN(J,K)
                READ(IUTMP,21) ICH, TMP4(L,1:ABS(JX)+1,J,K)
 21             FORMAT(I3,8F16.8)
              END DO
            END IF

            READ(IUTMP,25) CSHEAD, CNBAND
 25         FORMAT(1X,A17,1X,A3)
            IF (CNBAND(1:3) == '   ') THEN
              JS = -1
              WRITE(NULOUT,*) 'USING GLOBAL SCAN CORRECTION'
            ELSE
              READ(CNBAND,'(I3)') JS
              IF  (JS == 999) WRITE(NULOUT,*)'NOT USING SCAN CORRECTION'
              IF ((JS /= 999) .AND. (JS >= 0)) WRITE(NULOUT,*) 
     *        'USING BANDED SCAN CORRECTION, NS = ', JS
            END IF
            IF ((JS > JBAND) .AND. (JS /= 999)) THEN
              CALL ABOR1('TOO MANY SCAN BANDS IN BCOR.DAT:ABORTING')
            END IF

            IF (JS == -1) THEN
              DO L = 1, NO_CHAN(J,K)
                READ(IUTMP,30) ICH, TMP5(L,1:18,1,J,K)
 30             FORMAT(I3,18F6.2)
              END DO
            ELSE IF ((JS >= 0) .AND. (JS /= 999)) THEN
              DO L = 1, NO_CHAN(J,K)
                DO IB=1, JS
                  READ(IUTMP,30) ICH, TMP5(L,1:18,IB,J,K)
                END DO
              END DO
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
          SATID   = KSATID(ISERIES,ISATID)
          ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *    ' SATID > NO_SATID + OFFSET'
          IF (SATID > NO_SATID + OFFSET) CALL ABOR1(trim(ERR_MSSG))

          SUBTYPE_LOOP4 : DO ISUBTYPE = 1,NSUBTYPE(ISERIES)

            SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

            ! 1dvar files are only available for TOVS/RTOVS
            IF ((SERIES == 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *        ' NOAA SUBTYPE > NO_SUBTYPE'
              WRITE(NULOUT,*)ERR_MSSG
              CYCLE SUBTYPE_LOOP4
            ELSE IF ((SERIES /= 1) .AND. (SUBTYPE > NO_SUBTYPE)) THEN
              ERR_MSSG = 'TOVSCODE: '//trim(filename)//
     *        ' SUBTYPE > NO_SUBTYPE'
              CALL ABOR1(trim(ERR_MSSG))
            END IF

            NX(ISERIES,ISATID,ISUBTYPE) = ITMP2(SATID - OFFSET,SUBTYPE)
            NS(ISERIES,ISATID,ISUBTYPE) = ITMP2A(SATID - OFFSET,SUBTYPE)
            IBCYMD(ISERIES,ISATID,ISUBTYPE) 
     *                                  = ITMP2B(SATID - OFFSET,SUBTYPE)
            IBCDAT(ISERIES,ISATID,ISUBTYPE) 
     *                                  = ITMP2C(SATID - OFFSET,SUBTYPE)

            IF (NX(ISERIES,ISATID,ISUBTYPE) == 0) THEN
              BCCOEF(1:NO_CHAN(SATID - OFFSET, SUBTYPE),1:4,
     *        ISERIES,ISATID,ISUBTYPE)=
     *        TMP4(1:NO_CHAN(SATID - OFFSET, SUBTYPE),1:4,
     *        SATID - OFFSET,SUBTYPE)
            ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) >= 0) .AND.
     *               (NX(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
              BCCOEF(1:NO_CHAN(SATID - OFFSET, SUBTYPE),
     *        1:NX(ISERIES,ISATID,ISUBTYPE)+1,ISERIES,ISATID,ISUBTYPE)=
     *        TMP4(1:NO_CHAN(SATID - OFFSET, SUBTYPE),
     *        1:NX(ISERIES,ISATID,ISUBTYPE)+1,SATID - OFFSET,SUBTYPE)
            ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) == 999) THEN
              BCCOEF(:,:,ISERIES,ISATID,ISUBTYPE) = 0.0
            END IF

            IF (NS(ISERIES,ISATID,ISUBTYPE) == -1) THEN
              SCCOEF(1:NO_CHAN(SATID - OFFSET, SUBTYPE),1:18,1,
     *        ISERIES,ISATID,ISUBTYPE)=
     *        TMP5(1:NO_CHAN(SATID - OFFSET, SUBTYPE),1:18,1,
     *        SATID - OFFSET,SUBTYPE)
            ELSE IF ((NS(ISERIES,ISATID,ISUBTYPE) >= 0) .AND.
     *               (NS(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
              SCCOEF(1:NO_CHAN(SATID - OFFSET, SUBTYPE),1:18,
     *        1:NS(ISERIES,ISATID,ISUBTYPE),
     *        ISERIES,ISATID,ISUBTYPE)=
     *        TMP5(1:NO_CHAN(SATID - OFFSET, SUBTYPE),1:18,
     *        1:NS(ISERIES,ISATID,ISUBTYPE),SATID - OFFSET,SUBTYPE)
            ELSE IF (NS(ISERIES,ISATID,ISUBTYPE) == 999) THEN
              SCCOEF(:,:,:,ISERIES,ISATID,ISUBTYPE) = 0.0
            END IF

          END DO SUBTYPE_LOOP4
        END DO SATID_LOOP4

        CLOSE(IUTMP)

        DEALLOCATE(ITMP2)                          
        DEALLOCATE(ITMP2A)
        DEALLOCATE(ITMP2B)
        DEALLOCATE(ITMP2C)
        DEALLOCATE(TMP4)
        DEALLOCATE(TMP5)
        DEALLOCATE(NO_CHAN)

      END DO SERIES_LOOP4

! End of Routine
! --------------

      WRITE(NULOUT,*)'TOVSCODE: SUADVAR completed OK'   
      RETURN

 999  CALL ABOR1(trim(ERR_MSSG))

      RETURN
      END SUBROUTINE SUADVAR                                   

