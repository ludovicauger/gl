      SUBROUTINE GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCPOS,P1DIN,PAV,
     *                   PSSV,NDVCH,KDVCH,BCOR,PRED,IFAIL)
! force compile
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

      USE YOMLUN , ONLY : NULOUT

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: NDVCH
      INTEGER, INTENT(IN)  :: ISERIES,ISATID,ISUBTYPE
      INTEGER, INTENT(IN)  :: KDVCH(NDVCH)
      INTEGER, INTENT(OUT) :: IFAIL
      INTEGER, INTENT(OUT) :: KSCPOS
      REAL,    INTENT(IN)  :: P1DIN(N1DIN)
      REAL,    INTENT(IN)  :: PAV(JPRTLEV,JPRTAV)
      REAL,    INTENT(IN)  :: PSSV(JPRTSSV)
      REAL,    INTENT(OUT) :: BCOR(NDVCH)
      REAL,    INTENT(OUT) :: PRED(JPRED,1)

!  External Functions

      INTEGER, EXTERNAL :: IYMD2CD
      REAL,    EXTERNAL :: SCORR

!  Common Blocks

#include "comidsat.h"
#include "combcor.h"
#include "comscor.h"

!  Local Variables

      INTEGER :: IND1(30) = (/1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,
     *                        1,2,3,4,5,6,1,2,3,4,5,6/)
      INTEGER :: IND2(6)  = (/1,2,3,1,2,3/)

      INTEGER :: ITVYMD, ITVDAT, ISCAN, I1, I2, JCH, IRET
      REAL    :: BCHECK, LAT
      INTEGER :: KNPF,IERRC,I
      LOGICAL :: LLFIRST=.TRUE.
      DATA IERRC/0/
      SAVE IERRC


! Start of Routine
! ----------------

      IFAIL=0

! Calculate radiance bias for sounding
! ------------------------------------
      ITVYMD = NINT(P1DIN(2))*10000 + NINT(P1DIN(3))*100
     *         + NINT(P1DIN(4))
      ITVDAT = IYMD2CD(ITVYMD,IRET)
      IF (IRET.NE.0 .OR.
     & ABS(IBCDAT(ISERIES,ISATID,ISUBTYPE)-ITVDAT) > 150) THEN

       IF(IERRC.NE.999)THEN

        WRITE(NULOUT,*)' BIAS OUT OF DATE ',
     *  'COEFFICIENTS DATE:', IBCYMD(ISERIES,ISATID,ISUBTYPE)
        WRITE(NULOUT,*) 'DATA DATE:', ITVYMD

        WRITE(0,*)' BIAS OUT OF DATE ',
     *  'COEFFICIENTS DATE:', IBCYMD(ISERIES,ISATID,ISUBTYPE)
        WRITE(0,*) 'DATA DATE:', ITVYMD


       ENDIF
 
        SELECT CASE(KSERIES(ISERIES))
        CASE (1)
          IF(IERRC.NE.999)WRITE(NULOUT,*)('TOVS BIAS FILE DATES ')
          IF(IERRC.NE.999)WRITE(0,*)(' TOVS BIAS FILE DATES PROBLEM')
        CASE (2)
          IF(IERRC.NE.999)WRITE(NULOUT,*)(' DMSP BIAS FILE DATES ')
          IF(IERRC.NE.999)WRITE(0,*)(' DMSP BIAS FILE DATES PROBLEM')
        CASE (3)
          IF(IERRC.NE.999)WRITE(NULOUT,*)(' METEO BIAS FILE DATES')
          IF(IERRC.NE.999)WRITE(0,*)(' METEOSAT BIAS FILE DATES PROB')
        CASE (4)
          IF(IERRC.NE.999)WRITE(NULOUT,*)(' GOES BIAS FILE DATES ')
          IF(IERRC.NE.999)WRITE(0,*)(' GOES BIAS FILE DATES PROB')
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
      CASE (1)
        IF (KSUBTYPE(ISERIES,ISUBTYPE) == 3) THEN  ! level-1c
          ISCAN = NINT(P1DIN(13))
          KSCPOS = ISCAN
          IF ((ISCAN > 90) .OR. (ISCAN < 1)) THEN
            WRITE(NULOUT,*)
     *      'UNRECOGNIZED LEVEL-1C SCAN POSITION: ISCAN ', ISCAN
            CALL ABOR1('TOVCODE: LEVEL-1C SCAN PROBLEM')
          ENDIF
        ELSE IF (KSUBTYPE(ISERIES,ISUBTYPE) == 2) THEN  ! RTOVS
          ISCAN = MOD(ISCAN,100)
          IF ((ISCAN > 56) .OR. (ISCAN < 1)) THEN
            WRITE(NULOUT,*) 
     *      'UNRECOGNIZED SCAN POSITION: ISCAN ', ISCAN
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

!  dmsp pred in p1din

      DO  I=1,4
      PRED(I,1)=P1DIN(13+I)
      ENDDO

!     write(0,*)'getbias ', KDVCH(1),NX(ISERIES,ISATID,ISUBTYPE),
!    * ISERIES,ISATID,ISUBTYPE,KSCPOS,NDVCH
!     write(0,*)'... ', BCCOEF(KDVCH(1),NX(ISERIES,ISATID,ISUBTYPE),
!    *    ISERIES,ISATID,ISUBTYPE)

        DO JCH=1, NDVCH
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) +
     *    SUM(BCCOEF(KDVCH(JCH),1:NX(ISERIES,ISATID,ISUBTYPE),ISERIES,
     *    ISATID,ISUBTYPE)*PRED(1:NX(ISERIES,ISATID,ISUBTYPE),1)) + 
     *    BCCOEF(KDVCH(JCH),NX(ISERIES,ISATID,ISUBTYPE)+1,ISERIES,
     *    ISATID,ISUBTYPE)  
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO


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
        DO JCH=1, NDVCH
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) +
     *    SUM(BCCOEF(KDVCH(JCH),1:3,ISERIES,ISATID,ISUBTYPE)
     *    *PRED(1:3,1)) + BCCOEF(KDVCH(JCH),4,ISERIES,ISATID,
     *    ISUBTYPE)  
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO

      ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) >=   0) .AND. ! New Bias Predictors
     *         (NX(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
        KNPF = 1
        CALL GETPRED(NX(ISERIES,ISATID,ISUBTYPE),
     *               KNPF,PAV,PSSV,PRED)
        DO JCH=1, NDVCH
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) +
     *    SUM(BCCOEF(KDVCH(JCH),1:NX(ISERIES,ISATID,ISUBTYPE),ISERIES,
     *    ISATID,ISUBTYPE)*PRED(1:NX(ISERIES,ISATID,ISUBTYPE),1)) + 
     *    BCCOEF(KDVCH(JCH),NX(ISERIES,ISATID,ISUBTYPE)+1,ISERIES,
     *    ISATID,ISUBTYPE)  
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO

      ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) < 0) THEN  ! New Bias Predictors - do scan only.
        DO JCH=1, NDVCH
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) 
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO

      ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) == 999) THEN   ! No Bias Predictors
        DO JCH=1, NDVCH                                   ! Scan correction only
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE)
        ENDDO
      ENDIF

      IF ((NX(ISERIES,ISATID,ISUBTYPE) /= 999) .AND. 
     *                         (BCHECK == 0.0)) THEN
        IF(LLFIRST) THEN
          WRITE(NULOUT,*) 
     *     ' BIAS COEFFICIENTS ZERO FOR SERIES, SATID AND SUBTYPE:',
     *     KSERIES(ISERIES), KSATID(ISERIES,ISATID), 
     *     KSUBTYPE(ISERIES,ISUBTYPE)
          LLFIRST = .FALSE.
        ENDIF
        IFAIL = 999
      ENDIF

      END SELECT

! End of Routine
! --------------

      RETURN
      END SUBROUTINE GETBIAS



