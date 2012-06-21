      SUBROUTINE GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCPOS,P1DIN,PROF,
     *                   NDVCH,KDVCH,BCOR,IFAIL)

!     ROUTINE.
!     --------
!     GETBIAS

!     PURPOSE.
!     --------
!     ROUTINE CALLED BY ADVAR TO GENERATE BIAS CORRECTIONS TO
!     BE APPLIED TO MEASURED BRIGHTNESS TEMPERATURES             

!     INTERFACE.
!     ----------
!     CALL GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCPOS,P1DIN,PROF,
!     NDVCH,KDVCH,BCOR,IFAIL)

!     INPUT.
!     ------
!     ISERIES  - satellite series index from available list
!     ISATID   - satellite id index from available list
!     ISUBTYPE - satellite subtype index from available list
!     P1DIN    - array of TOVS measurement data             
!     PROF     - model profile
!     KDVCH    - indices of TOVS channels used in 1DVAR 

!     OUTPUT.
!     -------
!     BCOR    - bias corrections                 
!     KSCPOS  - minibox (scan) number   
!     IFAIL   - Error code set to 999 if bad scan angle or bias coeffs
!               or no MSU data

!     EXTERNALS.
!     ----------
!     FUNCTION SCORR(LAT,KCHAN,KSCPOS,ISERIES,ISATID,ISUBTYPE) ! returns scan correction
!     FUNCTION IYMD2C(YYMMDD)                                  ! converts date (to Julian?)
!     SUBROUTINE GETPRED(NX,PRED,PROF)                         ! gets bias predictors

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
      REAL,    INTENT(IN)  :: PROF(JPTLNPF)
      REAL,    INTENT(OUT) :: BCOR(NDVCH)

!  External Functions

      INTEGER, EXTERNAL :: IYMD2C
      REAL,    EXTERNAL :: SCORR

!  Common Blocks

#include "comidsat.h"
#include "combcor.h"
#include "comscor.h"

!  Local Variables

      INTEGER :: IND1(30) = (/1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,
     *                        1,2,3,4,5,6,1,2,3,4,5,6/)
      INTEGER :: IND2(6)  = (/1,2,3,1,2,3/)

      INTEGER :: ITVYMD, ITVDAT, ISCAN, I1, I2, JCH
      REAL    :: BCHECK, LAT
      INTEGER :: KNPF, KLENPF

      REAL    :: PRED(JPRED)

! Start of Routine
! ----------------

! Calculate radiance bias for sounding
! ------------------------------------

      ITVYMD = MOD(NINT(P1DIN(2)),100)*10000 + NINT(P1DIN(3))*100
     *         + NINT(P1DIN(4))
      ITVDAT = IYMD2C(ITVYMD)
      IF (ABS(IBCDAT(ISERIES,ISATID,ISUBTYPE)-ITVDAT) > 90) THEN
        WRITE(NULOUT,*) 'BIAS FILE DATES PROBLEM:ABORTING'
        WRITE(NULOUT,*) 
     *  'COEFFICIENTS DATE:', IBCYMD(ISERIES,ISATID,ISUBTYPE)
        WRITE(NULOUT,*) 'DATA DATE:', ITVYMD
        CALL ABOR1('TOVCODE: BIAS FILE DATE PROBLEM')
      ENDIF

!  Get scan position

      KSCPOS = 0
      ISCAN = INT(P1DIN(13))

      SELECT CASE(KSERIES(ISERIES))
      CASE (1)
        IF (KSUBTYPE(ISERIES,ISUBTYPE) == 2) THEN  ! RTOVS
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
      CASE DEFAULT 
        KSCPOS = 999
      END SELECT

      LAT = P1DIN(8)          ! Latitude for scan band correction

!  Calculate bias correction

      BCOR(:) = 0.0      
      BCHECK  = 0.0

      IF (NX(ISERIES,ISATID,ISUBTYPE) == 0) THEN          ! Old MSU Predictors
        PRED(1:3) = P1DIN(102:104)
!       Check MSU data is valid
        IF ((PRED(1) > 350.0) .OR. (PRED(1) < 150.0)) IFAIL = 999
        IF ((PRED(2) > 350.0) .OR. (PRED(2) < 150.0)) IFAIL = 999
        IF ((PRED(3) > 350.0) .OR. (PRED(3) < 150.0)) IFAIL = 999
        IF (IFAIL == 999) THEN
          WRITE(NULOUT,*) ' *** MSU DATA MISSING ***'
          RETURN
        ENDIF
        DO JCH=1, NDVCH
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) +
     *    SUM(BCCOEF(KDVCH(JCH),1:3,ISERIES,ISATID,ISUBTYPE)
     *    *PRED(1:3)) + BCCOEF(KDVCH(JCH),4,ISERIES,ISATID,
     *    ISUBTYPE)  
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO

      ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) >=   0) .AND. ! New Bias Predictors
     *         (NX(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
        KNPF = 1
        KLENPF = JPTLNPF
        CALL GETPRED(NX(ISERIES,ISATID,ISUBTYPE),
     *               KNPF,KLENPF,PROF,
     *               PRED(1:NX(ISERIES,ISATID,ISUBTYPE)))
        DO JCH=1, NDVCH
          BCOR(JCH) = 
     *    SCORR(LAT,KDVCH(JCH),KSCPOS,ISERIES,ISATID,ISUBTYPE) +
     *    SUM(BCCOEF(KDVCH(JCH),1:NX(ISERIES,ISATID,ISUBTYPE),ISERIES,
     *    ISATID,ISUBTYPE)*PRED(1:NX(ISERIES,ISATID,ISUBTYPE))) + 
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
        WRITE(NULOUT,*) 
     *  ' BIAS COEFFICIENTS ZERO FOR SERIES, SATID AND SUBTYPE:',
     *  KSERIES(ISERIES), KSATID(ISERIES,ISATID), 
     *  KSUBTYPE(ISERIES,ISUBTYPE)
        IFAIL = 999
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE GETBIAS



