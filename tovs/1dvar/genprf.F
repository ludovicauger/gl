      SUBROUTINE GENPRF(LEXT,ISERIES,ISUBTYPE,P1DIN,NLEV,
     *                  PTSAT,PHUSAT,POZSAT,PPSSAT,PTSSAT,
     *                  PT2SAT,PHU2SAT,PLSSAT,PU10SAT,
     *                  PV10SAT,NCHAN,KCHAN,PAVX,PSAV,
     *                  PSSV,PCV,PEMIS)

! ROUTINE.
! --------
!     GENPRF

! PURPOSE.
! --------
!     ROUTINE CALLED BY ADVAR TO GENERATE BACKGROUND PROFILE
!     FROM THE INPUT PROVIDED (BY IFS) AND EXTRAPOLATE TO 0.1 HPa

! INTERFACE.
! ----------
!     CALL GENPRF(LEXT,ISERIES,ISUBTYPE,P1DIN,NLEV,PTSAT,
!    *            PHUSAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PLSSAT,
!    *            NCHAN,KCHAN,PAVX,PSAV,PSSV,PCV,PEMIS)

! INPUT.
! ------
!    IS         - advar mode option (1/0/-1)  
!    ISERIES    - satellite series index in allowed list
!    ISUBTYPE   - satellite subtype index in allowed list
!    NLEV       - number of levels for RTTOV profile               
!    P1DIN      - array of TOVS measurement data             
!    PTSAT      - array of model temperature profile (K)
!    PHUSAT     - array of model humidity profile (Kg/Kg)
!    POZSAT     - array of model ozone profile (Kg/Kg)
!    PPSSAT     - model surface pressure (Pa)
!    PTSSAT     - model surface skin temperature (K)
!    PT2SAT     - model 2m temperature (K)
!    PHU2SAT    - model 2m specific humidity (Kg/Kg)
!    PLSSAT     - model land/sea mask (sea=0,land=1)
!    PU10SAT    - model 10m U
!    PV10SAT    - model 10m V

! OUTPUT.
! -------
!    PAVX       - interpolated atmospheric profile variables (KLENPF,KNAV)
!    PSAV       - surface air variables (KNSAV)
!    PSSV       - surface skin variables (KNSSV)
!    PCV        - cloud variables (KNCV)
!    PEMIS      - surface emissivities (KNCHPF)

! EXTERNALS.
! ----------
!    EXTRAP / NEXTRAP - extrapolates profile to 0.1 HPa

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)
! Rose Munro (Sept 97) Mods for RTOVS and land added
! Rose Munro (August 98) Modified for new interface

#include "param_1dvar.h"
#include "comidsat.h"

!  Dummy Variables

      LOGICAL, INTENT(IN)  :: LEXT
      INTEGER, INTENT(IN)  :: NLEV
      INTEGER, INTENT(IN)  :: ISERIES,ISUBTYPE
      REAL,    INTENT(IN)  :: P1DIN(N1DIN)
      REAL,    INTENT(IN)  :: PTSAT(NLEV),PHUSAT(NLEV),POZSAT(NLEV)
      REAL,    INTENT(IN)  :: PPSSAT,PTSSAT,PT2SAT,PHU2SAT
      REAL,    INTENT(IN)  :: PLSSAT
      REAL,    INTENT(IN)  :: PU10SAT,PV10SAT
      INTEGER, INTENT(IN)  :: NCHAN,KCHAN(NCHAN)

      REAL,    INTENT(OUT) :: PAVX(JPRTLEV,JPRTAV),PSAV(JPRTSAV)
      REAL,    INTENT(OUT) :: PSSV(JPRTSSV),PCV(JPRTCV)
      REAL,    INTENT(OUT) :: PEMIS(NCHAN)

!  Common Blocks

#include "comauxrt.h"

! Local Parameters from IFS common "yomancs.h"
! Cannot be directly referenced at present as the IFS does not
! use implicit none and it would mean declaring all other 
! constants in the common block.

      INTEGER, PARAMETER :: NMDI =  2147483647
      REAL   , PARAMETER :: RMDI = -NMDI

!  Local Variables

      REAL    :: PMLTV(4)
      REAL    :: PAV(JPRTLEV,JPRTAV)
      INTEGER :: SERIES, SUBTYPE, ICHAN

! Start of Routine
! ----------------

      SERIES  = KSERIES(ISERIES)
      SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

!  Construct vector from model input

      PAV   = 0.0
      PSAV  = 0.0
      PSSV  = 0.0
      PCV   = 0.0

      PAV(1:NLEV,1) = PTSAT(1:NLEV)                      ! temperature
      PAV(1:NLEV,2) = PHUSAT(1:NLEV)                     ! humidity
      PAV(1:NLEV,3) = POZSAT(1:NLEV)                     ! ozone
      PAV(1:NLEV,4) = 0.0                                ! cloud liquid water

      PSAV(1) = PT2SAT                                   ! surface variables
      PSAV(2) = PHU2SAT
      PSAV(3) = PPSSAT/100.0                             ! convert to hPa
      PSAV(4) = PU10SAT
      PSAV(5) = PV10SAT
            
      PSSV(1) = PTSSAT
      
      PCV(1)  = YPCLD                                    ! currently set in SUADVAR
      PCV(2)  = YNCLD 

      DO ICHAN = 1,NCHAN

        IF ((KCHAN(ICHAN) >= 1) .AND. (KCHAN(ICHAN) <= 20)) THEN  ! set infrared emissivity

          PEMIS(ICHAN) = IEMIS

        ELSE IF ((KCHAN(ICHAN) >= 25) .AND. (KCHAN(ICHAN) <=27)) THEN
        
          PEMIS(ICHAN) = IEMIS      ! SSU
        
        ELSE IF ((KCHAN(ICHAN) >= 21) .AND. (KCHAN(ICHAN) <=24)) THEN

          IF ((SERIES == 1) .AND. (SUBTYPE == 2)) THEN  ! set surface microwave emissivities
            IF ((PLSSAT <= 0.5) .AND. (PTSSAT > 271.45)) THEN
              PEMIS(ICHAN) = 0.6        ! Water (put Grody's routine here)
            ELSE
              PEMIS(ICHAN) = 0.9        ! Ice/Land
            ENDIF
          ELSE
            PEMIS(ICHAN) = YEMIS 
          ENDIF

        END IF

      END DO

!  Extrapolate temp profile from model top to 0.1HPa

      PAVX = PAV

      IF (            (LEXT) .AND.
     *   (P1DIN(60) > 0.9 * RMDI) .AND.
     *   (P1DIN(63) > 0.9 * RMDI) .AND.
     *   (P1DIN(66) > 0.9 * RMDI) .AND.
     *   (P1DIN(69) > 0.9 * RMDI))  THEN
        PMLTV(1) = P1DIN(60)
        PMLTV(2) = P1DIN(63)
        PMLTV(3) = P1DIN(66)
        PMLTV(4) = P1DIN(69)
        CALL NEXTRAP(PAV(1:JPRTLEV,1),PAVX(1:JPRTLEV,1),PMLTV)
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE GENPRF
