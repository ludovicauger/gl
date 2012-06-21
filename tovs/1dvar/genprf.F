      SUBROUTINE GENPRF(LEXT,ISERIES,ISUBTYPE,P1DIN,NLEV,PTSAT,
     *                  PHUSAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,
     *                  PLSSAT,PROFX)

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
!    *            PHUSAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,
!    *            PLSSAT,PROFX)

! INPUT.
! ------
!    IS         - advar mode option (1/0/-1)  
!    ISERIES    - satellite series index in allowed list
!    ISUBTYPE   - satellite subtype index in allowed list
!    NLEV       - number of levels for RTTOV profile               
!    P1DIN      - array of TOVS measurement data             
!    PTSAT      - array of model temperature profile (K)
!    PHUSAT     - array of model humidity profile (Kg/Kg)
!    PPSSAT     - model surface pressure (Pa)
!    PTSSAT     - model surface skin temperature (K)
!    PT2SAT     - model 2m temperature (K)
!    PHU2SAT    - model 2m specific humidity (Kg/Kg)
!    PLSSAT     - model land/sea mask (sea=0,land=1)

! OUTPUT.
! -------
!    PROFX   - profile for input to RTTOV


! EXTERNALS.
! ----------
!    EXTRAP / NEXTRAP - extrapolates profile to 0.1 HPa

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by Brett Harris (Jun 97)
! Rose Munro (Sept 97) Mods for RTOVS and land added

#include "param_1dvar.h"
#include "comidsat.h"

!  Dummy Variables

      LOGICAL, INTENT(IN)  :: LEXT
      INTEGER, INTENT(IN)  :: NLEV
      INTEGER, INTENT(IN)  :: ISERIES,ISUBTYPE
      REAL,    INTENT(IN)  :: P1DIN(N1DIN)
      REAL,    INTENT(IN)  :: PTSAT(NLEV), PHUSAT(NLEV)
      REAL,    INTENT(IN)  :: PPSSAT, PTSSAT, PT2SAT, PHU2SAT
      REAL,    INTENT(IN)  :: PLSSAT
      REAL,    INTENT(OUT) :: PROFX(JPTLNPF)

!  Common Blocks

#include "comauxrt.h"

! Local Parameters from IFS common "yomancs.h"
! Cannot be directly referenced at present as the IFS does not
! use implicit none and it would mean declaring all other 
! constants in the common block.

      INTEGER, PARAMETER :: NMDI =  2147483647
      REAL   , PARAMETER :: RMDI = -NMDI

!  Local Variables

      REAL    :: PROF(JPTLNPF), PMLTV(4)
      INTEGER :: NOFS, SERIES, SUBTYPE

! Start of Routine
! ----------------

      SERIES  = KSERIES(ISERIES)
      SUBTYPE = KSUBTYPE(ISERIES,ISUBTYPE)

      NOFS = NLEV+JPHUMLV

!  Construct vector from model input

      PROF = 0.0

      PROF(1:NLEV)          = PTSAT(1:NLEV)              ! temperature
      PROF(NLEV+1:NLEV+JPHUMLV) = 
     *           LOG(PHUSAT(NLEV-JPHUMLV+1:NLEV)*1000.0) ! ln hum (g/kg)

      PROF(NOFS+1) = PT2SAT                              ! surface variables
      PROF(NOFS+2) = LOG(PHU2SAT*1000.0)
      PROF(NOFS+3) = PTSSAT
      PROF(NOFS+4) = PPSSAT/100.0   ! convert to hPa
      PROF(NOFS+5) = YOZONE
      PROF(NOFS+6) = YPCLD 
      PROF(NOFS+7) = YNCLD 
      IF ((SERIES == 1) .AND. (SUBTYPE == 2)) THEN  ! Set up surface microwave emissivities
        IF ((INT(PLSSAT) == 0) .AND. (PTSSAT > 271.45)) THEN
          PROF(NOFS+8) = 0.6        ! Water (put Grody's routine here)
        ELSE
          PROF(NOFS+8) = 0.9        ! Ice/Land
        ENDIF
      ELSE
        PROF(NOFS+8) = YEMIS 
      ENDIF

!  Extrapolate temp profile from model top to 0.1HPa

      PROFX = PROF

      IF (            (LEXT) .AND.
     *   (P1DIN(60) > 0.9 * RMDI) .AND.
     *   (P1DIN(63) > 0.9 * RMDI) .AND.
     *   (P1DIN(66) > 0.9 * RMDI) .AND.
     *   (P1DIN(69) > 0.9 * RMDI))  THEN
        PMLTV(1) = P1DIN(60)
        PMLTV(2) = P1DIN(63)
        PMLTV(3) = P1DIN(66)
        PMLTV(4) = P1DIN(69)
        CALL NEXTRAP(PROF,PROFX,PMLTV)
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE GENPRF
