      SUBROUTINE RTTOVB(PAV,PSAV,PSSV,PCV,KNPF,KNLEV,KNAV,KNSAV,
     *   KNSSV,KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,
     *   KNCHPF,KCHAN,KPROF,PEMIS,PRAD,PTB,RADOV,RADO,TAU,TAUSFC,
     *   BCOR,KSAT,ISERIES,ISATID,ISUBTYPE,IFAIL)

! ROUTINE.
! --------
!   RTTOVB

! PURPOSE.
! --------
!   Front end routine to compute forward model bias correction and
!   then to call RTTOV.

! INTERFACE.
! ----------
!     CALL RTTOVB(PAV,PSAV,PSSV,PCV,KNPF,KNLEV,KNAV,KNSAV,
!    *   KNSSV,KNCV,PPRES,PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,
!    *   KNCHPF,KCHAN,KPROF,PEMIS,PRAD,PTB,RADOV,RADO,TAU,TAUSFC,
!    *   BCOR,KSAT,ISERIES,ISATID,ISUBTYPE,IFAIL)

! INPUT.
! ------

!   PAV      - Atmospheric profile variables (KNLEV,KNAV,KNPF)
!   PSAV     - Surface air variables (KNSAV,KNPF)
!   PSSV     - Surface skin variables (KNSSV,KNPF)
!   PCV      - Cloud variables (KNCV,KNPF)
!   PANGL    - Satellite nadir angles (KNPF)
!   PANGS    - Solar zenith angles (KNPF)
!   PANGA    - Satellite local azimuth angle (deg) (in 1B dataset) (KNPF)
!   PANGSA   - Relative satellite solar azimuth angle (KNPF)
!   PPRES    - Pressure levels (hPa) of atmospheric profile vectors (KNLEV)
!   PGRODY   - Grody type microwave emissivity coeffs (6,KNPF)

!   KNAV     - Number of atmospheric profile variables 
!   KNSAV    - Number of surface air variables 
!   KNSSV    - Number of surface skin variables
!   KNCV     - Number of cloud variables 
!   KNPF     - Number of profile vectors
!   KNLEV    - Length of each profile vector

!   KSURF    - Surface type indices (KNPF)
!   KCHAN    - Array of channel indices (KNCHPF)
!   KPROF    - Array of profile indices (KNCHPF)
!   KNCHPF   - Number of radiances (CHANS*PROFS USED)
!   KSAT     - Satellite index
!   ISERIES  - Satellite series index in requested list
!   ISATID   - Satellite id index in requested list
!   ISUBTYPE - Satellite subtype index in requested list

! INPUT/OUTPUT
! ------------

!   PEMIS    - Surface emissivities (KNCHPF)

! OUTPUT.
! -------
!   PRAD   - Array of radiances (KNCHPF)
!   PTB    - Array of brightness temps (KNCHPF)
!   RADOV  - Overcast radiance at each level in mW/m2/sr/cm-1 (KNCHPF,KNLEV)
!   RADO   - Overcast radiance at given cloud top in mW/m2/sr/cm-1 (KNCHPF)
!   TAU    - Transmittance from each standard pressure level (KNCHPF,KNLEV)
!   TAUSFC - Transmittance from surface (KNCHPF)
!   BCOR   - Bias corrections (KNCHPF)                

!   IFAIL  - Return flag (KNPF,JPNSAT)

! REFERENCE.
! ----------
!   TBA

! AUTHOR.
! -------
!   Brett Harris (Sept 97)
!   Rose Munro (Dec 97) Modified to accomodate multiple 
!                       satellite series, id's and subtypes
!   Rose Munro (Aug 98) Modified for new interface

#include "param_1dvar.h"
#include "cparam.h"

!  Dummy Variables
      INTEGER  ::  KNCHPF1
      PARAMETER (KNCHPF1=JPPF*JPCHUS)

      INTEGER, INTENT(IN)    :: KNPF, KNLEV, KNCHPF
      INTEGER, INTENT(IN)    :: KNAV, KNSAV, KNSSV, KNCV
      INTEGER, INTENT(IN)    :: KSAT, ISERIES, ISATID, ISUBTYPE

      REAL,    INTENT(IN)    :: PAV(KNLEV,KNAV,KNPF)
      REAL,    INTENT(IN)    :: PSAV(KNSAV,KNPF)
      REAL,    INTENT(IN)    :: PCV(KNCV,KNPF), PSSV(KNSSV,KNPF)

      REAL,    INTENT(IN)    :: PPRES(KNLEV)
      REAL,    INTENT(IN)    :: PANGL(KNPF), PANGS(KNPF)
      REAL,    INTENT(IN)    :: PANGA(KNPF), PANGSA(KNPF)
      REAL,    INTENT(IN)    :: PGRODY(6,KNPF)

      INTEGER, INTENT(IN)    :: KSURF(KNPF)
      INTEGER, INTENT(IN)    :: KCHAN(KNCHPF), KPROF(KNCHPF)
      
      REAL,    INTENT(OUT)   :: RADOV(KNCHPF1,KNLEV),RADO(KNCHPF1)
      REAL,    INTENT(OUT)   :: TAU(KNCHPF1,KNLEV),TAUSFC(KNCHPF1)

      REAL,    INTENT(INOUT) :: PEMIS(KNCHPF)
      REAL,    INTENT(OUT)   :: PRAD(KNCHPF), PTB(KNCHPF)
      REAL,    INTENT(OUT)   :: BCOR(KNCHPF)

      INTEGER, INTENT(OUT)   :: IFAIL(KNPF,JPNSAT)

!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PRED(:,:)

      INTEGER :: J, JCH, JPF
      REAL    :: BCHECK

! Start of Routine
! ----------------

!  Call Forward Model

      CALL RTTOV(KNPF,KNLEV,KNAV,KNSAV,KNSSV,KNCV,PPRES,
     * PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,
     * KCHAN,KPROF,PAV,PSAV,PSSV,PCV,PEMIS,IFAIL,PRAD,PTB,
     * RADOV,RADO,TAU,TAUSFC)

      IF (NX(ISERIES,ISATID,ISUBTYPE) < 0) THEN    !  Calculate Bias Correction

        ALLOCATE(PRED(-NX(ISERIES,ISATID,ISUBTYPE),KNPF))

        CALL GETPRED(-NX(ISERIES,ISATID,ISUBTYPE),
     *                KNPF,PSSV,PRED)       ! Get Model Predictors

        DO J=1, KNCHPF             ! Big loop over all radiances

          JPF = KPROF(J)           ! Profile index for predictors
          JCH = KCHAN(J)           ! Channel index for coefficients

          BCOR(J) = SUM(BCCOEF(JCH,1:-NX(ISERIES,ISATID,ISUBTYPE),
     *              ISERIES,ISATID,ISUBTYPE) * 
     *              PRED(1:-NX(ISERIES,ISATID,ISUBTYPE),JPF)) +
     *              BCCOEF(JCH,-NX(ISERIES,ISATID,ISUBTYPE)+1,
     *              ISERIES,ISATID,ISUBTYPE)  

          PTB(J) = PTB(J) + BCOR(J)                  !  Add bias correction

        ENDDO

        DEALLOCATE(PRED)
      ENDIF

! End of Routine
! --------------


      RETURN
      END SUBROUTINE RTTOVB




