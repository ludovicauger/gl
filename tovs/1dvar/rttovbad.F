      SUBROUTINE RTTOVBAD(PAV,PSAV,PSSV,PCV,PAV5,PSAV5,PSSV5,PCV5,
     *   KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,PANGS,
     *   PANGSA,PGRODY,KSURF,KNCHPF,KCHAN,KPROF,PEMIS,PEMIS5,
     *   PRAD,PTB,KSAT,KINRAD,ISERIES,ISATID,ISUBTYPE,IFAIL)

! ROUTINE.
! --------
!   RTTOVBAD

! PURPOSE.
! --------
!    AD of routine to compute forward model bias correction and
!    then to call RTTOVAD.

! INTERFACE.
! ----------
!     CALL RTTOVBAD(PAV,PSAV,PSSV,PCV,PAV5,PSAV5,PSSV5,PCV5,
!    *   KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,PANGS,
!    *   PANGSA,PGRODY,KSURF,KNCHPF,KCHAN,KPROF,PEMIS,PEMIS5,
!    *   PRAD,PTB,KSAT,KINRAD,ISERIES,ISATID,ISUBTYPE,IFAIL)

! INPUT.
! ------

!   PAV5     - Atmospheric profile variables (KLENPF,KNAV,KNPF)
!   PSAV5    - Surface air variables (KNSAV,KNPF)
!   PSSV5    - Surface skin variables (KNSSV,KNPF)
!   PCV5     - Cloud variables (KNCV,KNPF)

!   PANGL    - Satellite nadir angles (KNPF)
!   PANGS    - Solar zenith angles (KNPF)
!   PANGA    - Satellite local azimuth angle (deg) (in 1B dataset) (KNPF)
!   PANGSA   - Relative satellite solar azimuth angle (KNPF)
!   PPRES    - Pressure levels (hPa) of atmospheric profile vectors (KLENPF)
!   PGRODY   - Grody type microwave emissivity coeffs (6,KNPF)
!   PRAD     - Array of radiances (KNCHPF)
!   PTB      - Array of brightness temps (KNCHPF)

!   KNAV     - Number of atmospheric profile variables 
!   KNSAV    - Number of surface air variables 
!   KNSSV    - Number of surface skin variables
!   KNCV     - Number of cloud variables 
!   KNPF     - Number of profile vectors
!   KLENPF   - Length of each profile vector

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

!   PEMIS    - Adjoint of surface emissivities (KNCHPF)
!   PEMIS5   - Surface emissivities (KNCHPF)
!   KINRAD   - Switch: 1=Radiances, 2=Brightness Temps

! OUTPUT.
! -------

!   PAV      - Adjoint of atmospheric profile variables (KLENPF,KNAV,KNPF)
!   PSAV     - Adjoint of surface air variables (KNSAV,KNPF)
!   PSSV     - Adjoint of surface skin variables (KNSSV,KNPF)
!   PCV      - Adjoint of cloud variables (KNCV,KNPF)

!   IFAIL    - Return flag (KNPF,KNSAT)
 
! REFERENCE.
! ----------
!   TBA

! AUTHOR.
! -------
!   Brett Harris (Sept 97)
!   Rose Munro (Dec 97) Modified to accomodate multiple 
!                       satellite series, id's and subtypes

#include "param_1dvar.h"
#include "cparam.h"

!  Dummy Variables

      INTEGER, INTENT(IN)    :: KNPF, KLENPF, KNCHPF
      INTEGER, INTENT(IN)    :: KNAV, KNSAV, KNSSV, KNCV
      INTEGER, INTENT(IN)    :: KSAT, ISERIES, ISATID, ISUBTYPE

      REAL,    INTENT(IN)    :: PAV5(KLENPF,KNAV,KNPF)
      REAL,    INTENT(IN)    :: PSAV5(KNSAV,KNPF)
      REAL,    INTENT(IN)    :: PCV5(KNCV,KNPF), PSSV5(KNSSV,KNPF)
      REAL,    INTENT(IN)    :: PPRES(KLENPF)
      REAL,    INTENT(IN)    :: PANGL(KNPF), PANGS(KNPF)
      REAL,    INTENT(IN)    :: PANGA(KNPF), PANGSA(KNPF)
      REAL,    INTENT(IN)    :: PGRODY(6,KNPF)
      REAL,    INTENT(IN)    :: PRAD(KNCHPF), PTB(KNCHPF)

      INTEGER, INTENT(IN)    :: KSURF(KNPF)
      INTEGER, INTENT(IN)    :: KCHAN(KNCHPF), KPROF(KNCHPF)
      INTEGER, INTENT(INOUT) :: KINRAD

      REAL,    INTENT(INOUT) :: PEMIS(KNCHPF)
      REAL,    INTENT(INOUT) :: PEMIS5(KNCHPF)

      REAL,    INTENT(OUT)   :: PAV(KLENPF,KNAV,KNPF)
      REAL,    INTENT(OUT)   :: PSAV(KNSAV,KNPF)
      REAL,    INTENT(OUT)   :: PCV(KNCV,KNPF), PSSV(KNSSV,KNPF)

      INTEGER, INTENT(OUT)   :: IFAIL(KNPF,JPNSAT)

!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PRED(:,:)

      REAL    :: BCOR(KNCHPF)
      INTEGER :: J, JCH, JPF

! Start of Routine.
! -----------------

!  Call AD Forward Model

      CALL RTTOVAD(KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,
     *     PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     *     PAV,PSAV,PSSV,PCV,PEMIS,PAV5,PSAV5,PSSV5,PCV5,PEMIS5,
     *     PRAD,PTB,KINRAD,IFAIL)

      IF ((NX(ISERIES,ISATID,ISUBTYPE) < 0) .AND. 
     *    (KINRAD == 2)) THEN               ! Calculate AD bias correction
                                            ! Only for brightness temps
        ALLOCATE(PRED(-NX(ISERIES,ISATID,ISUBTYPE),KNPF))

        PRED = 0.0

        DO J=1, KNCHPF

          JPF = KPROF(J)           ! Profile index for predictors
          JCH = KCHAN(J)           ! Channel index for coefficients

          BCOR(J) = PTB(J)         ! AD bias correction

          PRED(1:-NX(ISERIES,ISATID,ISUBTYPE),JPF) = 
     *    PRED(1:-NX(ISERIES,ISATID,ISUBTYPE),JPF)
     *     + BCCOEF(JCH,1:-NX(ISERIES,ISATID,ISUBTYPE),
     *       ISERIES,ISATID,ISUBTYPE) * BCOR(J)

        ENDDO

        CALL GETPREDAD(-NX(ISERIES,ISATID,ISUBTYPE),KNPF,KLENPF,
     *  PAV,PSSV,PSSV5,PRED)            ! add bias corr

        DEALLOCATE(PRED)
      ENDIF


! End of Routine.
! ---------------

      RETURN
      END SUBROUTINE RTTOVBAD
