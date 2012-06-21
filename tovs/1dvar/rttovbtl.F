      SUBROUTINE RTTOVBTL(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                    KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT,
     *                    ISERIES,ISATID,ISUBTYPE)

! ROUTINE.
! --------
!   RTTOVBTL

! PURPOSE.
! --------
!    TL of routine to compute forward model bias correction and
!    then to call RTTOVTL.

! INTERFACE.
! ----------
!     CALL RTTOVBTL(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
!    *              KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT,
!    *              ISERIES,ISATID,ISUBTYPE)

! INPUT.
! ------
!   PROF   - TL of PROF5
!   PROF5  - Profile Vectors (KLENPF,KNPF)
!   KNPF   - Number of profile vectors
!   KLENPF - Length of each profile vector
!   PANGL  - Satellite nadir angles (KNPF)
!   PANGS  - Solar zenith angles (KNPF)
!   KSURF  - Surface type indices (KNPF)
!   KCHAN  - Array of channel indices (KNCHPF)
!   KPROF  - Array of profile indices (KNCHPF)
!   KNCHPF - Number of radiances (CHANS*PROFS USED)
!   KSAT   - Satellite index
!   ISERIES  - Satellite series index in requested list
!   ISATID   - Satellite id index in requested list
!   ISUBTYPE - Satellite subtype index in requested list

! OUTPUT.
! -------
!   PRAD   - Array of TL radiances (KNCHPF)
!   PTB    - Array of TL brightness temps (KNCHPF)
!   BCOR   - Array of TL bias corrections (KNCHPF)

! REFERENCE.
! ----------
!   TBA

! AUTHOR.
! -------
!   Brett Harris (Sept 97)
!   Rose Munro (Dec 97) Modified to accomodate multiple 
!                       satellite series, id's and subtypes

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: KNPF, KLENPF, KNCHPF
      INTEGER, INTENT(IN)  :: KSAT, ISERIES, ISATID, ISUBTYPE
      REAL,    INTENT(IN)  :: PROF(KLENPF,KNPF)
      REAL,    INTENT(IN)  :: PROF5(KLENPF,KNPF)
      REAL,    INTENT(IN)  :: PANGL(KNPF), PANGS(KNPF)
      INTEGER, INTENT(IN)  :: KSURF(KNPF)
      INTEGER, INTENT(IN)  :: KCHAN(KNCHPF), KPROF(KNCHPF)
      REAL,    INTENT(OUT) :: PRAD(KNCHPF), PTB(KNCHPF)

!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PRED(:,:)

      REAL :: BCOR(KNCHPF)
      INTEGER :: J, JCH, JPF

! Start of Routine
! ----------------

!  Call Forward Model

      CALL RTTOVTL(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *             KCHAN,KPROF,KNCHPF,
     *             PRAD,PTB,KSAT)

      IF (NX(ISERIES,ISATID,ISUBTYPE) < 0) THEN       ! Calculate Bias Correction

        ALLOCATE(PRED(-NX(ISERIES,ISATID,ISUBTYPE),KNPF))

        CALL GETPREDTL(-NX(ISERIES,ISATID,ISUBTYPE),
     *                  KNPF,KLENPF,PROF,PROF5,PRED)  ! Get Model Predictors

        DO J=1, KNCHPF             ! Big loop over all radiances

          JPF = KPROF(J)           ! Profile index for predictors
          JCH = KCHAN(J)           ! Channel index for coefficients

          BCOR(J) = SUM(BCCOEF(JCH,1:-NX(ISERIES,ISATID,ISUBTYPE),
     *              ISERIES,ISATID,ISUBTYPE) *
     *              PRED(1:-NX(ISERIES,ISATID,ISUBTYPE),JPF))

          PTB(J) = PTB(J) + BCOR(J)                  !  Add bias correction

        ENDDO

        DEALLOCATE(PRED)
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE RTTOVBTL
