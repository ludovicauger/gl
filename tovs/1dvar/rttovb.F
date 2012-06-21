      SUBROUTINE RTTOVB(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                  KCHAN,KPROF,KNCHPF,PRAD,PTB,BCOR,KSAT,
     *                  ISERIES,ISATID,ISUBTYPE)

! ROUTINE.
! --------
!   RTTOVB

! PURPOSE.
! --------
!   Front end routine to compute forward model bias correction and
!   then to call RTTOV.

! INTERFACE.
! ----------
!     CALL RTTOVB(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
!    *            KCHAN,KPROF,KNCHPF,PRAD,PTB,BCOR,KSAT,
!    *            ISERIES,ISATID,ISUBTYPE)

! INPUT.
! ------
!   PROF     - Profile Vectors (KLENPF,KNPF)
!   KNPF     - Number of profile vectors
!   KLENPF   - Length of each profile vector
!   PANGL    - Satellite nadir angles (KNPF)
!   PANGS    - Solar zenith angles (KNPF)
!   KSURF    - Surface type indices (KNPF)
!   KCHAN    - Array of channel indices (KNCHPF)
!   KPROF    - Array of profile indices (KNCHPF)
!   KNCHPF   - Number of radiances (CHANS*PROFS USED)
!   KSAT     - Satellite index
!   ISERIES  - Satellite series index in requested list
!   ISATID   - Satellite id index in requested list
!   ISUBTYPE - Satellite subtype index in requested list

! OUTPUT.
! -------
!   PRAD   - Array of radiances (KNCHPF)
!   PTB    - Array of brightness temps (KNCHPF)
!   BCOR   - bias corrections (KNCHPF)                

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
      REAL,    INTENT(IN)  :: PANGL(KNPF), PANGS(KNPF)
      INTEGER, INTENT(IN)  :: KSURF(KNPF)
      INTEGER, INTENT(IN)  :: KCHAN(KNCHPF), KPROF(KNCHPF)
      REAL,    INTENT(OUT) :: PRAD(KNCHPF), PTB(KNCHPF)
      REAL,    INTENT(OUT) :: BCOR(KNCHPF)

!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PRED(:,:)

      INTEGER :: J, JCH, JPF
      REAL    :: BCHECK

! Start of Routine
! ----------------

!  Call Forward Model

      CALL RTTOV(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *           KCHAN,KPROF,KNCHPF,PRAD,PTB,KSAT)


      IF (NX(ISERIES,ISATID,ISUBTYPE) < 0) THEN    !  Calculate Bias Correction

        ALLOCATE(PRED(-NX(ISERIES,ISATID,ISUBTYPE),KNPF))

        CALL GETPRED(-NX(ISERIES,ISATID,ISUBTYPE),
     *                KNPF,KLENPF,PROF,PRED)       ! Get Model Predictors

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
