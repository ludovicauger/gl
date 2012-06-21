      SUBROUTINE RTTOVBK(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                   KCHAN,KPROF,KNCHPF,KINRAD,KSAT,
     *                   ISERIES,ISATID,ISUBTYPE)

! ROUTINE.
! --------
!   RTTOVBK

! PURPOSE.
! --------
!   K of routine to compute forward model bias correction and
!   then to call RTTOVK.

! INTERFACE.
! ----------
!     CALL RTTOVBK(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
!    *             KCHAN,KPROF,KNCHPF,KINRAD,KSAT,
!    *             ISERIES,ISATID,ISUBTYPE)

! INPUT.
! ------
!   PROF5    - Profile Vectors (KLENPF,KNPF)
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

!   KINRAD   - Switch: 1=Radiances, 2=Brightness Temps

! OUTPUT.
! -------
!   PROF   - K of PROF5 (KLENPF,KNCHPF)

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
      REAL,    INTENT(IN)  :: PROF5(KLENPF,KNPF)
      REAL,    INTENT(IN)  :: PANGL(KNPF), PANGS(KNPF)
      INTEGER, INTENT(IN)  :: KSURF(KNPF)
      INTEGER, INTENT(IN)  :: KCHAN(KNCHPF), KPROF(KNCHPF)
      INTEGER, INTENT(IN)  :: KINRAD
      REAL,    INTENT(OUT) :: PROF(KLENPF,KNCHPF)

!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PRED(:,:,:)

      REAL :: BCORK(KLENPF,KNCHPF)

      INTEGER :: I, J, JPF, JCH

! Start of Routine.
! -----------------

!  Call K of forward model.

      CALL RTTOVK(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *            KCHAN,KPROF,KNCHPF,
     *            KINRAD,KSAT)

      IF ((NX(ISERIES,ISATID,ISUBTYPE) < 0) .AND. 
     *    (KINRAD == 2)) THEN                ! Calculate K of bias correction.
                                             ! Only for brightness temps.
        ALLOCATE(PRED(-NX(ISERIES,ISATID,ISUBTYPE),KLENPF,KNPF))

        CALL GETPREDK(-NX(ISERIES,ISATID,ISUBTYPE),
     *                 KNPF,KLENPF,PROF5,PRED)

        DO J=1, KNCHPF             ! Big loop over all radiances

          JPF = KPROF(J)           ! Profile index for predictors
          JCH = KCHAN(J)           ! Channel index for coefficients

          DO I=1, KLENPF           ! Loop over profile variables

            BCORK(I,J) = SUM(BCCOEF(JCH,1:-NX(ISERIES,ISATID,ISUBTYPE),
     *      ISERIES,ISATID,ISUBTYPE) * 
     *      PRED(1:-NX(ISERIES,ISATID,ISUBTYPE),I,JPF))

            PROF(I,J) = PROF(I,J) + BCORK(I,J)     !  Add bias correction

          ENDDO

        ENDDO

        DEALLOCATE(PRED)
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE RTTOVBK
