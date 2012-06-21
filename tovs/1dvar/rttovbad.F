      SUBROUTINE RTTOVBAD(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *                    KCHAN,KPROF,KNCHPF,PRAD,PTB,KINRAD,KSAT,
     *                    ISERIES,ISATID,ISUBTYPE)

! ROUTINE.
! --------
!   RTTOVBAD

! PURPOSE.
! --------
!    AD of routine to compute forward model bias correction and
!    then to call RTTOVAD.

! INTERFACE.
! ----------
!     CALL RTTOVBAD(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
!    *              KCHAN,KPROF,KNCHPF,
!    *              PRAD,PTB,KINRAD,KSAT,
!    *              ISERIES,ISATID,ISUBTYPE)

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
!   PRAD     - Array of AD radiances (KNCHPF)
!   PTB      - Array of AD brightness temps (KNCHPF)

! OUTPUT.
! -------
!   PROF   - AD of input profile PROF5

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
      REAL,    INTENT(IN)  :: PRAD(KNCHPF), PTB(KNCHPF)
      INTEGER, INTENT(IN)  :: KINRAD

      REAL,    INTENT(OUT) :: PROF(KLENPF,KNPF)

!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PRED(:,:)

      REAL    :: BCOR(KNCHPF)
      INTEGER :: J, JCH, JPF

! Start of Routine.
! -----------------

!  Call AD Forward Model

      CALL RTTOVAD(PROF,PROF5,KNPF,KLENPF,PANGL,PANGS,KSURF,
     *             KCHAN,KPROF,KNCHPF,
     *             PRAD,PTB,KINRAD,KSAT)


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
     *  PROF,PROF5,PRED)            ! add bias corr

        DEALLOCATE(PRED)
      ENDIF


! End of Routine.
! ---------------

      RETURN
      END SUBROUTINE RTTOVBAD
