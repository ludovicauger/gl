      SUBROUTINE RTTOVBK(GAV,GSAV,GSSV,GCV,PAV,PSAV,PSSV,PCV,
     *   KNPF,KNLEV,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,PANGS,
     *   PANGSA,PGRODY,KSURF,KNCHPF,KCHAN,KPROF,GEMIS,PEMIS,
     *   PRAD,PTB,KSAT,KINRAD,ISERIES,ISATID,ISUBTYPE,IFAIL)

! ROUTINE.
! --------
!   RTTOVBK

! PURPOSE.
! --------
!   K of routine to compute forward model bias correction and
!   then to call RTTOVK.

! INTERFACE.
! ----------
!     CALL RTTOVBK(GAV,GSAV,GSSV,GCV,PAV,PSAV,PSSV,PCV,
!    *   KNPF,KNLEV,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,PANGA,PANGS,
!    *   PANGSA,PGRODY,KSURF,KNCHPF,KCHAN,KPROF,PEMIS,PEMIS5,
!    *   PRAD,PTB,KSAT,KINRAD,ISERIES,ISATID,ISUBTYPE,IFAIL)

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

!   GEMIS    - Gradient of surface emissivities (KNCHPF)
!   PEMIS    - Surface emissivities (KNCHPF)
!   KINRAD   - Gradient Switch: 1=Radiances, 2=Brightness Temps

! OUTPUT.
! -------

!   GAV      - Gradient of atmospheric profile variables (KNLEV,KNAV,KNCHPF)
!   GSAV     - Gradient of surface air variables (KNSAV,KNCHPF)
!   GSSV     - Gradient of surface skin variables (KNSSV,KNCHPF)
!   GCV      - Gradient of cloud variables (KNCV,KNCHPF)

!   PRAD    - Array of radiances (mW/cm-1/ster/sq.m) (KNCHPF)
!   PTB     - Array of brightness temperatures (deg K) (KNCHPF)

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

      INTEGER, INTENT(IN)    :: KNLEV, KNAV, KNSAV, KNSSV, KNCV
      INTEGER, INTENT(IN)    :: KNPF, KNCHPF, KINRAD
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

      REAL,    INTENT(OUT)   :: GAV(KNLEV,KNAV,KNPF)
      REAL,    INTENT(OUT)   :: GSAV(KNSAV,KNPF)
      REAL,    INTENT(OUT)   :: GCV(KNCV,KNPF), GSSV(KNSSV,KNPF)

      REAL,    INTENT(INOUT) :: GEMIS(KNCHPF), PEMIS(KNCHPF)
      REAL,    INTENT(OUT)   :: PRAD(KNCHPF), PTB(KNCHPF)

      INTEGER, INTENT(OUT)   :: IFAIL(KNPF,JPNSAT)


!  Common Blocks

#include "combcor.h"

!  Local Variables

      REAL, ALLOCATABLE :: PREDAV(:,:,:,:)
      REAL, ALLOCATABLE :: PREDSSV(:,:,:)

      REAL :: BCORKAV(KNLEV,KNAV,KNCHPF)
      REAL :: BCORKSSV(KNSSV,KNCHPF)

      INTEGER :: I, J, K, JPF, JCH

! Start of Routine.
! -----------------

!  Call K of forward model.

      CALL RTTOVK(KNPF,KNLEV,KNAV,KNSAV,KNSSV,KNCV,PPRES,PANGL,
     *     PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,KNCHPF,KCHAN,KPROF,
     *     GAV,GSAV,GSSV,GCV,GEMIS,PAV,PSAV,PSSV,PCV,PEMIS,
     *     PRAD,PTB,KINRAD,IFAIL)

      IF ((NX(ISERIES,ISATID,ISUBTYPE) < 0) .AND. 
     *    (KINRAD == 2)) THEN                ! Calculate K of bias correction.
                                             ! Only for brightness temps.
        ALLOCATE(PREDAV(-NX(ISERIES,ISATID,ISUBTYPE),KNLEV,KNAV,KNPF))
        ALLOCATE(PREDSSV(-NX(ISERIES,ISATID,ISUBTYPE),KNSSV,KNPF))

        CALL GETPREDK(-NX(ISERIES,ISATID,ISUBTYPE),
     *                 KNPF,PSAV,PREDAV,PREDSSV)

        DO K=1, KNCHPF             ! Big loop over all radiances

          JPF = KPROF(K)           ! Profile index for predictors
          JCH = KCHAN(K)           ! Channel index for coefficients

          DO J=1, KNAV             ! Loop over air variables

            DO I=1, KNLEV          ! Loop over profile variables

              BCORKAV(I,J,K) = SUM(
     *                BCCOEF(JCH,1:-NX(ISERIES,ISATID,ISUBTYPE),
     *                ISERIES,ISATID,ISUBTYPE) * 
     *                PREDAV(1:-NX(ISERIES,ISATID,ISUBTYPE),I,J,JPF))

              GAV(I,J,K) = GAV(I,J,K) + BCORKAV(I,J,K) !  Add bias correction

            END DO

          END DO

          DO J=1, KNSSV             ! Loop over air variables

            BCORKSSV(J,K) = SUM(
     *              BCCOEF(JCH,1:-NX(ISERIES,ISATID,ISUBTYPE),
     *              ISERIES,ISATID,ISUBTYPE) * 
     *              PREDSSV(1:-NX(ISERIES,ISATID,ISUBTYPE),J,JPF))

            GSSV(J,K) = GSSV(J,K) + BCORKSSV(J,K)     !  Add bias correction

          END DO

        ENDDO

        DEALLOCATE(PREDAV)
        DEALLOCATE(PREDSSV)
      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE RTTOVBK
