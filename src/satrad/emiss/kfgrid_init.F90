!**** *KFGRID_INIT* - INITIALIZE KALMAN FILTER GRID OBJECT

!     Purpose.
!     --------
!       Initialize Kalman Filter Grid object

!**   Interface.
!     ----------
!        *CALL* *KFGRID_INIT (KF, NX, NY, N, M)

!        Explicit arguments :
!        --------------------
!          KF       - uninitialized Kalman Filter Grid object (INOUT)
!          NX, NY   - grid size (IN)
!          N        - dimension of KF hidden state vector
!          M        - dimension of KF observation vector

!        Implicit arguments :
!        --------------------
!          None

!     Method.
!     -------
!       REMARK: Resources allocated with KFGRID_INIT() can be
!         freed with accompanying subroutine KFGRID_DELETE()

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!        Original : 08-02-10
!
!     28 Jan 2014  Niels Bormann    Revised Kalman Filter atlas
!
!     ------------------------------------------------------------------




SUBROUTINE KFGRID_INIT (KF, NX, NY, N, M)

  USE PARKIND1, ONLY: JPIM, JPRB
  USE MOD_KFGRID
  USE YOMHOOK, ONLY: LHOOK, DR_HOOK

  IMPLICIT NONE

#include "abor1.intfb.h"

  TYPE (KFGRID_TYPE),  INTENT(INOUT) :: KF
  INTEGER (KIND=JPIM), INTENT(IN)    :: NX, NY
  INTEGER (KIND=JPIM), INTENT(IN)    :: N, M
  INTEGER (KIND=JPIM) :: I, RET
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('KFGRID_INIT',0,ZHOOK_HANDLE)

  KF% N  = N
  KF% M  = M
  KF% NX = NX
  KF% NY = NY

              ALLOCATE (KF%R (M, M),         STAT=RET);
  IF (RET==0) ALLOCATE (KF%Q (N, N),         STAT=RET);
  IF (RET==0) ALLOCATE (KF%Q0(N, N),         STAT=RET);
  IF (RET==0) ALLOCATE (KF%X (NX, NY, N),    STAT=RET);
  IF (RET==0) ALLOCATE (KF%P (NX, NY, N, N), STAT=RET);
  IF (RET==0) ALLOCATE (KF%NOBS (NX, NY),    STAT=RET);
  IF (RET==0) ALLOCATE (KF%QSIT (NX, NY),    STAT=RET);

  IF (RET/=0) CALL ABOR1('KFGRID_INIT: allocation error')

  NULLIFY(KF%DEPSUM)
  NULLIFY(KF%NSUM)

  !-----------------------------------------------------
  ! Initializing with sane values;
  ! Set Q, Q0, R, X to yor needs in your top level
  ! subroutine (after KFGRID_INIT() call!)
  ! ----------------------------------------------------

  !Observation error covariances

  KF% R        = 0.00_JPRB
  DO I=1,M
    KF% R(I,I) = 1.00_JPRB
  ENDDO

  !Initial model state

  KF% X        = 0.00_JPRB

  !System noise; smaller values mean more confidence in the model predictions.
  !  QO is used instead of Q for cold-starting KF atlas,
  !for the first observation only. Typically it would have much larger
  !values than Q to allow for fast initial adjustments of the KF to the observations

  KF% Q        = 0.00_JPRB
  KF% QSIT     = 0.00_JPRB
  DO I=1,N
    KF%Q(I,I)  = 1.00_JPRB
    KF%Q0(I,I) = 1.00_JPRB
  ENDDO

  ! other stuff...

  KF% P    =  0.00_JPRB
  KF% NOBS =  0_JPIM
  KF% MINX = -180.0_JPRB
  KF% MINY = -90.0_JPRB
  KF% MAXX =  180.0_JPRB
  KF% MAXY =  90.0_JPRB
  KF% DX = (KF%MAXX - KF%MINX) / KF%NX*1.0_JPRB
  KF% DY = (KF%MAXY - KF%MINY) / KF%NY*1.0_JPRB

  IF (LHOOK) CALL DR_HOOK('KFGRID_INIT',1,ZHOOK_HANDLE)

END SUBROUTINE KFGRID_INIT
