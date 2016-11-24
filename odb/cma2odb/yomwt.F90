MODULE yomwt

USE PARKIND1  ,ONLY : JPIM     ,JPRD

USE parconst


IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

character(len=80) CWTLABEL   ! Name of the weighting applied (just a name)
INTEGER(KIND=JPIM) :: NWTMETHOD            ! Weighting method ( >= 0 )
INTEGER(KIND=JPIM) :: NWTPARAM             ! # of parameters per weight
INTEGER(KIND=JPIM) :: NWT                  ! # of weights
REAL(KIND=JPRD) ::    WTSCALING            ! Scaling factor applied to WTLIST real part
REAL(KIND=JPRD) ::    WTLIST(MAXWT)        ! List of parameters
INTEGER(KIND=JPIM) :: NWTELEMS             ! Not in NAMELIST: NWT x NWTPARAM
INTEGER(KIND=JPIM) :: NWT1                 ! Method specific lengths
INTEGER(KIND=JPIM) :: NWT2                 ! Note that it must be NWT1 + NWT2 = NWTPARAM
logical LWTMETH(0:MAXWTMETH) ! Lookup truthtable of applicable w.t. methods
logical LWTINDEP             ! Triggers independent sort per obstype if .TRUE.
logical LWTREMAP             ! Remaps observations with modulo-NPROC basis
! after the actual sorting was already performed
! after the actual sorting was already performed

INTEGER(KIND=JPIM), allocatable :: wt1(:,:) ! size NWT1 x NWT
REAL(KIND=JPRD),    allocatable :: wt2(:,:) ! size NWT2 x NWT

END MODULE yomwt
