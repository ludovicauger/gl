      MODULE yomwt

      USE parconst

      implicit none

c..   Belongs to OBSORT
c     (Sami Saarinen 22/9/1997)

      character(len=80) CWTLABEL   ! Name of the weighting applied (just a name)
      integer NWTMETHOD            ! Weighting method ( >= 0 )
      integer NWTPARAM             ! # of parameters per weight
      integer NWT                  ! # of weights
      real    WTSCALING            ! Scaling factor applied to WTLIST real part
      real    WTLIST(MAXWT)        ! List of parameters
      integer NWTELEMS             ! Not in NAMELIST: NWT x NWTPARAM
      integer NWT1                 ! Method specific lengths
      integer NWT2                 ! Note that it must be NWT1 + NWT2 = NWTPARAM
      logical LWTMETH(0:MAXWTMETH) ! Lookup truthtable of applicable w.t. methods
      logical LWTINDEP             ! Triggers independent sort per obstype if .TRUE.
      logical LWTREMAP             ! Remaps observations with modulo-NPROC basis
                                   ! after the actual sorting was already performed

      integer, allocatable :: wt1(:,:) ! size NWT1 x NWT
      real,    allocatable :: wt2(:,:) ! size NWT2 x NWT

      END MODULE yomwt
