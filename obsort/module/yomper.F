      MODULE yomper

      USE parconst

      implicit none

c..   Belongs to OBSORT
c     (Sami Saarinen 22/9/1997)

      INTEGER, allocatable :: PER_PROC(:,:)          ! 2 x NPROC

      INTEGER, allocatable :: PER_TSLOT(:,:)         ! 2 x NUM_TIME_TSLOTS
      INTEGER, allocatable :: PER_TSLOT_OBSTYPE(:,:) ! max_obstype x NUM_TIME_TSLOTS
      INTEGER, allocatable :: PER_TSLOT_OBSTYPE_LOCAL(:,:) ! max_obstype x NUM_TIME_TSLOTS

      INTEGER, allocatable :: TIME_SLOT_DATALEN(:,:) ! VNPROC x NUM_TIME_TSLOTS
      INTEGER, allocatable :: TIME_SLOT_NOBS(:,:)    ! VNPROC x NUM_TIME_TSLOTS

      INTEGER TIME_SLOT_YYYYMMDD(MAXTIME_SLOTS)
      INTEGER TIME_SLOT_HHMMSS(MAXTIME_SLOTS)
      INTEGER TIME_SLOT_WEIGHT(MAXTIME_SLOTS)
      INTEGER TIME_SLOT_PART_CORNERS(4,MAXTIME_SLOTS)
      
      END MODULE yomper
