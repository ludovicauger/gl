 MODULE init_module
USE PARKIND1  ,ONLY : JPIM     ,JPRB

  implicit none

    INTEGER(KIND=JPIM)                 :: pool_number
    INTEGER(KIND=JPIM)                 :: seqno_offset
    INTEGER(KIND=JPIM)                 :: number_of_pools
    INTEGER(KIND=JPIM)                 :: number_of_updates
    INTEGER(KIND=JPIM), ALLOCATABLE    :: number_subset_per_pool(:)

    LOGICAL                            :: read_subsets
    LOGICAL                            :: read_channels 

    CHARACTER(LEN=256)                 :: input_file


END MODULE init_module
