 MODULE init_module
USE PARKIND1  ,ONLY : JPIM     ,JPRB

  implicit none

    INTEGER(KIND=JPIM)                 :: pool_number
    INTEGER(KIND=JPIM)                 :: number_of_pools
    INTEGER(KIND=JPIM)                 :: number_of_updates

    LOGICAL                            :: feedback
    LOGICAL                            :: read_channels 

    CHARACTER(LEN=256)                 :: input_file


END MODULE init_module
