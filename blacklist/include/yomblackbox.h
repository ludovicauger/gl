c
c**   Cray PVP note: The following variables are set to COMMON
c                    instead of TASK COMMON, therefore if used
c                    from a macrotasked program, the COMMON-variables
c                    *MUST BE* initialized BEFORE branching off
c                    to the parallel processing.
c                    
c
      integer, pointer :: name_index(:)
      integer name_index_len

      COMMON /YOMBLACKBOX/ name_index_len, name_index
