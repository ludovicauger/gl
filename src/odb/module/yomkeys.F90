MODULE yomkeys


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

INTEGER(KIND=JPIM) :: jp_key_maxkey
INTEGER(KIND=JPIM) :: jp_key_lat
INTEGER(KIND=JPIM) :: jp_key_ptr
INTEGER(KIND=JPIM) :: jp_key_lon
INTEGER(KIND=JPIM) :: jp_key_len
INTEGER(KIND=JPIM) :: jp_key_seqno
INTEGER(KIND=JPIM) :: jp_key_proc
INTEGER(KIND=JPIM) :: jp_key_wt
INTEGER(KIND=JPIM) :: jp_key_owner_proc
INTEGER(KIND=JPIM) :: jp_key_time
INTEGER(KIND=JPIM) :: jp_key_dest_proc
INTEGER(KIND=JPIM) :: jp_key_j
INTEGER(KIND=JPIM) :: jp_key_obstype
INTEGER(KIND=JPIM) :: jp_key_obs_subtype
INTEGER(KIND=JPIM) :: jp_key_statid_part1
INTEGER(KIND=JPIM) :: jp_key_statid_part2

END MODULE yomkeys
