INTERFACE
SUBROUTINE getdb(cdretr, kversion, kret, &
                 kinfo, kinfolen, pinfo, kpinfolen, &
                 kset, ktslot, kpoolno, kobstype, kcodetype, ksensor, &
                 kset_v, ktslot_v, kpoolno_v, kobstype_v, kcodetype_v, ksensor_v, &
                 ksonde_type, kang_min, kang_max)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER(KIND=JPIM)      ,    intent(in) :: kversion
INTEGER(KIND=JPIM)      , intent(inout) :: kret
INTEGER(KIND=JPIM)         , intent(in) :: kinfolen, kpinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
REAL(KIND=JPRB)         , intent(inout) :: pinfo(kpinfolen)
INTEGER(KIND=JPIM)         , intent(in) :: kset, ktslot, kpoolno, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in),OPTIONAL :: kset_v(:), ktslot_v(:), kpoolno_v(:), kobstype_v(:), kcodetype_v(:), ksensor_v(:)
INTEGER(KIND=JPIM), intent(in),OPTIONAL :: ksonde_type
REAL(KIND=JPRB), intent(in),OPTIONAL :: kang_min, kang_max
END SUBROUTINE getdb
END INTERFACE
