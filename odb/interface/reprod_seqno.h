SUBROUTINE reprod_seqno(dbname, ktslot, ktlast, kseqno_offset)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: dbname
INTEGER(KIND=JPIM), intent(in) :: ktslot, ktlast
INTEGER(KIND=JPIM), intent(inout) :: kseqno_offset
END SUBROUTINE reprod_seqno
