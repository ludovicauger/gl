INTERFACE
SUBROUTINE reprod_seqno(dbname, ktslot, ktlast, krows, kseqno_offset)
USE PARKIND1  ,ONLY : JPIM
implicit none
character(len=*), intent(in) :: dbname
INTEGER(KIND=JPIM), intent(in) :: ktslot, ktlast, krows
INTEGER(KIND=JPIM), intent(inout) :: kseqno_offset
END SUBROUTINE reprod_seqno
END INTERFACE
