MODULE YOMMSGLEN

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARMSGLEN


IMPLICIT NONE


INTEGER(KIND=JPIM) :: i_msg_buffer(jp_max_int_msglen)
REAL(KIND=JPRB) :: r_msg_buffer(jp_max_real_msglen)
equivalence (i_msg_buffer,r_msg_buffer)

END MODULE YOMMSGLEN
