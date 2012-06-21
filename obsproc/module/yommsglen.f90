MODULE YOMMSGLEN

#include "tsmbkind.h"

USE PARMSGLEN


IMPLICIT NONE


INTEGER_M :: i_msg_buffer(jp_max_int_msglen)
REAL_B :: r_msg_buffer(jp_max_real_msglen)
equivalence (i_msg_buffer,r_msg_buffer)

END MODULE YOMMSGLEN
