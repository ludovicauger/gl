      MODULE YOMMSGLEN

      USE PARMSGLEN

      IMPLICIT NONE

      integer i_msg_buffer(jp_max_int_msglen) 
      real r_msg_buffer(jp_max_real_msglen) 
      equivalence (i_msg_buffer,r_msg_buffer) 

      END MODULE YOMMSGLEN
