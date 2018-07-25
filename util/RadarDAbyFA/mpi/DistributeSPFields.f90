      subroutine DistributeSPFields

      use mod_mpi,    only : myproc 
      
      implicit none

      IF ( myproc == 1 ) THEN

      call SendSPFields

      ELSE IF ( myproc > 1 ) THEN

      call ReceiveSPFields 

      ENDIF

      end  subroutine DistributeSPFields
