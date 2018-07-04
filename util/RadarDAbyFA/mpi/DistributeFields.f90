      subroutine DistributeFields

      use mod_kons , only : jpim
      use mod_mpi
      
      implicit none

      integer(kind=jpim) :: ierror

      IF ( myproc == 1 ) THEN

        call SendFields

        print*,'Main task. DistributeFields. nactiveradars= ',nactiveradars,' nsentradars= ',nsentradars

      ELSE IF ( myproc > 1 .and. ibuf2(1) == 1 ) THEN

        call ReceiveFields 

      ENDIF


      end  subroutine DistributeFields
