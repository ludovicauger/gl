      subroutine ctcab (n,u,v)
      use yom_distributed_vectors
      integer n
      type (distributed_vector) :: u,v
c
      v%local(:) = u%local(:)

      return
      end
c
c-----------------------------------------------------------------------
c

