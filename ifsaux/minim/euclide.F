      subroutine euclid (n,x,y,ps)
      use yom_distributed_vectors
      integer n
      real ps
      type (distributed_vector) :: x,y
c
      ps = dot_product(x,y)
      return
      end
